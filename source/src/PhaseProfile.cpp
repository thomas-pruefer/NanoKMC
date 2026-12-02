// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

// The detailed observer samples a single atomic phase label with its own RNG.
// Each advancing system owns its collector. The worker reads the samples after join.
#include "PhaseProfile.h"
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <future>
#include <iomanip>
#include <random>
#include <stdexcept>
#include <system_error>
#include <thread>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace nkprofile {
namespace {
constexpr const char* names[] = {"Other","Selection","StructuralTest","EnergyAcceptance",
                                 "Exchange","Affected","Refresh","AffectedRefresh"};
constexpr const char* counterHeader =
    "proposals,accepted,energy_evaluations,inactive_rejected,update_batches,rng_words,original_trials,"
    "structural_tests,affected_items,incidence_visits,endpoint_incidences,exterior_bonds_tested,"
    "active_insertions,active_removals,cache_updates,reclassifications";
static_assert(std::atomic<Phase>::is_always_lock_free, "Detailed sampling requires a lock-free label");

auto tick(Clock::time_point at) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(at.time_since_epoch()).count();
}
std::ofstream table(const std::filesystem::path& path, bool append = false) {
    std::ofstream file;
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file.open(path, append ? std::ios::app : std::ios::out);
    file << std::setprecision(17);
    return file;
}
void counts(std::ostream& out, const Native& now, const Native& initial,
            Counters extra, bool originalTrials, bool deriveFccBinaryWork) {
    if (deriveFccBinaryWork) {
        // Native counts are cumulative, including across an exact restart.
        // Use the accepted prefix of the current segment at each recorded row.
        const auto accepted = now[1] - initial[1];
        extra[static_cast<unsigned>(Counter::endpoint_incidences)] = 24 * accepted;
        extra[static_cast<unsigned>(Counter::exterior_bonds_tested)] = 22 * accepted;
        extra[static_cast<unsigned>(Counter::cache_updates)] = 16 * accepted;
    }
    for (std::size_t i = 0; i < now.size(); ++i) out << ',' << now[i] - initial[i];
    for (std::size_t i = 0; i < extra.size(); ++i) {
        out << ',';
        if (originalTrials || i != static_cast<unsigned>(Counter::original_trials)) out << extra[i];
    }
}

#ifdef _WIN32
void checked(bool ok, const char* operation) {
    if (!ok) throw std::system_error(GetLastError(), std::system_category(), operation);
}
int selectCPU(const char* key, DWORD_PTR mask) {
    if (const char* value = std::getenv(key)) {
        char* end = nullptr;
        const long cpu = std::strtol(value, &end, 10);
        if (*value && *end == '\0' && cpu >= 0 && cpu < static_cast<long>(sizeof(DWORD_PTR)*8) &&
            (mask & (DWORD_PTR{1} << cpu))) return static_cast<int>(cpu);
        throw std::runtime_error(std::string("Invalid or unavailable profiling CPU: ") + key);
    }
    for (unsigned i=0; i<sizeof(mask)*8; ++i) if (mask & (DWORD_PTR{1}<<i)) return static_cast<int>(i);
    throw std::runtime_error("Detailed profiling requires a second permitted physical core");
}

class ThreadPin {
public:
    void bind(int cpu) {
        previous_ = SetThreadAffinityMask(GetCurrentThread(), DWORD_PTR{1} << cpu);
        checked(previous_ != 0, "SetThreadAffinityMask");
    }
    ~ThreadPin() { if (previous_) SetThreadAffinityMask(GetCurrentThread(), previous_); }
private:
    DWORD_PTR previous_ = 0;
};
using Handle = std::unique_ptr<void,decltype(&CloseHandle)>;
#endif
} // namespace

struct Collector::Interval {
    struct Sample { Clock::time_point at; Phase phase; int requested; };
    std::vector<Sample> samples;
    int workerCPU = -1, observerCPU = -1;
#ifdef _WIN32
    ThreadPin workerPin;
    Handle stop{nullptr,&CloseHandle}, timer{nullptr,&CloseHandle};
    std::thread thread;
    std::exception_ptr failure;

    Interval(bool detailed, std::atomic<Phase>& label, std::uint32_t seed) {
        DWORD_PTR allowed, system;
        checked(GetProcessAffinityMask(GetCurrentProcess(), &allowed, &system) != 0, "GetProcessAffinityMask");
        GROUP_AFFINITY prior{};
        checked(GetThreadGroupAffinity(GetCurrentThread(), &prior) != 0, "GetThreadGroupAffinity");
        if (prior.Group != 0) throw std::runtime_error("Only Windows processor group 0 is supported for profiling");
        workerCPU = selectCPU("NANOKMC_PROFILE_WORKER_CPU", prior.Mask & allowed);
        if (detailed) {
            DWORD bytes = 0;
            GetLogicalProcessorInformation(nullptr,&bytes);
            std::vector<SYSTEM_LOGICAL_PROCESSOR_INFORMATION> topology(bytes / sizeof(SYSTEM_LOGICAL_PROCESSOR_INFORMATION));
            checked(GetLogicalProcessorInformation(topology.data(),&bytes) != 0, "GetLogicalProcessorInformation");
            DWORD_PTR sameCore = 0;
            for (const auto& item: topology)
                if (item.Relationship == RelationProcessorCore && (item.ProcessorMask & (DWORD_PTR{1} << workerCPU)))
                    sameCore = item.ProcessorMask;
            if (!sameCore) throw std::runtime_error("Cannot identify worker physical core");
            observerCPU = selectCPU("NANOKMC_PROFILE_OBSERVER_CPU", allowed & ~sameCore);
        }
        workerPin.bind(workerCPU);
        if (!detailed) return;
        stop.reset(CreateEventW(nullptr,TRUE,FALSE,nullptr));
        checked(stop != nullptr,"CreateEvent");
        timer.reset(CreateWaitableTimerExW(nullptr,nullptr,CREATE_WAITABLE_TIMER_HIGH_RESOLUTION,TIMER_ALL_ACCESS));
        checked(timer != nullptr,"CreateWaitableTimerEx");
        std::promise<void> ready;
        auto result = ready.get_future();
        thread = std::thread([this, &label, seed, ready=std::move(ready)]() mutable {
            bool initialized = false;
            try {
                ThreadPin observerPin;
                observerPin.bind(observerCPU);
                std::mt19937 engine(seed);
                std::uniform_int_distribution<int> delay(400,1600);
                HANDLE handles[] = {stop.get(),timer.get()};
                ready.set_value();
                initialized = true;
                for (;;) {
                    const int us = delay(engine);
                    LARGE_INTEGER due;
                    due.QuadPart = -10LL * us;
                    checked(SetWaitableTimer(timer.get(), &due, 0, nullptr, nullptr, FALSE) != 0,"SetWaitableTimer");
                    const auto wait = WaitForMultipleObjects(2, handles, FALSE, INFINITE);
                    if (wait == WAIT_OBJECT_0) break;
                    checked(wait == WAIT_OBJECT_0+1,"WaitForMultipleObjects");
                    const auto at = Clock::now();
                    const auto phase = label.load(std::memory_order_relaxed);
                    samples.push_back({at,phase,us});
                }
            } catch (...) {
                failure = std::current_exception();
                if (!initialized) ready.set_exception(failure);
            }
        });
        try { result.get(); }
        catch (...) { thread.join(); throw; }
    }
    void join() {
        if (thread.joinable()) {
            checked(SetEvent(stop.get()) != 0,"SetEvent");
            thread.join();
        }
        if (failure) std::rethrow_exception(failure);
    }
    ~Interval() {
        if (thread.joinable()) {
            SetEvent(stop.get());
            thread.join();
        }
    }
#else
    Interval(bool detailed, std::atomic<Phase>&, std::uint32_t) {
        if (detailed) throw std::runtime_error("Detailed sampling requires Windows group-0 observer support");
    }
    void join() {}
#endif
};
Collector::Collector(const std::filesystem::path& directory, bool detailed, std::uint32_t seed, bool original)
    : directory_(directory), detailed_(detailed), originalTrialsDefined_(original), baseSeed_(seed), seed_(seed) {
#ifndef _WIN32
    if (detailed) throw std::runtime_error("Detailed sampling requires Windows group-0 observer support");
#endif
    if (!std::filesystem::create_directory(directory_)) throw std::runtime_error("Profile output directory already exists");
    auto segments = table(directory_/"segments.csv");
    segments << "segment,start_ns,end_ns,start_mcs,end_mcs,active_seconds,worker_cpu,observer_cpu,observer_seed,sample_count,max_gap_us,"
             << counterHeader << '\n';
    segments.close();
    auto bounds = table(directory_/"boundaries.csv");
    bounds << "target_mcs,operation,wall_seconds,synchronization_seconds,exclusive_seconds\n";
    bounds.close();
    if (detailed) {
        auto samples = table(directory_/"samples.csv");
        samples << "segment,timestamp_ns,phase,requested_us,gap_us\n";
        samples.close();
        auto progress = table(directory_/"progress.csv");
        progress << "segment,kind,timestamp_ns,mcs," << counterHeader << '\n';
        progress.close();
    }
}
Collector::~Collector() = default;
Collector::SegmentGuard::~SegmentGuard() {
    if (collector) collector->interval_.reset();
}
void Collector::boundary(long long target, const char* name, double wall, double sync) {
    auto bounds = table(directory_/"boundaries.csv",true);
    bounds << target << ',' << name << ',' << wall << ',' << sync << ',' << wall-sync << '\n';
    bounds.close();
}

void Collector::start(std::uint64_t target, double mcs, Native initial,
                      bool deriveFccBinaryWork) {
    ++segment_;
    counters_ = {};
    crossings_.clear();
    startMCS_ = lastProgress_ = mcs;
    initial_ = initial;
    deriveFccBinaryWork_ = deriveFccBinaryWork;
    seed_ = baseSeed_ ^ static_cast<std::uint32_t>(target);
    phase(Phase::Other);
    interval_ = std::make_unique<Interval>(detailed_,label_,seed_);
}
void Collector::crossing(double mcs, Native native) {
    if (mcs > lastProgress_) {
        crossings_.push_back({Clock::now(),mcs,counters_,native});
        lastProgress_ = mcs;
    }
}
void Collector::end(Clock::time_point begin, Clock::time_point end, double finalMCS, Native final) {
    interval_->join();
    const auto dt = std::chrono::duration<double>(end-begin).count();
    auto previous = begin;
    std::uint64_t hits = 0;
    double maxGap = 0;
    if (detailed_) {
        auto raw = table(directory_/"samples.csv", true);
        for (const auto& sample : interval_->samples) {
            if (sample.at < begin || sample.at >= end) continue;
            const double gap = std::chrono::duration<double,std::micro>(sample.at-previous).count();
            raw << segment_ << ',' << tick(sample.at) << ',' << names[static_cast<unsigned>(sample.phase)]
                << ',' << sample.requested << ',' << gap << '\n';
            previous = sample.at;
            ++hits;
            maxGap = std::max(maxGap,gap);
        }
        maxGap = std::max(maxGap, std::chrono::duration<double,std::micro>(end-previous).count());
        raw.close();
        auto progress = table(directory_/"progress.csv", true);
        auto row = [&](const char* kind, Clock::time_point at, double mcs, Native native, const Counters& extra) {
            progress << segment_ << ',' << kind << ',' << tick(at) << ',' << mcs;
            counts(progress,native,initial_,extra,originalTrialsDefined_,deriveFccBinaryWork_);
            progress << '\n';
        };
        row("begin",begin,startMCS_,initial_,{});
        for (const auto& point : crossings_) row("cross",point.at,point.mcs,point.native,point.counters);
        row("end",end,finalMCS,final,counters_);
        progress.close();
    }
    auto summary = table(directory_/"segments.csv",true);
    summary << segment_ << ',' << tick(begin) << ',' << tick(end) << ',' << startMCS_ << ',' << finalMCS
            << ',' << dt << ',' << interval_->workerCPU << ',' << interval_->observerCPU << ',';
    if (detailed_) summary << seed_ << ',' << hits << ',' << maxGap;
    else summary << ",,";
    counts(summary,final,initial_,counters_,originalTrialsDefined_,deriveFccBinaryWork_);
    summary << '\n';
    summary.close();
    interval_.reset();
}
} // namespace nkprofile
