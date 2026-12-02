// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

namespace nkprofile {
enum class Mode { Off, Summary, Detailed };
}

#ifdef NANOKMC_COMPONENT_PROFILE
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <vector>

namespace nkprofile {
using Clock = std::chrono::steady_clock;
enum class Phase : unsigned char {
    Other, Selection, StructuralTest, EnergyAcceptance, Exchange, Affected, Refresh, AffectedRefresh
};
enum class Counter {
    rng_words, original_trials, structural_tests, affected_items, incidence_visits,
    endpoint_incidences, exterior_bonds_tested, active_insertions, active_removals, cache_updates, reclassifications, count
};
using Counters = std::array<std::uint64_t, static_cast<unsigned>(Counter::count)>;
using Native = std::array<std::uint64_t,5>; // proposals, accepted, evaluations, inactive, update batches

class Collector {
public:
    Collector(const std::filesystem::path& directory, bool detailed, std::uint32_t seed,
              bool originalTrialsDefined);
    ~Collector();
    // Restore affinity and stop any observer if the solver or the writer throws.
    struct SegmentGuard {
        Collector* collector;
        ~SegmentGuard();
    };
    Collector(const Collector&) = delete;
    Collector& operator=(const Collector&) = delete;
    void start(std::uint64_t requestedTarget, double startMCS, Native initial,
               bool deriveFccBinaryWork = false);
    void end(Clock::time_point begin, Clock::time_point end, double finalMCS, Native final);
    void crossing(double mcs, Native native);
    void boundary(long long target, const char* name, double wall, double sync);
    bool detailed() const { return detailed_; }
    void phase(Phase value) {
        std::atomic_signal_fence(std::memory_order_seq_cst);
        label_.store(value,std::memory_order_relaxed);
        std::atomic_signal_fence(std::memory_order_seq_cst);
    }
    void add(Counter which, std::uint64_t value) { counters_[static_cast<unsigned>(which)] += value; }

private:
    struct Interval;
    struct Crossing { Clock::time_point at; double mcs; Counters counters; Native native; };
    std::filesystem::path directory_;
    bool detailed_, originalTrialsDefined_;
    bool deriveFccBinaryWork_ = false;
    std::uint32_t baseSeed_, seed_;
    std::uint64_t segment_ = 0;
    double startMCS_ = 0, lastProgress_ = 0;
    Counters counters_{};
    Native initial_{};
    std::vector<Crossing> crossings_;
    alignas(64) std::atomic<Phase> label_{Phase::Other};
    std::unique_ptr<Interval> interval_;
};
} // namespace nkprofile

#define NK_OUTPUT(system,target,name,operation) (system).ProfileOutput((target),(name),[&](){ operation; })
#define NK_PHASE_POLICY(mode,p) do { if constexpr ((mode) == nkprofile::Mode::Detailed) profile_->phase(nkprofile::Phase::p); } while (false)
#define NK_COUNT_POLICY(mode,c,v) do { if constexpr ((mode) != nkprofile::Mode::Off) profile_->add(nkprofile::Counter::c,(v)); } while (false)
#define NK_PROGRESS_POLICY(mode) do { if constexpr ((mode) == nkprofile::Mode::Detailed) profile_->crossing(static_cast<double>(StepCount) + MCStepAccount, ProfileNative()); } while (false)
#else
#define NK_OUTPUT(system,target,name,operation) operation
#define NK_PHASE_POLICY(mode,p) ((void)0)
#define NK_COUNT_POLICY(mode,c,v) ((void)0)
#define NK_PROGRESS_POLICY(mode) ((void)0)
#endif
