// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#include "CalcClass.h"
#include "SystemClass.h"

#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>

static_assert(!std::is_copy_constructible_v<CalcClass> && !std::is_copy_assignable_v<CalcClass>);

namespace {
// Distinct leaf-row sizes in the fixture let us interrupt specific owners.
std::size_t failureSize = 0;
unsigned matchingRows = 0;
unsigned failAt = 0;
std::ptrdiff_t liveArrays = 0;

void failRow(std::size_t bytes, unsigned occurrence = 2) {
    failureSize = bytes;
    matchingRows = 0;
    failAt = occurrence;
}
}

// Test executable only. Poison uninitialized slots and count array ownership
// without adding allocator hooks to production code.
void* operator new[](std::size_t size) {
    if (failureSize != 0 && size == failureSize && ++matchingRows == failAt) {
        failureSize = 0;
        throw std::bad_alloc();
    }
    void* memory = std::malloc(size == 0 ? 1 : size);
    if (!memory) throw std::bad_alloc();
    std::memset(memory, 0xa5, size);
    ++liveArrays;
    return memory;
}

void operator delete[](void* memory) noexcept {
    if (memory) {
        --liveArrays;
        std::free(memory);
    }
}

void operator delete[](void* memory, std::size_t) noexcept {
    ::operator delete[](memory);
}

namespace {
class Probe final : public SystemClass {
public:
    explicit Probe(std::size_t leafSize) : leafSize_(leafSize) {}
    void interruptClusterAllocation() {
        TotalAtoms = 32;
        // Interrupt the third coordinate allocation before any site is marked.
        ClusterHistogram histogram;
        failRow(TotalAtoms * sizeof(int), 3);
        CalcClustDist(0, 1, histogram);
    }
private:
    const std::size_t leafSize_;
    void InitSubSys() override { failRow(leafSize_); }
    void DistributeAtoms() override { throw std::runtime_error("expected a partial allocation"); }
    void JumpAttempt() override {}
    void DetermineBonds() override {}
    double MCSIncrementPerAttempt() const override { return 0; }
    double DistributionFunction(double, double, double, int) override { return 1; }
};

template <class Init>
void checkFailedInit(Init init) {
    try {
        init();
        throw std::runtime_error("expected bad_alloc");
    } catch (const std::bad_alloc&) {
        if (matchingRows != failAt || failureSize != 0) throw;
    }
    try {
        init();
        throw std::runtime_error("expected rejection of repeated Init");
    } catch (const std::logic_error& error) {
        if (std::string(error.what()).find("already initialized") == std::string::npos) throw;
    }
}

void run(const std::string& which) {
    const auto before = liveArrays;
    if (which == "constructor") {
        // Reused storage makes a constructor's uninitialized owners observable.
        alignas(Probe) unsigned char storage[sizeof(Probe)];
        std::memset(storage, 0xa5, sizeof(storage));
        auto* probe = new (storage) Probe(0);
        probe->~Probe();
    } else if (which == "cluster") {
        Probe probe(0);
        try {
            probe.interruptClusterAllocation();
            throw std::runtime_error("expected bad_alloc");
        } catch (const std::bad_alloc&) {
            if (matchingRows != failAt || failureSize != 0) throw;
        }
    } else if (which == "schedule") {
        CalcClass calc;
        failRow(7 * sizeof(long long));
        checkFailedInit([&] { calc.Init(false); });
    } else {
        long long step[7]{};
        Probe probe(which == "grid" ? 4 * sizeof(unsigned long long) : 16 * sizeof(void*));
        checkFailedInit([&] { probe.Init(step, 7); });
    }
    if (liveArrays != before) throw std::runtime_error("array ownership imbalance after destruction");
    std::cout << which << " passed\n";
}
}

int main(int argc, char** argv) {
    try {
        auto parent = std::filesystem::temp_directory_path();
        if (argc == 3 && std::string(argv[1]) == "--work-dir") {
            parent = argv[2];
            argc = 1;
        }
        std::filesystem::create_directories(parent);
        auto suffix = std::chrono::steady_clock::now().time_since_epoch().count();
        std::filesystem::path work;
        do {
            work = parent / ("lifecycle_" + std::to_string(suffix++));
        } while (!std::filesystem::create_directory(work));
        std::cout << "Validation work directory: " << work << '\n';
        std::filesystem::current_path(work);
        std::filesystem::create_directories("output");
        std::ofstream("output/CalcData.csv") << "0;0;0;0;0;0;0\n1;0;0;0;0;0;0\n2;0;0;0;0;0;0\n";
        std::ofstream("nanokmc.in") << "NSpecies=2;\nSeed=1;\nkT=1;\nlc=1;\nknx=3;\nkny=3;\nknz=4;\n"
                                      "EvalParam= ClusterDistribution ;\n";
        bool exercised = false;
        for (const char* which : {"constructor", "grid", "identity", "schedule", "cluster"}) {
            if (argc == 1 || (argc == 2 && std::string(argv[1]) == which)) {
                run(which);
                exercised = true;
            }
        }
        return exercised ? 0 : 2;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
