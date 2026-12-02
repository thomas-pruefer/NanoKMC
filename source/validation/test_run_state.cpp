// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#include "CalcClass.h"
#include "SystemKMCActiveFilteredBinaryNN.h"

#include <array>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace fs = std::filesystem;

class LabelProbe final : public SystemKMCBinaryThreshold {
public:
    std::uint64_t checkedSwaps = 0;
protected:
    void BeforeAcceptedLabelSwap(std::uint32_t first, std::uint32_t second,
                                 int oldFirst, int oldSecond, int direction) noexcept override {
        if (siteSpecies[first] != oldFirst || siteSpecies[second] != oldSecond || oldFirst == oldSecond) {
            std::cerr << "accepted-exchange hook did not observe two unequal pre-swap labels\n";
            std::abort();
        }
        ++checkedSwaps;
        SystemKMCBinaryThreshold::BeforeAcceptedLabelSwap(first, second, oldFirst, oldSecond, direction);
    }
};

// The isolated and interleaved processes take exactly the same observation
// sequence for each system. No calls to chdir or process-wide reseeding.
class Case {
    CalcClass calc;
    LabelProbe system;
    std::vector<std::uint32_t> sites;
    std::ofstream trace;
public:
    explicit Case(const fs::path& root, bool restoreZero = false) {
        calc.SetRunDirectory(root);
        system.SetRunDirectory(root);
        calc.Init(false);
        auto* first = calc.GetStepData(0);
        if (restoreZero) first[2] = 1; // Load this directory's saved time-zero frame and sidecar.
        system.Init(first, calc.ColumnParam);
        sites.resize(system.SessionSites());
        std::iota(sites.begin(), sites.end(), 0);
        trace.exceptions(std::ios::failbit | std::ios::badbit);
        trace.open(root / (restoreZero ? "restored.trace" : "session.trace"));
    }

    void advance(std::uint64_t target) {
        system.SessionAdvanceTo(target);
        system.SessionValidate();
        if (system.checkedSwaps != system.SessionAccepted())
            throw std::runtime_error("expected one pre-swap callback for each accepted exchange");
        trace << system.SessionAttempt() << ' ' << system.SessionSelected() << ' '
              << system.SessionAccepted() << ' ' << system.SessionEligible() << ' '
              << system.BenchmarkProbabilityEvaluationCount << ' '
              << system.BenchmarkInactiveRejectedCount << ' '
              << system.BenchmarkActiveTableUpdateCount << ' ';
        for (const auto label : system.SessionRead(sites)) trace << label;
        trace << '\n';
        trace.flush();
    }
};

int main(int argc, char** argv) try {
    if (argc != 2 && argc != 5)
        throw std::invalid_argument("expected isolated-dir or three interleaved dirs and a fresh dir");
    const auto original = fs::current_path();
    const char* value = std::getenv("NANOKMC_CASE_NATIVE");
    const std::string originalScope = value ? value : "";
    const auto checkCaller = [&] {
        const char* scope = std::getenv("NANOKMC_CASE_NATIVE");
        if (original != fs::current_path() || originalScope != (scope ? scope : ""))
            throw std::runtime_error("a simulation changed the caller's cwd or archive scope");
    };
    constexpr std::array<std::uint64_t, 6> targets{0, 17, 257, 1024, 1025, 4096};
    {
        std::vector<std::unique_ptr<Case>> cases;
        for (int i = 1; i <= (argc == 2 ? 1 : 3); ++i) {
            cases.emplace_back(std::make_unique<Case>(argv[i]));
            checkCaller();
        }
        for (const auto target : targets)
            for (auto& simulation : cases) simulation->advance(target);
    }
    if (argc == 5) {
        Case fresh(argv[4]);
        for (const auto target : targets) fresh.advance(target);
        Case reloadA(argv[1], true);
        Case reloadB(argv[2], true);
        for (const auto target : targets) {
            reloadB.advance(target);
            reloadA.advance(target);
        }
    }
    checkCaller();
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
