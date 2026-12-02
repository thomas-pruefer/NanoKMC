// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#include "CalcClass.h"
#include "SystemKMCActiveFilteredBinaryNN.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <tuple>

// These instances keep their caches and random engines alive between alternating advances.
class Probe final : public SystemKMCBinaryThreshold {
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<Probe>(mode);
    }
public:
    void start(const std::filesystem::path& folder, const std::string& mode, unsigned seed) {
        CalcClass calc;
        calc.SetRunDirectory(folder);
        calc.Init(false);
        SetRunDirectory(folder);
        SetScheduledObservations();
        Init(calc.GetStepData(0), calc.ColumnParam);
        ConfigureProfile(mode, seed);
    }

    auto state() const {
        return std::tie(randomStream.engine, randomStream.seed, StepCount, MCStepAccount, pendingAttempts,
                        sessionAttempt, siteSpecies, speciesOneNeighborCount, activeKeys, activeRow,
                        particleAtSite, BondNumber, NJumps, NAccepted, BenchmarkProbabilityEvaluationCount,
                        BenchmarkActiveTableUpdateCount, BenchmarkInactiveRejectedCount);
    }

    unsigned advanceAndCountWords(unsigned target) {
        auto replay = randomStream.engine;
        AdvanceTo(target);
        for (unsigned i = 0; i <= 65536; ++i) {
            if (replay == randomStream.engine) return i;
            replay();
        }
        throw std::runtime_error("unable to replay the scientific generator to its actual end position");
    }

    bool checkCacheAndClock() const {
        if (particleAtSite.size() != siteSpecies.size() || speciesOneNeighborCount.size() != siteSpecies.size())
            throw std::runtime_error("missing particle map or descriptor cache");
        for (std::size_t s = 0; s < siteSpecies.size(); ++s) {
            unsigned count = 0;
            for (int d = 0; d < directionCount; ++d) count += siteSpecies[neighborSite[s*directionCount+d]] == 1;
            if (count != speciesOneNeighborCount[s]) throw std::runtime_error("neighbour count differs from labels");
        }
        return pendingAttempts == MeanClock ? MCStepAccount > 0 : pendingAttempts > 0;
    }
};

int main(int argc, char** argv) try {
    if (argc != 5) throw std::runtime_error("expected off, summary, detailed directories and output CSV");
    Probe control, summary, detail;
    control.start(argv[1], "off", 123);
    summary.start(argv[2], "summary", 456);
    detail.start(argv[3], "detailed", 789);
    std::ofstream output(argv[4]);
    output << "target,words,positive_clock_residual\n";
    for (unsigned t = 1; t <= 20; ++t) {
        const auto first = detail.advanceAndCountWords(t);
        const auto words = control.advanceAndCountWords(t);
        const auto second = summary.advanceAndCountWords(t);
        if (first != words || second != words || control.state() != detail.state() || control.state() != summary.state())
            throw std::runtime_error("interleaved live profiles changed the scientific state");
        output << t << ',' << words << ',' << control.checkCacheAndClock() << '\n';
    }
    output.close();
    if (!output) throw std::runtime_error("could not finish probe receipt");
    return 0;
} catch (const std::exception& err) { std::cerr << err.what() << '\n'; return 1; }
