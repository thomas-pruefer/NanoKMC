// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#include "CalcClass.h"
#include "SystemKMCActiveFilteredBinaryNN.h"

#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <tuple>

// Copy the live state before invoking an observer. None of these fields is
// reconstructed from an exported frame or inferred from a downstream hash.
class ObservationProbe : public SystemKMCBinaryThreshold {
public:
    auto State() const {
        return std::make_tuple(randomStream.engine, randomStream.seed,
                StepCount, MCStepAccount, pendingAttempts, sessionAttempt,
                siteSpecies, activeKeys, activeRow, particleAtSite, SessionInventory(),
                BondNumber, NJumps, NAccepted, BenchmarkProbabilityEvaluationCount,
                BenchmarkActiveTableUpdateCount, BenchmarkInactiveRejectedCount);
    }

    bool CheckTarget(unsigned long long target) {
        AdvanceTo(target);
        const auto state = State();
        const bool exact = pendingAttempts != MeanClock;
        if (particleAtSite.empty()) throw std::runtime_error("identity tracking missing");
        ObserveScalars(target, {}, 1);
        if (state != State()) throw std::runtime_error("scalar observation mutated the live state");
        std::ostringstream frame;
        WriteFrame(frame);
        if (state != State()) throw std::runtime_error("frame observation mutated the live state");
        const std::string expected(siteSpecies.begin(), siteSpecies.end());
        if (frame.str() != expected) throw std::runtime_error("frame differs from authoritative labels");
        if (exact && target == 9) {
            SaveRestart(target, 1);
            if (state != State()) throw std::runtime_error("restart serializer mutated the live state");
        }
        return exact ? pendingAttempts > 0 : MCStepAccount > 0.0;
    }
};

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("expected run directory");
    const auto path = std::filesystem::absolute(argv[1]);
    CalcClass calc;
    calc.SetRunDirectory(path);
    calc.Init(false);
    ObservationProbe run;
    run.SetRunDirectory(path);
    run.SetScheduledObservations();
    run.Init(calc.GetStepData(0), calc.ColumnParam);
    unsigned positive = 0;
    for (unsigned target = 1; target <= 20; ++target) {
        positive += run.CheckTarget(target);
    }
    if (!positive || !run.NAccepted) throw std::runtime_error("clock remainder or accepted exchanges untested");
    std::cout << "20 read-only observation boundaries, " << positive
              << " with positive remainder or pending wait, " << run.NAccepted << " accepted exchanges.\n";
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
