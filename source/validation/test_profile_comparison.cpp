// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#include "CalcClass.h"
#include "SystemKMCClassical.h"
#include "SystemKMCPartialFilterOptimized.h"
#include "SystemKMCExactClassOptimized.h"
#include "SystemKMCRateCategoryOptimized.h"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

// Drive the ordinary kernel and observe labels after each completed proposal.
// The Python oracle reconstructs eligibility and memberships independently.
template<class Solver>
class ExchangeTrace : public Solver {
public:
    explicit ExchangeTrace(std::ostream& out) : output(out) {}
    void run(const std::filesystem::path& path) {
        CalcClass calc;
        calc.SetRunDirectory(path);
        calc.Init(false);
        this->SetRunDirectory(path);
        this->SetScheduledObservations();
        this->Init(calc.GetStepData(0), calc.ColumnParam);
        this->CopyOccupationFrame(before);
        for (segment = 1; segment <= 2; ++segment) {
            auto replay = this->randomStream.engine;
            this->AdvanceTo(segment);
            unsigned words = 0;
            while (replay != this->randomStream.engine && words < 65536) { replay(); ++words; }
            if (words == 65536) throw std::runtime_error("generator replay failed");
            output << segment << ",end," << words << ',' << proposals << '\n';
            proposals = 0;
        }
    }
private:
    std::ostream& output;
    unsigned segment = 0, proposals = 0;
    std::vector<unsigned char> before, after;
    void JumpAttempt() override {
        ++proposals;
        const auto accepted = this->NAccepted;
        Solver::JumpAttempt();
        if (accepted == this->NAccepted) return;
        this->CopyOccupationFrame(after);
        std::vector<std::size_t> endpoints;
        for (std::size_t i = 0; i < before.size(); ++i) if (before[i] != after[i]) endpoints.push_back(i);
        if (endpoints.size() != 2) throw std::runtime_error("accepted move did not exchange two labels");
        output << segment << ",swap," << endpoints[0] << ',' << endpoints[1] << '\n';
        before.swap(after);
    }
};

int main(int argc, char** argv) try {
    if (argc != 4) throw std::runtime_error("expected solver, native directory and trace file");
    const auto folder = std::filesystem::absolute(argv[2]);
    std::ofstream out(argv[3]);
    const std::string method = argv[1];
    if (method == "classical") ExchangeTrace<SystemKMCClassical>(out).run(folder);
    else if (method == "partial_filter") ExchangeTrace<SystemKMCPartialFilterOptimized>(out).run(folder);
    else if (method == "exact_class") ExchangeTrace<SystemKMCExactClassOptimized>(out).run(folder);
    else if (method == "rate_category") ExchangeTrace<SystemKMCRateCategoryOptimized>(out).run(folder);
    else throw std::runtime_error("unknown controlled method");
    out.close();
    if (!out) throw std::runtime_error("incomplete trace");
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
