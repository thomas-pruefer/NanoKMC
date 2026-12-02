// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#include "SystemKMCActiveFilteredBinaryNN.h"
#include "SystemKMCClassical.h"
#include "WithBinaryDifferenceProbabilities.h"

#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using Mode = nkprofile::Mode;

void require(bool condition, const char* failure) {
    if (!condition) throw std::runtime_error(failure);
}

// A base class is free to gain or replace a trial hook. Subclassing even
// the shipped configurable or reference solvers must not inherit permission.
template<class Parent>
class ChangedTrial : public Parent {
public:
    unsigned visits = 0;
    void ordinary() { JumpAttempt(); }
protected:
    void JumpAttempt() override { ++visits; }
};

class BoundTrial final : public ChangedTrial<SystemKMCBinaryThreshold> {
public:
    void instrumented(Mode mode) { BindProfileTrial(mode)(*this); }
private:
    ProfileTrial BindProfileTrial(Mode) const override {
        return [](SystemClass& run) { static_cast<BoundTrial&>(run).JumpAttempt(); };
    }
};

class NullTrial final : public ChangedTrial<SystemKMCClassical> {
    ProfileTrial BindProfileTrial(Mode) const override { return nullptr; }
};

template<class Solver> void reject(Solver& solver, Mode mode) {
    try {
        solver.ValidateProfileTrial(mode);
    } catch (const std::runtime_error& error) {
        if (std::string(error.what()).find("trial binding") != std::string::npos) return;
        throw;
    }
    throw std::runtime_error("invalid binding was accepted");
}

// Set only the geometry fields read by the production predicate. Use a
// pointer-to-member on the actual native object, preserving its dynamic type.
struct GeometryAccess : SystemKMCBinaryThreshold {
    static bool counts(const SystemKMCBinaryThreshold& solver) {
        return (solver.*(&GeometryAccess::DerivesFccBinaryWork))();
    }
    static void initialize(SystemKMCBinaryThreshold& solver) {
        solver.*(&GeometryAccess::NSpecies) = 2;
        solver.lx1 = solver.ly1 = solver.lz1 = 4;
    }
    static void addMask(SystemKMCBinaryThreshold& solver) {
        (solver.*(&GeometryAccess::exchangeMask)).assign(4, 1);
    }
};
}

int main() try {
    ChangedTrial<SystemKMCBinaryThreshold> filtered;
    ChangedTrial<WithConfiguredExchange<SystemKMCActiveFilteredBinaryNN>> masked;
    ChangedTrial<SystemKMCClassical> reference;
    WithBinaryDifferenceProbabilities<ChangedTrial<SystemKMCBinaryThreshold>> customTable(
        FccExchangeProbabilities::DifferenceRow{});
    NullTrial nullTrial;
    BoundTrial supported;
    supported.ordinary();
    for (const auto mode : {Mode::Summary, Mode::Detailed}) {
        reject(filtered, mode);
        reject(masked, mode);
        reject(reference, mode);
        reject(customTable, mode);
        reject(nullTrial, mode);
        require(!filtered.visits && !masked.visits && !reference.visits, "rejection executed a trial");
        supported.ValidateProfileTrial(mode);
        supported.instrumented(mode);
    }
    require(supported.visits == 3, "custom bound trial diverged from the ordinary override");

    SystemKMCBinaryThreshold native;
    WithBinaryDifferenceProbabilities<SystemKMCBinaryThreshold> table(FccExchangeProbabilities::DifferenceRow{});
    GeometryAccess::initialize(native);
    GeometryAccess::initialize(table);
    GeometryAccess::initialize(supported);
    require(GeometryAccess::counts(native) && GeometryAccess::counts(table), "native capability missing");
    require(!GeometryAccess::counts(supported), "custom whole trial inherited native derived counts");
    native.ly1 = 2;
    require(!GeometryAccess::counts(native), "degenerate FCC was allowed to derive counts");
    GeometryAccess::addMask(table);
    require(!GeometryAccess::counts(table), "restricted exchange mask was allowed to derive counts");
    std::cout << "Passed two enabled modes, unsupported overrides, custom binding, and fixed-FCC capability checks.\n";
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
