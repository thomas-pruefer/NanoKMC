// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include "CoreModelPolicies.h"

#include <algorithm>
#include <cmath>
#include <limits>

// Cold support checks for physical local energy sums, using the arithmetic
// precision of the evaluator. Coefficients are the parsed binary64 values.
namespace energy_conditioning {

inline constexpr long double tolerance = 1.e-6L;
inline constexpr long double epsilon = std::numeric_limits<long double>::epsilon();

inline void check(long double uncertainty, const char* route) {
    if (std::isfinite(uncertainty) && uncertainty <= tolerance) return;
    std::ostringstream detail;
    detail << route << ", potential cancellation error / kT = " << uncertainty
           << " exceeds " << tolerance << " (long double precision "
           << std::numeric_limits<long double>::digits << " bits)";
    CoreModelInputError("energy conditioning", detail.str());
}

struct CoefficientRange {
    double low = std::numeric_limits<double>::infinity();
    double high = -std::numeric_limits<double>::infinity();

    void include(double value) {
        low = std::min(low, value);
        high = std::max(high, value);
    }
    long double span() const { return static_cast<long double>(high) - low; }
};

// Every old/new energy difference in a group is bounded by its span. The
// rounding depth includes the initial differences and final group additions.
struct IncidentBudget {
    long double count = 0;
    long double magnitude = 0;

    void add(long double differences, long double span) {
        count += differences;
        magnitude += differences * span;
    }
    void validate(double kT, const char* route) const {
        check((magnitude / kT) * ((count + 4) * epsilon), route);
    }
};

inline void checkFccPairs(const std::vector<double>& energies, double kT) {
    CoefficientRange range;
    for (double energy : energies) range.include(energy);
    IncidentBudget budget;
    budget.add(22, range.span()); // eleven incident differences per endpoint
    budget.validate(kT, "FCC incident/spectator pair energies");
}

inline void checkFccCounts(const std::vector<double>& energies, int species, double kT) {
    CoefficientRange range;
    for (double energy : energies) range.include(energy);
    // Equal old and new products are consecutive exact opposites in the table.
    if (range.low == range.high) return;
    const double largest = std::max(std::abs(range.low), std::abs(range.high));
    // Seven spectators on each side, with an old and new weighted energy.
    // Magnitude-ordered TwoSum recovers each first-sum residual. Accumulating
    // at most 2*species residuals leaves a second-order cancellation error.
    const long double ne = 2 * species * epsilon;
    long double factor = 2 * ne * ne;
    if constexpr (std::numeric_limits<long double>::digits <
                  std::numeric_limits<double>::digits + 3)
        factor += epsilon; // products by signed integer counts up to seven
    check((28.L * largest / kT) * factor, "FCC compensated species-count pair energies");
}

} // namespace energy_conditioning
