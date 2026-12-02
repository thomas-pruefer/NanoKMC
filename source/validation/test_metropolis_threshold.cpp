#include "MetropolisThreshold.h"
#include "ExchangeTableValues.h"

#include <array>
#include <cmath>
#include <iostream>

struct OneDraw {
    std::uint64_t value;
    unsigned calls = 0;
    std::uint64_t operator()() {
        ++calls;
        return value;
    }
};

// Retain the delivered sampler as an independent reference, including the
// no-draw case for positive probabilities smaller than the integer resolution.
bool original(double p, OneDraw& rng) {
    if (p >= 1.0) return true;
    if (p <= 0.0) return false;
    const std::uint64_t threshold = static_cast<std::uint64_t>(p * 18446744073709551616.0);
    if (threshold == 0) return false;
    return rng() < threshold;
}

int main() {
    for (const char* token : {"1D-100", "+1E-100", "1e-100"}) {
        const auto kT = ExchangeTableValues::runThermalEnergy(token);
        if (kT != 1e-100 ||
            ExchangeTableValues::energies(kT).decode("1e-100") != metropolis::threshold(std::exp(-1.0))) {
            std::cerr << "Thermal energy/exchange cutoff mismatch for kT=" << token << '\n';
            return 1;
        }
    }
    const double probabilities[] = {
        0.0, std::numeric_limits<double>::denorm_min(), std::nextafter(0x1p-64, 0.0),
        0x1p-64, std::nextafter(0x1p-64, 1.0), 0x1.8p-63, 0.25, 0.5,
        std::nextafter(1.0, 0.0), 1.0, std::exp(-7.0), std::exp(-14.0)};
    for (const double p : probabilities) {
        const auto t = metropolis::threshold(p);
        const std::array<std::uint64_t, 5> draws{0, t - 1, t, t + 1, UINT64_MAX};
        for (const auto value : draws) {
            OneDraw baseline{value}, variant{value};
            const bool expected = original(p, baseline);
            const bool actual = metropolis::accept(t, variant);
            if (expected != actual || baseline.calls != variant.calls) {
                std::cerr << "Metropolis threshold mismatch for p=" << p
                          << ", draw=" << value << '\n';
                return 1;
            }
        }
    }
}
