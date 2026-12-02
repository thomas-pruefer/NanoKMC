#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

inline long double BinaryPairStepEnergy(const std::vector<double>& energies, double Ea) {
    if (energies.empty()) return Ea;
    std::array<long double, 3> terms{
        2.0L * energies[1], -static_cast<long double>(energies[0]),
        -static_cast<long double>(energies[3])};
    std::sort(terms.begin(), terms.end(), [](long double a, long double b) {
        return std::abs(a) > std::abs(b);
    });
    return (terms[0] + terms[1]) + terms[2];
}

// On regular binary lattices at fixed composition, creating two unlike
// bonds changes the energy by 2 E01 - E00 - E11. On FCC no more than
// seven such pairs change in one nearest-neighbour exchange.
inline std::array<double, 15> BinaryPairProbabilities(
    const std::vector<double>& energies, double Ea, double kT) {
    std::array<double, 15> probability{};
    probability.fill(1.0);
    if (energies.empty()) {
        for (int change = -7; change <= 7; ++change) {
            if ((Ea > 0 && change > 0) || (Ea < 0 && change < 0)) {
                // Match the legacy exponent's evaluation order.
                probability[7 + change] = std::exp((-Ea / kT) * change);
            }
        }
        return probability;
    }

    const long double stepEnergy = BinaryPairStepEnergy(energies, Ea);
    for (int change = -7; change <= 7; ++change) {
        const long double delta = stepEnergy * change;
        if (delta > 0) probability[7 + change] = static_cast<double>(std::exp(-delta / kT));
    }
    return probability;
}
