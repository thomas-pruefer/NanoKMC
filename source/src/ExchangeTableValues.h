#pragma once

#include "MetropolisThreshold.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>

// Converts a supplied scalar to the representation consumed by the sampling
// loop. Every exchange-table layout uses this conversion only during setup.
class ExchangeTableValues {
public:
    ExchangeTableValues() = default;  // probabilities

    static ExchangeTableValues energies(double kT) {
        if (!std::isfinite(kT) || kT <= 0.0)
            throw std::invalid_argument("exchange energy changes require finite kT > 0");
        ExchangeTableValues values;
        values.thermalEnergy = kT;
        return values;
    }

    static double finiteNumber(const std::string& token) {
        const char* first = token.data();
        const char* end = first + token.size();
        if (first != end && *first == '+') {
            ++first;
            if (first != end && (*first == '-' || *first == '+'))
                throw std::invalid_argument("invalid sign in numeric value");
        }
        double value = 0.0;
        const auto parsed = std::from_chars(first, end, value);
        if (parsed.ec != std::errc{} || parsed.ptr != end || !std::isfinite(value))
            throw std::invalid_argument("expected a finite numeric value");
        return value;
    }

    bool isProbability() const { return !thermalEnergy; }

    // Legacy run decks allow D exponents for kT. Normalize the complete
    // exponent so the model and its threshold setup read the same temperature.
    static double runThermalEnergy(std::string token) {
        std::replace(token.begin(), token.end(), 'D', 'E');
        return finiteNumber(token);
    }

    metropolis::Threshold decode(const std::string& token) const {
        const double value = finiteNumber(token);
        if (thermalEnergy) {
            if (value <= 0) return metropolis::always;
            return metropolis::threshold(std::exp(-value / *thermalEnergy));
        }
        if (value < 0.0 || value > 1.0)
            throw std::invalid_argument("expected an exchange probability in [0,1]");
        return metropolis::threshold(value);
    }

private:
    std::optional<double> thermalEnergy;
};
