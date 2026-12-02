#pragma once

#include "CoreModelPolicies.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>

// A fixed, sparse one-site Hamiltonian sum_i h(i,s_i). Occupation belongs
// to the lattice. The field stays at its site when two species exchange.
class SiteEnergyField {
public:
    template<class FindSite>
    void load(const std::string& filename, int speciesCount, std::size_t siteCount,
              FindSite findSite) {
        speciesCount_ = speciesCount;
        values_.clear();
        std::ifstream input(filename);
        if (!input) CoreModelInputError(filename, "cannot open site energy file");
        std::istringstream fields;
        while (NextModelRow(input, fields)) {
            std::array<std::string, 5> tokens;
            for (auto& token : tokens) {
                if (!(fields >> token)) CoreModelInputError(filename, "expected x y z species energy");
            }
            std::string extra;
            if (fields >> extra) CoreModelInputError(filename, "unexpected trailing site-energy field");

            int x, y, z, species;
            double energy;
            if (!parseNumber(tokens[0], x) || !parseNumber(tokens[1], y) || !parseNumber(tokens[2], z))
                CoreModelInputError(filename, "site coordinates must be integers");
            if (!parseNumber(tokens[3], species) || species < 0 || species >= speciesCount_)
                CoreModelInputError(filename, "invalid site-energy species");
            if (!parseNumber(tokens[4], energy) || !std::isfinite(energy))
                CoreModelInputError(filename, "site energy must be finite");
            // Four field terms share the delta accumulator with the incident
            // pair terms. Some platforms implement long double as binary64.
            if constexpr (std::numeric_limits<long double>::max_exponent <
                          std::numeric_limits<double>::max_exponent + 3) {
                if (std::abs(energy) > std::numeric_limits<double>::max() / 16)
                    CoreModelInputError(filename, "site energy exceeds accumulator range");
            }
            const auto site = findSite(x, y, z);
            if (site >= siteCount) CoreModelInputError(filename, "coordinate does not contain a lattice site");
            if (!values_.emplace(key(site, species), energy).second)
                CoreModelInputError(filename, "duplicate site/species energy");
        }
        if (input.bad()) CoreModelInputError(filename, "error reading site energies");
    }

    // Missing entries have zero energy. Used only during input validation.
    long double maximumDifference() const {
        double low = 0, high = 0;
        for (const auto& entry : values_) {
            low = std::min(low, entry.second);
            high = std::max(high, entry.second);
        }
        return static_cast<long double>(high) - low;
    }

    long double exchangeDelta(std::uint32_t first, std::uint32_t second, int a, int b) const {
        if (values_.empty()) return 0.0L;
        return (energyAt(first, b) - energyAt(first, a))
             + (energyAt(second, a) - energyAt(second, b));
    }

private:
    int speciesCount_ = 0;
    std::unordered_map<std::uint64_t, double> values_;

    template<class Number>
    static bool parseNumber(const std::string& token, Number& value) {
        std::istringstream input(token);
        return (input >> value) && input.peek() == std::char_traits<char>::eof();
    }

    std::uint64_t key(std::uint32_t site, int species) const {
        return static_cast<std::uint64_t>(site) * speciesCount_ + species;
    }

    long double energyAt(std::uint32_t site, int species) const {
        const auto it = values_.find(key(site, species));
        return it == values_.end() ? 0.0L : static_cast<long double>(it->second);
    }
};
