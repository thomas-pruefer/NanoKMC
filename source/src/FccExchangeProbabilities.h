#pragma once

#include "CoreModelPolicies.h"
#include "ExchangeTableValues.h"
#include "MetropolisThreshold.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <utility>

// The pair is oriented from the species-1 site to the species-0 site.
// q counts species 1 in the union of 18 spectators (the four shared sites once).
// dSi is the species-1 neighbour count at the former minus that at the latter,
// omitting the selected sites. An energy/cutoff is conditional on the proposal.
class FccExchangeProbabilities {
public:
    static constexpr int MaxQ = 18;
    static constexpr int MaxDifference = 7;

    using DifferenceRow = std::array<metropolis::Threshold, 2 * MaxDifference + 1>;

    static FccExchangeProbabilities read(const std::string& path, const ExchangeTableValues& values = {}) {
        FccExchangeProbabilities result;
        std::ifstream input(path);
        if (!input) CoreModelInputError(path, "cannot open binary count exchange table");
        std::istringstream fields;
        int rows = 0;
        while (NextModelRow(input, fields)) {
            if (rows > MaxQ) CoreModelInputError(path, "expected one or 19 probability rows");
            auto& row = result.cutoffs[rows++];
            for (auto& cutoff : row) {
                std::string token;
                if (!(fields >> token)) CoreModelInputError(path, "expected 15 probabilities per row");
                try {
                    cutoff = values.decode(token);
                } catch (const std::invalid_argument& error) {
                    CoreModelInputError(path, error.what());
                }
            }
            std::string extra;
            if (fields >> extra) CoreModelInputError(path, "expected only 15 probabilities per row");
        }
        if (input.bad() || (rows != 1 && rows != MaxQ + 1))
            CoreModelInputError(path, "expected one or 19 probability rows");
        if (rows == 1) result.cutoffs.fill(result.cutoffs[0]);
        return result;
    }

    // q at fixed d runs continuously from |d| to 18-|d|. Filling the
    // four shared sites bridges the two-site increments in exterior totals.
    std::optional<DifferenceRow> reduceToDifference() const {
        DifferenceRow row{};
        for (int d = -MaxDifference; d <= MaxDifference; ++d) {
            const int lo = std::abs(d), hi = MaxQ - lo;
            row[MaxDifference + d] = (*this)(lo, d);
            for (int q = lo + 1; q <= hi; ++q)
                if ((*this)(q,d) != row[MaxDifference + d]) return std::nullopt;
        }
        return row;
    }

    metropolis::Threshold operator()(int q, int dSi) const {
        return cutoffs[q][MaxDifference + dSi];
    }

private:
    std::array<DifferenceRow, MaxQ + 1> cutoffs{};
};

// Audit the descriptor from complete physical adjacency without using cached
// counts, the seven-site stencils, the shared stencils, or a positional key.
inline std::pair<int, int> FccExchangeDescriptorReference(
    const std::vector<std::uint32_t>& neighbors, const std::vector<unsigned char>& species,
    std::uint32_t firstSite, std::uint32_t secondSite) {
    constexpr int degree = 12;
    const auto* first = &neighbors[static_cast<std::size_t>(firstSite) * degree];
    const auto* second = &neighbors[static_cast<std::size_t>(secondSite) * degree];
    int firstOnes = 0, secondOnes = 0, sharedOnes = 0;
    for (int d = 0; d < degree; ++d) {
        if (first[d] != secondSite) firstOnes += species[first[d]];
        if (second[d] == firstSite) continue;
        secondOnes += species[second[d]];
        if (std::find(first, first + degree, second[d]) != first + degree)
            sharedOnes += species[second[d]];
    }
    const int dSi = species[firstSite] == 1 ? firstOnes - secondOnes : secondOnes - firstOnes;
    return {firstOnes + secondOnes - sharedOnes, dSi};
}
