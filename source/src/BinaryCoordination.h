#pragma once

#include <cassert>
#include <cstdint>
#include <vector>

// Regular and fixed FCC cells both count species 1 on their exchange neighbours.
// FCC stores byte counts, while a user-defined degree can require an int.
template<class Count>
void InitializeBinaryCoordination(std::vector<Count>& counts,
                                  const std::vector<unsigned char>& species,
                                  const std::vector<std::uint32_t>& neighbors, int degree) {
    counts.resize(species.size());
    for (std::size_t site = 0; site < species.size(); ++site) {
        int count = 0;
        const auto* row = neighbors.data() + site * degree;
        for (int d = 0; d < degree; ++d) count += species[row[d]];
        counts[site] = static_cast<Count>(count);
    }
}

template<class Count>
void ApplyBinaryRelabel(std::vector<Count>& counts, const std::vector<std::uint32_t>& neighbors,
                        std::uint32_t site, int degree, int delta) noexcept {
    const auto* row = neighbors.data() + static_cast<std::size_t>(site) * degree;
    for (int d = 0; d < degree; ++d) counts[row[d]] += delta;
}

inline int BinaryCountClass(int firstSpecies, int firstCount, int secondCount, int bound) {
    const int difference = secondCount - firstCount;
    // Removing the mutual bond contributes +1 to the signed change.
    const int change = 1 + (firstSpecies == 0 ? difference : -difference);
    assert(change >= -bound && change <= bound);
    return bound + change;
}
