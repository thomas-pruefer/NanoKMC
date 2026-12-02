#pragma once

#include <cstdint>
#include <limits>

namespace metropolis {

// The next representable double below 1 scales to 2^64 - 2048 on binary64.
// UINT64_MAX is therefore free to encode unconditional acceptance.
using Threshold = std::uint64_t;
constexpr Threshold always = std::numeric_limits<Threshold>::max();
static_assert(std::numeric_limits<double>::radix == 2 && std::numeric_limits<double>::digits < 64);

inline Threshold threshold(double probability) {
    if (probability >= 1.0) return always;
    if (probability <= 0.0) return 0;
    return static_cast<Threshold>(probability * 0x1p64);
}

template<class Engine>
inline bool accept(Threshold cutoff, Engine& engine) {
    if (cutoff == always) return true;
    if (cutoff == 0) return false;
    return engine() < cutoff;
}

// The audit compares represented probabilities with the full energy evaluator.
// Flooring at the integer threshold changes a probability by less than 2^-64.
inline double probability(Threshold cutoff) {
    return cutoff == always ? 1.0 : static_cast<double>(cutoff) * 0x1p-64;
}
}
