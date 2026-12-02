// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#include "SystemKMCActiveFilteredBinaryNN.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>

// A large range makes a rejection in the production RandomIndex helper observable
// without waiting for an extremely rare retry in a small physical simulation.
class RNGProbe : public SystemKMCBinaryThreshold {
public:
    template<nkprofile::Mode M>
    void check(const std::filesystem::path& destination, std::ostream& result, const char* mode) {
        std::filesystem::create_directory(destination);
        std::mt19937_64 expected(1);
        InitializeRandom(1);
        const auto bound = (std::uint64_t{1} << 63) + 1;
        const auto rejectBelow = (std::uint64_t{1} << 63) - 1;
        if constexpr (M != nkprofile::Mode::Off) {
            profile_ = std::make_unique<nkprofile::Collector>(destination / "profile",
                         M == nkprofile::Mode::Detailed, 123, false);
            profile_->start(1, 0, {});
        }
        const auto start = nkprofile::Clock::now();
        if (RandomIndex<M>(1) != 0 || RandomAccept<M>(0.0) || !RandomAccept<M>(1.0)
            || randomStream.engine != expected)
            throw std::runtime_error("zero-word call consumed RNG state");
        unsigned words = 1;
        auto value = expected();
        while (value < rejectBelow) { value = expected(); ++words; }
        if (words <= 1 || RandomIndex<M>(bound) != value % bound || randomStream.engine != expected)
            throw std::runtime_error("bounded-index retry disagrees with generator replay");
        const auto selectorWords = words;
        const auto uniform = static_cast<double>(expected() >> 11) / 9007199254740992.0;
        const bool accepted = expected() < (std::uint64_t{1} << 63);
        words += 2;
        if (RandomUnit<M>() != uniform || RandomAccept<M>(0.5) != accepted || randomStream.engine != expected)
            throw std::runtime_error("uniform or finite acceptance lost an RNG word");
        const auto end = nkprofile::Clock::now();
        if constexpr (M != nkprofile::Mode::Off) profile_->end(start, end, 1, {});
        result << mode << ',' << selectorWords << ',' << words << '\n';
    }
};

int main(int argc, char** argv) try {
    if (argc != 2) throw std::runtime_error("expected a fresh output directory");
    const std::filesystem::path out(argv[1]);
    std::ofstream result(out / "words.csv");
    result << "mode,selector_words,total_words\n";
    RNGProbe{}.check<nkprofile::Mode::Off>(out/"off", result, "off");
    RNGProbe{}.check<nkprofile::Mode::Summary>(out/"summary", result, "summary");
    RNGProbe{}.check<nkprofile::Mode::Detailed>(out/"detailed", result, "detailed");
    result.close();
    if (!result) throw std::runtime_error("writing RNG probe failed");
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
