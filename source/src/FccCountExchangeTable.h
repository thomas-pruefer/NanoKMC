#pragma once

#include "MetropolisThreshold.h"
#include "ExchangeTableValues.h"

#include <array>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Homogeneous isotropic pair energies and nearest-neighbour exchanges on FCC.
// The seven exclusive sites on either side give S signed count differences
// whose sum is zero. Encode the first S-1 directly in balanced base 15.
class FccCountExchangeTable {
public:
    static constexpr int MaxSpecies = 5;

    void initialize(int speciesCount, const std::vector<double>& pairEnergies, double kT) {
        if (speciesCount < 3 || speciesCount > MaxSpecies ||
            pairEnergies.size() != static_cast<std::size_t>(speciesCount * speciesCount) ||
            !std::isfinite(kT) || kT <= 0.0) {
            throw std::invalid_argument("FCC count table requires 3-5 species, a dense pair matrix, and positive kT");
        }

        const int entriesPerPair = initializeLayout(speciesCount);
        const int origin = entriesPerPair / 2;
        for (int a = 0; a < speciesCount; ++a) {
            for (int b = a + 1; b < speciesCount; ++b) {
                const int block = centers[a][b] - origin;
                for (int index = 0; index < entriesPerPair; ++index) {
                    const Counts counts = decode(index, speciesCount);
                    if (!reachable(counts)) continue;
                    long double sum = 0.0L;
                    long double correction = 0.0L;
                    for (int species = 0; species < speciesCount; ++species) {
                        const long double count = counts[species];
                        if (count == 0) continue;
                        // Sum both incident energies without subtracting a possibly
                        // huge coefficient from the energy of an absent species.
                        addCompensated(count * pairEnergies[b * speciesCount + species], sum, correction);
                        addCompensated(-count * pairEnergies[a * speciesCount + species], sum, correction);
                    }
                    const long double delta = sum + correction;
                    if (delta > 0.0L) {
                        const double probability = std::exp(static_cast<double>(-delta / kT));
                        thresholds[block + index] = metropolis::threshold(probability);
                    }
                }
            }
        }
    }

    // Each row identifies one reachable environment for the canonical pair a<b:
    // a b d0 ... d(S-2) probability. Comments start with '#'.
    void load(int speciesCount, const std::string& filename, const ExchangeTableValues& values = {}) {
        if (speciesCount < 3 || speciesCount > MaxSpecies) {
            throw std::invalid_argument("FCC count probability files require 3-5 species");
        }
        std::ifstream file(filename);
        if (!file) throw std::invalid_argument("cannot open count probability file " + filename);
        FccCountExchangeTable loaded;
        const int entriesPerPair = loaded.initializeLayout(speciesCount);
        std::vector<bool> supplied(loaded.thresholds.size());
        std::string line;
        int lineNumber = 0;
        while (std::getline(file, line)) {
            ++lineNumber;
            std::istringstream row(line.substr(0, line.find('#')));
            row >> std::ws;
            if (row.eof()) continue;
            const auto error = [&](const char* reason) {
                return std::invalid_argument(filename + ":" + std::to_string(lineNumber) + ": " + reason);
            };
            const auto readInteger = [&](int& value) {
                return static_cast<bool>(row >> value) &&
                       (row.eof() || std::isspace(static_cast<unsigned char>(row.peek())));
            };
            int a, b;
            if (!readInteger(a) || !readInteger(b) || !(a >= 0 && a < b && b < speciesCount)) {
                throw error("expected an unordered exchange pair with 0 <= a < b < NSpecies");
            }
            Counts counts{};
            int signedKey = 0;
            for (int species = 0; species < speciesCount - 1; ++species) {
                int count;
                if (!readInteger(count) || count < -SitesPerSide || count > SitesPerSide) {
                    throw error("expected a signed count difference between -7 and 7");
                }
                counts[species] = count;
                counts[speciesCount - 1] -= count;
                signedKey += count * loaded.weights[species];
            }
            if (!reachable(counts)) throw error("unreachable seven-per-side FCC counts");
            std::string token;
            if (!(row >> token)) throw error("expected an exchange table value");
            row >> std::ws;
            if (!row.eof()) throw error("unexpected fields after probability");
            const int index = loaded.centers[a][b] + signedKey;
            if (supplied[index]) throw error("duplicate count probability");
            try {
                loaded.thresholds[index] = values.decode(token);
            } catch (const std::invalid_argument& invalid) {
                throw error(invalid.what());
            }
            supplied[index] = true;
        }
        if (file.bad()) throw std::invalid_argument("error reading count probability file " + filename);
        for (int a = 0; a < speciesCount; ++a) {
            for (int b = a + 1; b < speciesCount; ++b) {
                const int block = loaded.centers[a][b] - entriesPerPair / 2;
                for (int index = 0; index < entriesPerPair; ++index) {
                    if (supplied[block + index]) continue;
                    const auto counts = decode(index, speciesCount);
                    if (!reachable(counts)) continue;
                    std::ostringstream missing;
                    missing << filename << ": missing reachable count probability for " << a << " " << b;
                    for (int species = 0; species < speciesCount - 1; ++species) missing << " " << counts[species];
                    throw std::invalid_argument(missing.str());
                }
            }
        }
        *this = std::move(loaded);
    }

    int weight(int species) const { return weights[species]; }

    // signedKey = sum(weight(s)) on the first side minus the same sum on the second.
    metropolis::Threshold lookup(int firstSpecies, int secondSpecies, int signedKey) const {
        assert(firstSpecies != secondSpecies);
        const int oriented = firstSpecies < secondSpecies ? signedKey : -signedKey;
        return thresholds[centers[firstSpecies][secondSpecies] + oriented];
    }

    std::size_t entryCount() const { return thresholds.size(); }

private:
    static constexpr int SitesPerSide = 7;
    static constexpr int Width = 2 * SitesPerSide + 1;
    using Counts = std::array<int, MaxSpecies>;

    static void addCompensated(long double term, long double& sum, long double& correction) {
        const long double next = sum + term;
        if (std::abs(sum) >= std::abs(term)) correction += (sum - next) + term;
        else correction += (term - next) + sum;
        sum = next;
    }

    static Counts decode(int index, int speciesCount) {
        Counts counts{};
        for (int species = 0; species < speciesCount - 1; ++species) {
            counts[species] = index % Width - SitesPerSide;
            counts[speciesCount - 1] -= counts[species];
            index /= Width;
        }
        return counts;
    }

    static bool reachable(const Counts& counts) {
        // The sum is zero; the number of excess neighbours on either side is the same.
        int positive = 0;
        for (int count : counts) if (count > 0) positive += count;
        return positive <= SitesPerSide;
    }

    int initializeLayout(int speciesCount) {
        weights.fill(0);
        int entriesPerPair = 1;
        for (int species = 0; species < speciesCount - 1; ++species) {
            weights[species] = entriesPerPair;
            entriesPerPair *= Width;
        }
        int nextBlock = 0;
        for (int a = 0; a < speciesCount; ++a) {
            for (int b = a + 1; b < speciesCount; ++b) {
                centers[a][b] = centers[b][a] = nextBlock + entriesPerPair / 2;
                nextBlock += entriesPerPair;
            }
        }
        thresholds.assign(nextBlock, metropolis::always);
        return entriesPerPair;
    }

    std::array<int, MaxSpecies> weights{};
    std::array<std::array<int, MaxSpecies>, MaxSpecies> centers{};
    std::vector<metropolis::Threshold> thresholds;
};
