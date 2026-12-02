#include "SystemKMCActiveFilteredGeneric.h"
#include "BinaryPairEnergies.h"
#include "EnergyConditioning.h"

SystemKMCActiveFilteredGeneric::SystemKMCActiveFilteredGeneric() {
}

SystemKMCActiveFilteredGeneric::~SystemKMCActiveFilteredGeneric() {
}

double SystemKMCActiveFilteredGeneric::AcceptanceProbabilityFromEnvironment(
    const LocalPairEnvironment& env) {
    const int a = env.firstSpecies;
    const int b = env.secondSpecies;
    if (a == b) {
        std::cerr << "ActiveFilteredGeneric: inactive pair passed to evaluator"
                  << std::endl;
        std::exit(2);
    }

    // The reference sum uses both ordered NN shells. Each endpoint contributes
    // its change in incident bond energy. The mutual bond cancels because the
    // pair matrix is symmetric. The fallback gives -Ea/2 to each equal bond.
    const int firstMutualDirection = env.selectedDirection;
    const int secondMutualDirection = OppositeDirection(firstMutualDirection);

    if (hasPairEnergies) {
        const auto* rowA = pairEnergies.data() + a * NSpecies;
        const auto* rowB = pairEnergies.data() + b * NSpecies;
        long double delta = 0;
        for (int d = 0; d < CoordinationNumber; ++d) {
            if (d != firstMutualDirection) {
                const int s = env.firstNeighborSpecies[d];
                delta += static_cast<long double>(rowB[s]) - rowA[s];
            }
            if (d != secondMutualDirection) {
                const int s = env.secondNeighborSpecies[d];
                delta += static_cast<long double>(rowA[s]) - rowB[s];
            }
        }
        return delta <= 0 ? 1.0 : std::exp(static_cast<double>(-delta / kT));
    }

    int sameBefore = 0;
    int sameAfter = 0;
    for (int d = 0; d < CoordinationNumber; ++d) {
        if (d != firstMutualDirection) {
            const int s = env.firstNeighborSpecies[d];
            sameBefore += (s == a) ? 1 : 0;
            sameAfter  += (s == b) ? 1 : 0;
        }
        if (d != secondMutualDirection) {
            const int s = env.secondNeighborSpecies[d];
            sameBefore += (s == b) ? 1 : 0;
            sameAfter  += (s == a) ? 1 : 0;
        }
    }

    const double before = -0.5 * Ea * static_cast<double>(sameBefore);
    const double after  = -0.5 * Ea * static_cast<double>(sameAfter);
    const double deltaE = after - before;
    if (deltaE <= 0.0) return 1.0;
    return std::exp(-deltaE / kT);
}

double SystemKMCActiveFilteredGeneric::PairAcceptanceProbability(
    std::uint32_t firstSite, std::uint32_t secondSite,
    int canonicalDirection) {
    LocalPairEnvironment env;
    GatherLocalPairEnvironment(firstSite, secondSite, canonicalDirection, env);
    return AcceptanceProbabilityFromEnvironment(env);
}

void SystemKMCActiveFilteredPairModel::InitializeAcceptanceState() {
    if (hasPairEnergies && (NSpecies > 2 || InputParam("ExchangeMaskFile", "nanokmc.in") != "-1"))
        energy_conditioning::checkFccPairs(pairEnergies, kT);
    // For two species the signed difference in the two external species-1
    // counts determines the exchange energy for every symmetric pair matrix.
    // For the default many-species model, count the change in equal bonds.
    if (NSpecies == 2) {
        const auto probabilities = BinaryPairProbabilities(pairEnergies, Ea, kT);
        std::transform(probabilities.begin(), probabilities.end(),
                       binaryThreshold.begin(), metropolis::threshold);
    } else if (!hasPairEnergies) {
        const long double energyUnit = 0.5L * Ea;
        for (int count = -MaxEqualBondChange; count <= MaxEqualBondChange; ++count) {
            const long double delta = count * energyUnit;
            const double p = delta <= 0 ? 1.0 : std::exp(static_cast<double>(-delta / kT));
            countThreshold[count + MaxEqualBondChange] = metropolis::threshold(p);
        }
    } else {
        // D[a,b,s] is the energy change for replacing A by B beside S.
        // A swap contributes D around its first endpoint and -D around its second.
        pairDifferences.resize(static_cast<std::size_t>(NSpecies) * NSpecies * NSpecies);
        for (int a = 0; a < NSpecies; ++a) {
            for (int b = 0; b < NSpecies; ++b) {
                for (int s = 0; s < NSpecies; ++s) {
                    pairDifferences[(a * NSpecies + b) * NSpecies + s] =
                        static_cast<long double>(pairEnergies[b * NSpecies + s]) -
                        pairEnergies[a * NSpecies + s];
                }
            }
        }
        logging("FCC pair-difference sum: explicit pair energies");
    }
}

metropolis::Threshold SystemKMCActiveFilteredPairModel::PairAcceptanceThreshold(
    std::uint32_t firstSite, std::uint32_t secondSite, int direction) {
    const auto& stencil = stencils[direction];
    const auto* first = &neighborSite[static_cast<std::size_t>(firstSite) * CoordinationNumber];
    const auto* second = &neighborSite[static_cast<std::size_t>(secondSite) * CoordinationNumber];
    const int a = siteSpecies[firstSite];
    if (NSpecies == 2) {
        int difference = 0;
        for (std::size_t i = 0; i < stencil.firstDirections.size(); ++i) {
            difference += siteSpecies[second[stencil.secondDirections[i]]];
            difference -= siteSpecies[first[stencil.firstDirections[i]]];
        }
        return binaryThreshold[7 + (a == 0 ? difference : -difference)];
    }
    const int b = siteSpecies[secondSite];
    if (!hasPairEnergies) {
        int lostEqualBonds = 0;
        for (std::size_t i = 0; i < stencil.firstDirections.size(); ++i) {
            const int s = siteSpecies[first[stencil.firstDirections[i]]];
            const int t = siteSpecies[second[stencil.secondDirections[i]]];
            lostEqualBonds += (s == a) - (s == b) + (t == b) - (t == a);
        }
        return countThreshold[MaxEqualBondChange + lostEqualBonds];
    }
    const int pair = a * NSpecies + b;
    const auto* row = &pairDifferences[pair * NSpecies];
    long double delta = 0;
    for (std::size_t i = 0; i < stencil.firstDirections.size(); ++i) {
        const int s = siteSpecies[first[stencil.firstDirections[i]]];
        const int t = siteSpecies[second[stencil.secondDirections[i]]];
        delta += row[s] - row[t];
    }
    return delta <= 0 ? metropolis::always :
        metropolis::threshold(std::exp(static_cast<double>(-delta / kT)));
}

void SystemKMCActiveFilteredPairModel::ValidateAcceptanceStateOrAbort(const char* context) {
    const std::size_t checks = std::min<std::size_t>(activeKeys.size(), 4096);
    for (std::size_t i = 0; i < checks; ++i) {
        const auto key = activeKeys[i];
        const auto first = key / CanonicalDirectionCount;
        const int direction = key % CanonicalDirectionCount;
        const auto second = neighborSite[static_cast<std::size_t>(first) * CoordinationNumber + direction];
        const auto fused = metropolis::probability(PairAcceptanceThreshold(first, second, direction));
        const auto full = PairAcceptanceProbability(first, second, direction);
        if (std::abs(fused - full) > 1e-12) {
            std::cerr << "ActiveFilteredGeneric: pair energy audit failed at " << context
                      << ", bond " << key << ", fused=" << fused << ", full=" << full << std::endl;
            std::exit(2);
        }
    }
}
