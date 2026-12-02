#include "SystemKMCActiveFilteredBinaryNN.h"
#include "NanoKMCError.h"
#include "BinaryPairEnergies.h"
#include "BinaryCoordination.h"
#include <cassert>

#ifdef NANOKMC_COMPONENT_PROFILE
#include "WithBinaryDifferenceProbabilities.h"
bool SystemClass::DerivesFccBinaryWork() const noexcept {
    // Restrict the capability to the actual audited implementations. Even a
    // subclass with an explicit profiling binding can implement different work.
    const auto& implementation = typeid(*this);
    if (implementation != typeid(SystemKMCBinaryThreshold) &&
        implementation != typeid(WithBinaryDifferenceProbabilities<SystemKMCBinaryThreshold>))
        return false;
    return static_cast<const SystemKMCBinaryThreshold&>(*this).HasFixedFccCountingGeometry();
}

bool SystemKMCBinaryThreshold::HasFixedFccCountingGeometry() const noexcept {
    static_assert(CoordinationNumber == 12 && SpectatorsPerEnd == 7,
                  "Review the fixed FCC profile identities for this stencil");
    return isFcc && forwardOffsets.empty() && exchangeMask.empty() && NSpecies == 2 &&
           lx1 > 2 && ly1 > 2 && lz1 > 2;
}
#endif

SystemKMCActiveFilteredBinaryNN::SystemKMCActiveFilteredBinaryNN() {
}

SystemKMCActiveFilteredBinaryNN::~SystemKMCActiveFilteredBinaryNN() {
}

void SystemKMCActiveFilteredBinaryNN::InitializeNeighborCounts() {
    InitializeBinaryCoordination(speciesOneNeighborCount, siteSpecies, neighborSite, CoordinationNumber);
}

void SystemKMCActiveFilteredBinaryNN::InitializeAcceptanceState() {
    if (NSpecies != 2) {
        throw NanoKMCError("KMCActiveFilteredBinaryNN requires NSpecies=2. "
                           "Use KMCActiveFilteredGeneric for other species counts.");
    }

    classProbability = BinaryPairProbabilities(pairEnergies, Ea, kT);
    InitializeNeighborCounts();

    txtstream << "Active-Filtered BinaryNN: one species-1 coordination count per site, "
                 "signed pair-energy lookup and local count updates";
    logging(txtstream.str());
}

double SystemKMCActiveFilteredBinaryNN::PairAcceptanceProbability(
    std::uint32_t firstSite, std::uint32_t secondSite, int) {
    return classProbability[PairClassIndex(firstSite, secondSite)];
}

int SystemKMCActiveFilteredBinaryNN::PairClassIndex(
    std::uint32_t firstSite, std::uint32_t secondSite) const {
    const int firstSpecies = siteSpecies[firstSite];
    assert(firstSpecies < 2 && firstSpecies != siteSpecies[secondSite]);
    return BinaryCountClass(firstSpecies, speciesOneNeighborCount[firstSite],
                            speciesOneNeighborCount[secondSite], SpectatorsPerEnd);
}

void SystemKMCBinaryThreshold::InitializeAcceptanceState() {
    SystemKMCActiveFilteredBinaryNN::InitializeAcceptanceState();
    std::transform(classProbability.begin(), classProbability.end(),
                   classThreshold.begin(), metropolis::threshold);
}

void SystemKMCUnionCountTable::InitializeAcceptanceState() {
    if (NSpecies != 2) CoreModelInputError(backend, "requires NSpecies=2");
    InitializeNeighborCounts();
    for (int direction = 0; direction < CanonicalDirectionCount; ++direction) {
        const auto& exclusive = stencils[direction].firstDirections;
        std::size_t count = 0;
        for (int d = 0; d < CoordinationNumber; ++d) {
            if (d == direction || std::find(exclusive.begin(), exclusive.end(), d) != exclusive.end())
                continue;
            if (count >= SharedCount) CoreModelInputError(backend, "too many shared FCC neighbours");
            sharedDirections[direction][count++] = d;
        }
        if (count != SharedCount) CoreModelInputError(backend, "invalid shared FCC neighbour count");
    }
    logging("FCC supplied probabilities: 285 union-count thresholds");
}

std::pair<int,int> SystemKMCUnionCountTable::ExchangeDescriptor(
    std::uint32_t first, std::uint32_t second, int direction) const {
    const int firstCount = speciesOneNeighborCount[first];
    const int secondCount = speciesOneNeighborCount[second];
    const auto* neighbors = &neighborSite[static_cast<std::size_t>(first) * CoordinationNumber];
    int sharedCount = 0;
    for (int d : sharedDirections[direction]) sharedCount += siteSpecies[neighbors[d]];
    // The selected pair is 0/1, so the two coordination counts include one
    // endpoint atom of species 1. A shared spectator is present in both counts.
    const int q = firstCount + secondCount - 1 - sharedCount;
    const int dSi = 1 + (siteSpecies[first] == 1 ? firstCount - secondCount : secondCount - firstCount);
    assert(q >= 0 && q <= FccExchangeProbabilities::MaxQ);
    assert(std::abs(dSi) <= FccExchangeProbabilities::MaxDifference);
    return {q, dSi};
}

metropolis::Threshold SystemKMCUnionCountTable::PairAcceptanceThreshold(
    std::uint32_t first, std::uint32_t second, int direction) {
    const auto [q, dSi] = ExchangeDescriptor(first, second, direction);
    return cutoffs(q, dSi);
}

double SystemKMCUnionCountTable::PairAcceptanceProbability(
    std::uint32_t first, std::uint32_t second, int direction) {
    return metropolis::probability(PairAcceptanceThreshold(first, second, direction));
}

void SystemKMCUnionCountTable::ValidateAcceptanceStateOrAbort(const char* context) {
    ValidateNeighborCountsOrAbort(context);
    std::size_t checked = 0;
    for (std::uint32_t key : activeKeys) {
        if (checked++ >= 4096) break;
        const auto first = key / CanonicalDirectionCount;
        const int direction = static_cast<int>(key % CanonicalDirectionCount);
        const auto second = neighborSite[static_cast<std::size_t>(first) * CoordinationNumber + direction];
        const auto expected = FccExchangeDescriptorReference(neighborSite, siteSpecies, first, second);
        if (ExchangeDescriptor(first, second, direction) != expected ||
            PairAcceptanceThreshold(first, second, direction) != cutoffs(expected.first, expected.second)) {
            std::cerr << "FCC union-count descriptor mismatch at " << context << " key=" << key << std::endl;
            std::exit(2);
        }
    }
}

metropolis::Threshold SystemKMCBinaryThreshold::PairAcceptanceThreshold(
    std::uint32_t firstSite, std::uint32_t secondSite, int) {
    return classThreshold[PairClassIndex(firstSite, secondSite)];
}

void SystemKMCActiveFilteredBinaryNN::BeforeExternalRelabel(
    std::uint32_t site, int oldLabel, int newLabel) noexcept {
    ApplyBinaryRelabel(speciesOneNeighborCount, neighborSite, site, CoordinationNumber, newLabel - oldLabel);
}

void SystemKMCActiveFilteredBinaryNN::BeforeAcceptedLabelSwap(
    std::uint32_t firstSite, std::uint32_t secondSite,
    int oldFirstSpecies, int oldSecondSpecies, int direction) noexcept {
    const int change = oldSecondSpecies - oldFirstSpecies;
    const auto& stencil = stencils[direction];
    const auto* first = &neighborSite[static_cast<std::size_t>(firstSite) * CoordinationNumber];
    const auto* second = &neighborSite[static_cast<std::size_t>(secondSite) * CoordinationNumber];
    auto* counts = speciesOneNeighborCount.data();
    // Each endpoint sees its partner change. Four other neighbours are
    // common to both endpoints and receive a net change of zero.
    counts[secondSite] += change;
    counts[firstSite] -= change;
    for (std::size_t k = 0; k < stencil.firstDirections.size(); ++k) {
        counts[first[stencil.firstDirections[k]]] += change;
        counts[second[stencil.secondDirections[k]]] -= change;
    }
}

void SystemKMCActiveFilteredBinaryNN::ValidateNeighborCountsOrAbort(
    const char* context) const {
    for (std::uint32_t site = 0;
         site < static_cast<std::uint32_t>(TotalAtoms); ++site) {
        int brute = 0;
        const std::size_t base =
            static_cast<std::size_t>(site) * CoordinationNumber;
        for (int d = 0; d < CoordinationNumber; ++d) {
            brute += siteSpecies[neighborSite[base+d]] == 1 ? 1 : 0;
        }
        if (brute != static_cast<int>(speciesOneNeighborCount[site])) {
            std::cerr << "KMCActiveFilteredBinaryNN: cached-neighbour mismatch at "
                      << context << " site=" << site << std::endl;
            std::exit(2);
        }
    }

}

void SystemKMCActiveFilteredBinaryNN::ValidateAcceptanceStateOrAbort(
    const char* context) {
    ValidateNeighborCountsOrAbort(context);
    unsigned long long checked = 0;
    constexpr unsigned long long maxChecks = 4096ULL;
    for (std::uint32_t key : activeKeys) {
        if (checked >= maxChecks) break;
        const std::uint32_t firstSite = key / CanonicalDirectionCount;
        const int direction = static_cast<int>(key % CanonicalDirectionCount);
        const std::uint32_t secondSite =
            neighborSite[static_cast<std::size_t>(firstSite) *
                         CoordinationNumber + direction];
        const double cached = PairAcceptanceProbability(
            firstSite, secondSite, direction);
        // Independently count the change in unlike bonds over the two full
        // neighbour shells, excluding the unchanged mutual bond.
        int unlikeChange = 0;
        const int firstSpecies = siteSpecies[firstSite];
        const int secondSpecies = siteSpecies[secondSite];
        const auto* first = &neighborSite[static_cast<std::size_t>(firstSite) * CoordinationNumber];
        const auto* second = &neighborSite[static_cast<std::size_t>(secondSite) * CoordinationNumber];
        const int opposite = OppositeDirection(direction);
        for (int d = 0; d < CoordinationNumber; ++d) {
            if (d != direction) {
                const int s = siteSpecies[first[d]];
                unlikeChange += (s != secondSpecies) - (s != firstSpecies);
            }
            if (d != opposite) {
                const int s = siteSpecies[second[d]];
                unlikeChange += (s != firstSpecies) - (s != secondSpecies);
            }
        }
        if (unlikeChange % 2 || std::abs(unlikeChange) > 14) {
            std::cerr << "BinaryNN: invalid signed change in unlike bonds" << std::endl;
            std::exit(2);
        }
        const double reference = classProbability[7 + unlikeChange / 2];
        const double tol = 1e-14 * std::max(1.0, std::abs(reference));
        if (std::abs(cached-reference) > tol ||
            PairAcceptanceThreshold(firstSite, secondSite, direction) != metropolis::threshold(cached)) {
            std::cerr << "KMCActiveFilteredBinaryNN: probability mismatch at "
                      << context << " key=" << key << std::endl;
            std::exit(2);
        }
        ++checked;
    }
}
