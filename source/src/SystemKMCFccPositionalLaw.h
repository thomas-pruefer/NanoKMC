#pragma once

#include "CoreModelPolicies.h"
#include "ExchangeTableValues.h"
#include "SystemKMCActiveFilteredBase.h"

// A native FCC conditional probability indexed by the ordered binary spectator labels.
// See docs/positional-exchange-input.md for the public coordinate convention.
class SystemKMCFccPositionalLaw : public WithoutOccupationCache<SystemKMCActiveFilteredBase> {
public:
    SystemKMCFccPositionalLaw(const std::string& publicId, const std::string& path,
                             ExchangeTableValues supplied = {})
        : solverId(publicId), probabilityPath(path), values(supplied) {}

protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<SystemKMCFccPositionalLaw>(mode);
    }
#endif
    const char* AcceptanceBackendName() const override { return solverId.c_str(); }

    void InitializeAcceptanceState() override {
        std::ifstream input(RunPath(probabilityPath));
        std::istringstream row;
        if (!input) CoreModelInputError(probabilityPath, "cannot open positional exchange table");
        std::string extra;
        if (!NextModelRow(input, row) || !(row >> width) || (width != 14 && width != 18) || row >> extra)
            CoreModelInputError(probabilityPath, "expected positional width 14 or 18 alone on the first row");
        const unsigned size = 1u << width;
        thresholds.clear();
        thresholds.reserve(size);
        while (NextModelRow(input, row)) {
            std::string field;
            while (row >> field) {
                if (thresholds.size() == size)
                    CoreModelInputError(probabilityPath, "extra positional probability after the last key");
                try {
                    thresholds.push_back(values.decode(field));
                } catch (const std::invalid_argument& error) {
                    CoreModelInputError(probabilityPath, values.isProbability() ?
                        "expected a finite positional probability in [0,1]" : error.what());
                }
            }
        }
        if (input.bad() || thresholds.size() != size)
            CoreModelInputError(probabilityPath, "expected exactly one probability for every positional key");
        if (width == 18) {
            for (int direction = 0; direction < CanonicalDirectionCount; ++direction) {
                const auto& exterior = stencils[direction].firstDirections;
                unsigned used = 0;
                for (int slot = 0; slot < CoordinationNumber; ++slot) {
                    if (slot == direction || std::find(exterior.begin(), exterior.end(), slot) != exterior.end())
                        continue;
                    if (used == sharedDirections[direction].size())
                        CoreModelInputError(probabilityPath, "unexpected FCC shared spectator count");
                    sharedDirections[direction][used++] = slot;
                }
                if (used != sharedDirections[direction].size())
                    CoreModelInputError(probabilityPath, "unexpected FCC shared spectator count");
            }
        }
        txtstream << "FCC positional probability input: " << width << " ordered spectator bits, "
                  << thresholds.size() << " supplied thresholds";
        logging(txtstream.str());
    }

    metropolis::Threshold PairAcceptanceThreshold(std::uint32_t firstSite, std::uint32_t secondSite,
                                                   int direction) override {
        const auto* first = &neighborSite[static_cast<std::size_t>(firstSite) * CoordinationNumber];
        const auto* second = &neighborSite[static_cast<std::size_t>(secondSite) * CoordinationNumber];
        const auto& stencil = stencils[direction];
        unsigned firstCode = 0, secondCode = 0, shared = 0;
        for (int i = 0; i < SpectatorsPerEnd; ++i) {
            firstCode = (firstCode << 1) | siteSpecies[first[stencil.firstDirections[i]]];
            secondCode = (secondCode << 1) | siteSpecies[second[stencil.secondDirections[i]]];
        }
        if (width == 18) {
            for (int slot : sharedDirections[direction])
                shared = (shared << 1) | siteSpecies[first[slot]];
        }
        if (siteSpecies[firstSite] == 1) std::swap(firstCode, secondCode);
        return thresholds[firstCode | (secondCode << 7) | (shared << 14)];
    }

    double PairAcceptanceProbability(std::uint32_t first, std::uint32_t second, int) override {
        return metropolis::probability(referenceThreshold(first, second));
    }

    void ValidateAcceptanceStateOrAbort(const char* context) override {
        const auto limit = std::min<std::size_t>(activeKeys.size(), 4096);
        for (std::size_t i = 0; i < limit; ++i) {
            const auto first = activeKeys[i] / CanonicalDirectionCount;
            const auto direction = activeKeys[i] % CanonicalDirectionCount;
            const auto second = neighborSite[static_cast<std::size_t>(first) * CoordinationNumber + direction];
            if (PairAcceptanceThreshold(first, second, direction) != referenceThreshold(first, second))
                CoreModelInputError(context, "positional probability disagrees with the full neighbour shells");
        }
    }

private:
    // Audit the address using intersections of the complete physical neighbour lists.
    metropolis::Threshold referenceThreshold(std::uint32_t a, std::uint32_t b) const {
        const auto* first = &neighborSite[static_cast<std::size_t>(a) * CoordinationNumber];
        const auto* second = &neighborSite[static_cast<std::size_t>(b) * CoordinationNumber];
        unsigned low = 0, high = 0, common = 0;
        for (int i = 0; i < CoordinationNumber; ++i) {
            if (first[i] != b) {
                if (std::find(second, second + CoordinationNumber, first[i]) == second + CoordinationNumber)
                    low = 2 * low + siteSpecies[first[i]];
                else if (width == 18)
                    common = 2 * common + siteSpecies[first[i]];
            }
            if (second[i] != a && std::find(first, first + CoordinationNumber, second[i]) == first + CoordinationNumber)
                high = 2 * high + siteSpecies[second[i]];
        }
        if (siteSpecies[a] == 1) std::swap(low, high);
        return thresholds[low + 128 * high + 16384 * common];
    }

    std::string solverId, probabilityPath;
    int width = 0;
    std::vector<metropolis::Threshold> thresholds;
    std::array<std::array<int, 4>, CanonicalDirectionCount> sharedDirections{};
    ExchangeTableValues values;
};
