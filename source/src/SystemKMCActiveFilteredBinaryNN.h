#pragma once

#include "SystemKMCActiveFilteredBase.h"
#include "FccExchangeProbabilities.h"

#include <array>
#include <vector>
#include <cstdint>
#include <cmath>

// Conserved binary FCC exchange with homogeneous symmetric nearest-neighbour
// pair energies. The two endpoints' cached species-1 neighbour counts and the
// first endpoint label determine the signed class after structural selection.
class SystemKMCActiveFilteredBinaryNN : public SystemKMCActiveFilteredBase {

    public:
        SystemKMCActiveFilteredBinaryNN();
        ~SystemKMCActiveFilteredBinaryNN() override;

    protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<SystemKMCActiveFilteredBinaryNN>(mode);
    }
#endif
        const char* AcceptanceBackendName() const override {
            return "KMCActiveFilteredBinaryNN";
        }

        double PairAcceptanceProbability(std::uint32_t firstSite,
                                         std::uint32_t secondSite,
                                         int canonicalDirection) override;
        void InitializeAcceptanceState() override;
        void BeforeAcceptedLabelSwap(std::uint32_t firstSite, std::uint32_t secondSite,
                                     int oldFirstSpecies, int oldSecondSpecies,
                                     int canonicalDirection) noexcept override;
#ifdef NANOKMC_COMPONENT_PROFILE
        unsigned AcceptedCacheUpdatesPerSwap() const noexcept override {
            return 2 + 2 * SpectatorsPerEnd;
        }
#endif
        void ValidateAcceptanceStateOrAbort(const char* context) override;
        void BeforeExternalRelabel(std::uint32_t site, int oldLabel, int newLabel) noexcept override;
        int PairClassIndex(std::uint32_t firstSite, std::uint32_t secondSite) const;
        std::array<double, 15> classProbability{};

        std::vector<unsigned char> speciesOneNeighborCount;

        void InitializeNeighborCounts();
        void ValidateNeighborCountsOrAbort(const char* context) const;
};

class SystemKMCBinaryThreshold : public SystemKMCActiveFilteredBinaryNN {
protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<SystemKMCBinaryThreshold>(mode);
    }
    friend class SystemClass;
    bool HasFixedFccCountingGeometry() const noexcept;
#endif
    void InstallBinaryThresholds(const FccExchangeProbabilities::DifferenceRow& row) {
        classThreshold = row;
        std::transform(row.begin(), row.end(), classProbability.begin(), metropolis::probability);
    }
    void InitializeAcceptanceState() override;
    metropolis::Threshold PairAcceptanceThreshold(std::uint32_t firstSite,
                                                  std::uint32_t secondSite,
                                                  int direction) override;
private:
    std::array<metropolis::Threshold, 15> classThreshold{};
};

// Reuse one cached coordination count per site. Four additional shared-site
// reads determine the composition of the exchange pair's spectator union.
class SystemKMCUnionCountTable : public SystemKMCActiveFilteredBinaryNN {
public:
    explicit SystemKMCUnionCountTable(std::string publicId, const FccExchangeProbabilities& table)
        : backend(std::move(publicId) + " (native FCC compact union-count lookup)"),
          cutoffs(table) {}
protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<SystemKMCUnionCountTable>(mode);
    }
#endif
    const char* AcceptanceBackendName() const override { return backend.c_str(); }
    void InitializeAcceptanceState() override;
    metropolis::Threshold PairAcceptanceThreshold(std::uint32_t first, std::uint32_t second,
                                                  int direction) override;
    double PairAcceptanceProbability(std::uint32_t first, std::uint32_t second, int direction) override;
    void ValidateAcceptanceStateOrAbort(const char* context) override;
private:
    std::pair<int,int> ExchangeDescriptor(std::uint32_t first, std::uint32_t second,
                                          int direction) const;
    std::string backend;
    static constexpr int SharedCount = CoordinationNumber - SpectatorsPerEnd - 1;
    std::array<std::array<int,SharedCount>, CanonicalDirectionCount> sharedDirections{};
    FccExchangeProbabilities cutoffs;
};
