#pragma once

#include "internal/SystemKMCBinaryRateBase.h"
#include <array>
#include <vector>
#include <cstdint>
#include <cmath>
#include <limits>

// Coarse rate-category rejection reference solver.
//
// Scientific role:
//   active unlike bonds -> coarse rate category -> category/member selection
//   -> residual acceptance using exact_rate/category_upper_bound.
//
// This follows the inverted-list / rate-envelope design lineage discussed by
// Schulze (2008) and demonstrated empirically by Saum, Schulze & Ratsch (2009).
// It is a controlled in-code literature/reference architecture, not a NanoKMC
// Active-Filtered method.  See docs/literature.md.
//
// For the bundled binary FCC NN benchmark there are eight exact Metropolis
// classes c=0..7.  RateCategoryCount groups those classes contiguously:
//   M=1: {0..7}                    (single majorant population)
//   M=2: {0..3}, {4..7}
//   M=4: {0,1}, {2,3}, {4,5}, {6,7}   [release default]
//   M=8: one exact class per category (rejection-free limiting case)
class SystemKMCRateCategoryOptimized : public SystemKMCBinaryRateBase {

    public:
        SystemKMCRateCategoryOptimized();
        ~SystemKMCRateCategoryOptimized();

    protected:
        void InitSubSys() override;
        void DetermineBonds() override;
        void JumpAttempt() override;
#ifdef NANOKMC_COMPONENT_PROFILE
        ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override;
#endif
        template<nkprofile::Mode M> void JumpWithPolicy();
        double MCSIncrementPerAttempt() const override;
        bool RecomputeMCSIncrementEveryAttempt() const override;
        void EvalSysStep(unsigned long long n) override;

    private:
        static constexpr int MaxCategoryCount = RateClassCount;
        static constexpr signed char InactiveCategory = -1;

        int rateCategoryCount;
        int rateCategoryWidth;
        std::array<std::vector<unsigned long long>, MaxCategoryCount> categoryBonds;
        std::array<double, MaxCategoryCount> categoryUpperProbability;
        std::vector<signed char> bondCategory;
        std::vector<unsigned long long> categoryRow;
        double totalMajorantWeight;
        double categoryClockIncrement;
        unsigned long long categoryEventCount;

        // Fixed-site caches. Shared ExchangeSites still owns the packed labels
        // and particle coordinates. Only the accepted pair changes species.
        std::vector<unsigned char> zeroNeighborCount;
        std::vector<unsigned char> speciesAtSite;

        struct RelativeSite { int x, y, z; };
        struct CountChange { unsigned char slot; signed char coefficient; };
        struct BondVisit {
            unsigned char first, second, direction;
            bool touchesExchange;
        };
        struct Stencil {
            std::vector<RelativeSite> sites;
            std::vector<CountChange> countChanges;
            std::vector<BondVisit> bonds;
        };
        std::array<Stencil, 6> stencils;
        // A site's closed radius-two FCC neighbourhood contains 55 sites.
        // Both endpoints' union contains at most 110, including periodic aliases.
        static constexpr std::size_t MaxLocalSites = 110;
        using LocalSites = std::array<unsigned long long, MaxLocalSites>;

        int CategoryForRateClass(int rateClass) const;
        void InitializeCategoryBounds();
        void InitializeZeroNeighborCounts();
        signed char RateClassAtSites(unsigned long long first, unsigned long long second) const;
        template<nkprofile::Mode M = nkprofile::Mode::Off>
        void AddCategoryBond(unsigned long long key, signed char category);
        template<nkprofile::Mode M>
        void RemoveCategoryBond(unsigned long long key);
        void RecalculateMajorantWeight();
        void UpdateClockIncrement();

        void BuildStencils();
        void ResolveSites(const Stencil& stencil, int x, int y, int z,
                          LocalSites& sites) const;
        template<nkprofile::Mode M>
        void RefreshAffected(const Stencil& stencil, const LocalSites& sites, int sign);
        template<nkprofile::Mode M>
        void RefreshBondKeyDifferential(unsigned long long key, signed char oldCategory,
                                        signed char exactClass);
        void ValidateOptimizedStateOrAbort(const char* context);
};
