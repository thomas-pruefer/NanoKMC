#pragma once

#include "internal/SystemKMCExactClassCore.h"
#include <array>
#include <vector>

// Optimized exact finite-rate-class reference solver for the bundled
// binary FCC exchange model. The design belongs to the established rejection-free/rate-class
// lineage: BKL/n-fold (1975), active-bond exact classes in Sadiq (1984), and
// finite-class list implementations such as Schulze (2002).
// Sadiq DOI: 10.1016/0021-9991(84)90028-7
// Schulze DOI: 10.1103/PhysRevE.65.036704
// See docs/literature.md for the claim/provenance boundary.
//
// The internal Core class supplies the validated class-list mechanics; this
// public solver adds cached local counts and differential class refresh. This is
// a controlled literature/reference architecture, not a NanoKMC method.
class SystemKMCExactClassOptimized : public SystemKMCExactClassCore {

    public:
        SystemKMCExactClassOptimized();
        ~SystemKMCExactClassOptimized();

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
        using Site = unsigned long long;
        using SiteRows = std::array<Site, 24>;  // Two FCC neighbour shells before overlap.
        std::vector<std::array<Site, 12>> neighbors;
        std::vector<unsigned char> zeroNeighborCount;
        std::vector<unsigned char> speciesAtSite;

        struct Visit {
            unsigned char direction;
            unsigned char canonical;
            bool touchesExchange;
        };
        struct EventRow {
            unsigned char end, direction;
            signed char coefficient;
            unsigned char visitCount;
            std::array<Visit, 12> visits;
        };
        struct EventPlan {
            unsigned char rowCount, countWrites;
            unsigned short incidenceCount;
            std::array<EventRow, 24> rows;
        };
        std::array<EventPlan, 6> eventPlans;

        // Current 6/Q clock value.  The base RunMC still requests it before
        // each event. The guard reads this cache without repeating the division.
        double optimizedClockIncrement;
        unsigned long long optimizedEventCount;

        void InitializeSiteTables();
        void BuildEventPlans();
        signed char RateClassAtSites(Site first, Site second) const;
        template<nkprofile::Mode M>
        void RefreshRows(const EventPlan& plan, const SiteRows& centers, int sign);
        void UpdateOptimizedClock();
        void ValidateOptimizedStateOrAbort(const char* context);
};
