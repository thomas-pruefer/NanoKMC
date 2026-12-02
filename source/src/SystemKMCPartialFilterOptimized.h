#pragma once

#include "internal/SystemKMCPartialFilterCore.h"
#include <vector>
#include <cstdint>
#include <limits>
#include <cmath>

// Optimized partial structural-filter reference solver for the bundled
// binary FCC exchange model. Its candidate population follows the intermediate binary-alloy
// construction described in Appendix A of Bortz, Kalos & Lebowitz (1975):
// maintain A sites with at least one B neighbour, select one eligible A, then
// select a neighbour and retain residual structural/Metropolis rejection.
// DOI: 10.1016/0021-9991(75)90060-1. See docs/literature.md.
//
// The internal Core class supplies the validated eligible-site mechanics; this
// public solver adds cached local counts and avoids unused active-table work.
// This is a controlled literature/reference architecture, not a NanoKMC method.
class SystemKMCPartialFilterOptimized : public SystemKMCPartialFilterCore {

    public:
        SystemKMCPartialFilterOptimized();
        ~SystemKMCPartialFilterOptimized();

    protected:
        void InitSubSys() override;
        void DetermineBonds() override;
        void JumpAttempt() override;
#ifdef NANOKMC_COMPONENT_PROFILE
        ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override;
#endif
        template<nkprofile::Mode M> void JumpWithPolicy();
        void EvalSysStep(unsigned long long n) override;

    private:
        // Species-1 nearest-neighbour count on the fixed lattice coordinate
        // grid.  Only FCC sites are queried.  This simultaneously provides an
        // O(1) eligibility test and O(1) Metropolis rate-class evaluation.
        std::vector<unsigned char> speciesOneNeighborCount;

        unsigned long long CoordLinearIndexFast(int x, int y, int z) const;
        unsigned char SpeciesOneCountAt(int x, int y, int z) const;
        void SetSpeciesOneCountAt(int x, int y, int z, int value);
        void InitializeSpeciesOneNeighborCounts();
        double FastPairMetropolisProbability(int exchangeClass);
        template<nkprofile::Mode M>
        void RefreshExteriorAfterExchange(int x, int y, int z, int direction);
        void UpdateBondNumberAnalytically(int exchangeClass);
        void ValidateOptimizedStateOrAbort(const char* context);
        void ValidateFastProbabilitySampleOrAbort(const char* context);
};
