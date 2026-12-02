#pragma once

#include "SystemKMCHomogenous.h"
#include "MetropolisThreshold.h"

#include <array>
#include <vector>
#include <cstdint>
#include <limits>
#include <cmath>
#include <algorithm>
#include <utility>
#include <type_traits>

class AcceptedExchangeLog;

// Newman-Barkema structural filtering for conserved site exchanges. See Newman
// and Barkema, Monte Carlo Methods in Statistical Physics (1999), and the
// exchange application of Paul, Puri and Rieger (2005) in docs/literature.md.
//
// For N sites of degree z there are N*z/2 undirected exchange opportunities.
// The dense list holds one key per eligible edge: all unlike neighbours by
// default, or the unlike pairs permitted by a symmetric species mask. Select
// a row uniformly from its pre-proposal population B. The evaluator then
// applies the model's conditional acceptance (e.g. Metropolis from a physical
// energy change, or a supplied exchange probability).
//
// A selected proposal credits z/(2*B) MCS in mean mode, including a rejection.
// Exact mode samples the original trials through the next eligible proposal
// with success probability B/(N*z/2); N original trials make one MCS. A wait
// can span observations. An empty list consumes no proposal in either mode.
//
// Fixed FCC and configured regular graphs use the same exchange lifecycle.
// On acceptance the evaluator repairs its descriptors using the old labels,
// then the engine commits the site labels and repairs incident eligibility.
class SystemKMCActiveFilteredBase : public SystemKMCHomogenous {

    public:
        SystemKMCActiveFilteredBase();
        ~SystemKMCActiveFilteredBase() override;
        void EnableAcceptedEvents();
        void FlushAcceptedEvents();
        void CloseAcceptedEvents();
        void SessionAdvanceTo(std::uint64_t target);
        std::uint64_t SessionAttempt() const;
        std::vector<int> SessionRead(const std::vector<std::uint32_t>& sites) const;
        std::vector<std::array<int,3>> SessionCoordinates(const std::vector<std::uint32_t>& sites) const;
        std::vector<std::string> SessionSpeciesNames() const;
        std::vector<long> SessionInventory() const { return {AtomNumber, AtomNumber + NSpecies}; }
        void SessionApply(const std::vector<std::pair<std::uint32_t, int>>& changes);
        std::uint64_t SessionEligible() const;
        std::uint64_t SessionAccepted() const;
        std::uint64_t SessionSelected() const;
        std::uint64_t SessionSites() const;
        void SessionValidate();
        bool SessionTracksParticles() const { return trackParticleIdentity; }

    protected:
        static constexpr int CoordinationNumber = 12;
        static constexpr int CanonicalDirectionCount = 6;
        static constexpr int SpectatorsPerEnd = 7;
        struct PairStencil {
            std::array<int, SpectatorsPerEnd> firstDirections{};
            std::array<int, SpectatorsPerEnd> secondDirections{};
        };
        std::array<PairStencil, CanonicalDirectionCount> stencils{};
        bool hasPairEnergies = false;
        std::vector<double> pairEnergies; // row-major [species * NSpecies + other]
        static constexpr std::uint32_t InvalidRow32 =
            std::numeric_limits<std::uint32_t>::max();
        static constexpr std::uint32_t InvalidSite32 =
            std::numeric_limits<std::uint32_t>::max();

        struct LocalPairEnvironment {
            std::uint32_t firstSite = 0;
            std::uint32_t secondSite = 0;
            int selectedDirection = 0;
            int firstSpecies = 0;
            int secondSpecies = 0;
            std::array<std::uint32_t, CoordinationNumber> firstNeighborSite{};
            std::array<std::uint32_t, CoordinationNumber> secondNeighborSite{};
            std::array<int, CoordinationNumber> firstNeighborSpecies{};
            std::array<int, CoordinationNumber> secondNeighborSpecies{};
        };

        void InitSubSys() override;
        void ConfigureTracking(const std::string& mode) override;
        void DetermineBonds() override;
        void JumpAttempt() override;
        void JumpAttemptConfigured();
#ifdef NANOKMC_COMPONENT_PROFILE
        template<class Owner>
        ProfileTrial BindFilteredTrial(nkprofile::Mode mode) const {
            RequireProfileTrialOwner<Owner>();
            return SharedFilteredTrial(mode);
        }
        ProfileTrial SharedFilteredTrial(nkprofile::Mode mode) const;
        virtual bool UsesConfiguredExchange() const noexcept { return false; }
        virtual unsigned AcceptedCacheUpdatesPerSwap() const noexcept { return 0; }
#endif
        void FinishEvolutionInterval() override;
        std::vector<std::uint32_t> particleAtSite;
        void EvalSysStep(unsigned long long n) override;
        void CopyOccupationFrame(std::vector<unsigned char>& frame) const override;
        unsigned long long CountUnequalBenchmarkBonds() const override;
        int BenchmarkDegree() const override { return directionCount; }
        bool BenchmarkUsesFcc() const override { return isFcc; }

        // Acceptance-backend interface. Candidate selection remains purely
        // structural in all Active-Filtered implementations.
        virtual const char* AcceptanceBackendName() const = 0;
        virtual double PairAcceptanceProbability(std::uint32_t firstSite,
                                                 std::uint32_t secondSite,
                                                 int canonicalDirection) = 0;
        virtual metropolis::Threshold PairAcceptanceThreshold(std::uint32_t firstSite,
                                                             std::uint32_t secondSite,
                                                             int direction) {
            return metropolis::threshold(PairAcceptanceProbability(firstSite, secondSite, direction));
        }

        // Build evaluator state from this run's topology, labels and parameters.
        virtual void InitializeAcceptanceState() = 0;
        // Called only on acceptance. Both site labels are still the old labels.
        // The engine commits the swap and then repairs structural membership.
        virtual void BeforeAcceptedLabelSwap(std::uint32_t firstSite, std::uint32_t secondSite,
                                             int oldFirstSpecies, int oldSecondSpecies,
                                             int canonicalDirection) noexcept = 0;
        // Apply one descriptor delta before the engine writes this site's new
        // label. Earlier sites in the validated, site-sorted batch are committed.
        virtual void BeforeExternalRelabel(std::uint32_t site, int oldLabel, int newLabel) noexcept = 0;
        virtual void ValidateAcceptanceStateOrAbort(const char* context);

        // Fixed sites in public coordinate order for the chosen exchange graph.
        // siteSpecies follows the site index throughout particle exchanges.
        std::vector<int> fixedX;
        std::vector<int> fixedY;
        std::vector<int> fixedZ;
        std::vector<std::uint32_t> coordToSite;
        std::vector<std::uint32_t> neighborSite; // [site*directionCount + direction]
        std::vector<unsigned char> siteSpecies;

        // A key encodes site * canonicalCount + forward direction. Each eligible
        // key has activeRow[activeKeys[row]] == row; absent keys have InvalidRow32.
        std::vector<std::uint32_t> activeKeys;
        std::vector<std::uint32_t> activeRow;

        bool isFcc = true;
        int canonicalCount = CanonicalDirectionCount;
        int directionCount = CoordinationNumber;
        std::vector<unsigned char> exchangeMask;
        std::uint32_t CanonicalBondKey(std::uint32_t site, int direction) const;

        unsigned long long CoordLinearIndex(int x, int y, int z) const;
        std::uint32_t OffsetSite(std::uint32_t site, const std::array<int,3>& offset, int sign) const;
        void NeighborCoords(int x, int y, int z, int direction,
                            int& xn, int& yn, int& zn) const;
        void BuildFixedTopology();
        void ConfigureTopology();
        void InitializePairStencils();
        void ReadPairEnergies();
        void InitializeSiteSpeciesCache();
        void InitializeFastActiveList();

        enum class ExchangeRule { Binary, AllUnlike, Mask };
        template<bool FixedFcc, ExchangeRule Rule, nkprofile::Mode M, bool DeriveFccWork>
        void UpdateEndpointBonds(std::uint32_t site, std::uint32_t partner,
                                 int oldSpecies, int newSpecies);
        template<bool FixedFcc, bool Masked, bool NativeThreshold,
                 nkprofile::Mode M, bool DeriveFccWork = false>
        void JumpUsingPolicy();
        using TrialMethod = void (SystemKMCActiveFilteredBase::*)();
        // The legacy configurable off route keeps its existing member target.
        // Enabled advancement holds a direct entry to the chosen numerical kernel.
        template<nkprofile::Mode M>
        using ConfiguredTarget = std::conditional_t<M == nkprofile::Mode::Off, TrialMethod, ProfileTrial>;
        template<bool FixedFcc, bool Masked, nkprofile::Mode M>
        static ConfiguredTarget<M> ConfiguredKernel();
        template<nkprofile::Mode M> ConfiguredTarget<M> ConfiguredTrial() const;
        TrialMethod configuredTrial = nullptr;
#ifdef NANOKMC_COMPONENT_PROFILE
        template<bool FixedFcc, bool Masked, bool NativeThreshold, nkprofile::Mode M, bool DeriveFccWork = false>
        static void RunFilteredTrial(SystemClass& system);
        template<nkprofile::Mode M> ProfileTrial ProfiledTrial() const;
        unsigned cacheUpdatesPerSwap = 0;
#endif
        std::vector<std::array<int, 3>> forwardOffsets;
        bool Eligible(int a, int b) const {
            return exchangeMask.empty() ? a != b : exchangeMask[a * NSpecies + b] != 0;
        }
        template<nkprofile::Mode M = nkprofile::Mode::Off>
        void AddActiveKey(std::uint32_t key);
        template<nkprofile::Mode M = nkprofile::Mode::Off>
        void RemoveActiveKey(std::uint32_t key);

        void ConfigureAttemptClock(const std::string& mode) override;
        template<nkprofile::Mode M> void AdvanceExactClockPolicy(unsigned long long targetMCS, ProfileTrial trial);
        void AdvanceExactClock(unsigned long long targetMCS) override;
#ifdef NANOKMC_COMPONENT_PROFILE
        void AdvanceExactClockSummary(unsigned long long targetMCS, ProfileTrial trial) override;
        void AdvanceExactClockDetailed(unsigned long long targetMCS, ProfileTrial trial) override;
#endif
        void SaveAttemptCheckpoint() override;
        void Zip() override;
        void InitializeAttemptCheckpoint();
        std::uint64_t AttemptCheckpointFingerprint() const;
        // In exact mode zero requests a new wait, positive values count the
        // remaining original trials through the next eligible proposal.
        static constexpr std::uint64_t MeanClock = std::numeric_limits<std::uint64_t>::max();
        std::uint64_t pendingAttempts = MeanClock;
        std::uint64_t clockModelFingerprint = 0;

        void GatherLocalPairEnvironment(std::uint32_t firstSite,
                                        std::uint32_t secondSite,
                                        int canonicalDirection,
                                        LocalPairEnvironment& env) const;

        int OppositeDirection(int direction) const;
        void ValidateBaseStateOrAbort(const char* context);
        template<nkprofile::Mode M> void AdvanceOriginalAttempts(std::uint64_t count, std::uint64_t endAttempt, ProfileTrial trial);
        std::uint64_t sessionAttempt = 0;
        std::unique_ptr<AcceptedExchangeLog> acceptedEvents;
        std::uint64_t exactEventAttempt = 0;
};

// These evaluators read occupations at proposal time. Immutable model tables
// and topology stencils need initialization only; neither label change updates them.
template<class Solver>
class WithoutOccupationCache : public Solver {
protected:
    void InitializeAcceptanceState() override {}
    void BeforeAcceptedLabelSwap(std::uint32_t, std::uint32_t, int, int, int) noexcept final {}
    void BeforeExternalRelabel(std::uint32_t, int, int) noexcept final {}
};

template<class Solver>
class WithConfiguredExchange : public Solver {
    void JumpAttempt() override { this->JumpAttemptConfigured(); }
#ifdef NANOKMC_COMPONENT_PROFILE
    bool UsesConfiguredExchange() const noexcept override { return true; }
    typename Solver::ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return this->template BindFilteredTrial<WithConfiguredExchange>(mode);
    }
#endif
};
