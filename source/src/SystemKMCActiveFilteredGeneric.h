#pragma once

#include "SystemKMCActiveFilteredBase.h"

// General Active-Filtered local-environment backend.
//
// Candidate filtering, selection, timing and active-list updates are inherited
// unchanged from SystemKMCActiveFilteredBase. This backend reconstructs the
// ordered nearest-neighbour environment only after a candidate has been
// selected. The bundled default Hamiltonian is a symmetric homogeneous model:
// an equal-species NN bond contributes -Ea/2 and an unlike bond contributes 0.
// The local-environment representation preserves species labels and neighbour
// order. The factory chooses a concrete evaluator by geometry, law and species
// count. See docs/architecture.md for the fixed-FCC and configured branches.
//
// An ordered-environment evaluator overrides AcceptanceProbabilityFromEnvironment
// and supplies its cache lifecycle, or derives from WithoutOccupationCache
// instantiated on this class when it reads the occupations directly.
class SystemKMCActiveFilteredGeneric : public SystemKMCActiveFilteredBase {

    public:
        SystemKMCActiveFilteredGeneric();
        ~SystemKMCActiveFilteredGeneric() override;

    protected:
        const char* AcceptanceBackendName() const override {
            return "KMCActiveFilteredGeneric";
        }

        double PairAcceptanceProbability(std::uint32_t firstSite,
                                         std::uint32_t secondSite,
                                         int canonicalDirection) override;

        virtual double AcceptanceProbabilityFromEnvironment(
            const LocalPairEnvironment& env);
};

// Built-in homogeneous pair model. Custom models deriving from
// SystemKMCActiveFilteredGeneric retain the ordered-environment virtual hook.
class SystemKMCActiveFilteredPairModel : public WithoutOccupationCache<SystemKMCActiveFilteredGeneric> {
protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<SystemKMCActiveFilteredPairModel>(mode);
    }
#endif
    void InstallBinaryThresholds(const std::array<metropolis::Threshold, 15>& row) {
        binaryThreshold = row;
    }
    void InitializeAcceptanceState() override;
    metropolis::Threshold PairAcceptanceThreshold(std::uint32_t firstSite, std::uint32_t secondSite,
                                                  int canonicalDirection) override;
    void ValidateAcceptanceStateOrAbort(const char* context) override;

private:
    static constexpr int MaxEqualBondChange = 14; // seven external bonds per endpoint
    std::array<metropolis::Threshold, 15> binaryThreshold{};
    std::array<metropolis::Threshold, 2 * MaxEqualBondChange + 1> countThreshold{};
    // Indexed by [old species][new species][spectator species].
    std::vector<long double> pairDifferences;
};
