#pragma once

#include "FccExchangeProbabilities.h"

#ifdef NANOKMC_COMPONENT_PROFILE
#include <type_traits>
class SystemKMCBinaryThreshold;
class SystemKMCActiveFilteredPairModel;
#endif

// Both native binary evaluators retain their existing threshold lookup and
// cache policy. Only setup and the independent diagnostic use this adapter.
template<class Native>
class WithBinaryDifferenceProbabilities final : public Native {
public:
    explicit WithBinaryDifferenceProbabilities(const FccExchangeProbabilities::DifferenceRow& row)
        : supplied(row) {}
protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    typename Native::ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        // This adapter replaces thresholds only. Its two audited native bases
        // share the filtered trial; a new base may override the whole trial.
        if constexpr (std::is_same_v<Native, SystemKMCBinaryThreshold> ||
                      std::is_same_v<Native, SystemKMCActiveFilteredPairModel>)
            return this->template BindFilteredTrial<WithBinaryDifferenceProbabilities>(mode);
        throw std::runtime_error("Profiling requires a matching trial binding for this threshold adapter");
    }
#endif
    void InitializeAcceptanceState() override {
        Native::InitializeAcceptanceState();
        this->InstallBinaryThresholds(supplied);
        this->logging("FCC supplied probabilities: 15 signed-count thresholds");
    }
    double PairAcceptanceProbability(std::uint32_t first, std::uint32_t second, int) override {
        const auto descriptor = FccExchangeDescriptorReference(
            this->neighborSite, this->siteSpecies, first, second);
        return metropolis::probability(supplied[FccExchangeProbabilities::MaxDifference + descriptor.second]);
    }
private:
    FccExchangeProbabilities::DifferenceRow supplied;
};
