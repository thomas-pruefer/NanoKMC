#pragma once

#include "SystemKMCActiveFilteredBase.h"
#include "SiteEnergyField.h"
#include "EnergyConditioning.h"

#include <unordered_map>

// The exchanges and filtered-trial clock use the same regular graph.
// Native FCC inherits the fixed six-bonds-per-site clock. This branch is
// selected once at construction for kernels that also support other degrees.
class SystemKMCConfiguredGeometry : public SystemKMCActiveFilteredBase {
protected:
    void JumpAttempt() override { JumpAttemptConfigured(); }
#ifdef NANOKMC_COMPONENT_PROFILE
    bool UsesConfiguredExchange() const noexcept override { return true; }
#endif
    double MCSIncrementPerAttempt() const override {
        if (BondNumber == 0) return 0.0;
        return static_cast<double>(canonicalCount) / static_cast<double>(BondNumber);
    }
};

// Custom Hamiltonian extension for an exchange between two fixed sites. The
// implementation owns the affected interaction footprint: inspect every term
// that changes, including terms centred on a third site. A read-only evaluator
// can select WithoutOccupationCache. A cached evaluator supplies its own
// initialization, accepted-swap and external-relabel hooks.
class SystemKMCLocalHamiltonian : public SystemKMCConfiguredGeometry {
protected:
    double PairAcceptanceProbability(std::uint32_t first, std::uint32_t second, int direction) override;
    virtual long double ExchangeEnergyChange(std::uint32_t first, std::uint32_t second, int direction) const = 0;
};

// Reference incident-bond evaluator for any of the configured regular grids.
// Shared spectators may have distinct incident edge energies and must appear
// in both endpoint sums. Individual overrides use canonical physical bond keys.
class SystemKMCRegularPairModel : public WithoutOccupationCache<SystemKMCLocalHamiltonian> {
public:
    explicit SystemKMCRegularPairModel(bool requireBinary = false) : binaryOnly(requireBinary) {}
protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<SystemKMCRegularPairModel>(mode);
    }
#endif
    const char* AcceptanceBackendName() const override;
    void InitializeAcceptanceState() override;
    void LoadIncidentEnergies();
    energy_conditioning::IncidentBudget IncidentEnergyBudget() const;
    long double ExchangeEnergyChange(std::uint32_t first, std::uint32_t second, int direction) const override;
private:
    using PairOverrides = std::unordered_map<std::size_t, double>;
    std::unordered_map<std::uint32_t, PairOverrides> edgeOverrides;
    SiteEnergyField siteField;
    bool binaryOnly;

    long double IncidentEnergyChange(std::uint32_t site, int direction, int from, int to) const;
    double BondEnergy(int first, int second, const PairOverrides* overrides) const;
};

// Explicit regular-lattice interactions and ordered local environments. The
// shared active list depends exclusively on exchange edges and permissions.
struct RegularLocalInputs {
    std::string shells = "-1";
    std::string stencil = "-1";
    std::string probabilities = "-1";
    std::string energyChanges = "-1";
    std::string mobility = "-1";
    bool requested() const { return shells != "-1" || stencil != "-1" ||
        probabilities != "-1" || energyChanges != "-1" || mobility != "-1"; }
};

class SystemKMCRegularLocalLaw : public SystemKMCRegularPairModel {
public:
    SystemKMCRegularLocalLaw(bool binary, const RegularLocalInputs& supplied)
        : SystemKMCRegularPairModel(binary), input(supplied) {}
protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<SystemKMCRegularLocalLaw>(mode);
    }
#endif
    void InitializeAcceptanceState() override;
    double PairAcceptanceProbability(std::uint32_t first, std::uint32_t second, int direction) override;
private:
    using Offset = std::array<int, 3>;
    struct PairTerm {
        std::array<std::size_t, 2> translations;
        std::vector<double> matrix;
    };
    RegularLocalInputs input;
    // A translation is shared by all energy and kinetic terms that read it.
    std::vector<std::vector<std::uint32_t>> translatedSites;
    std::vector<PairTerm> terms;
    std::vector<std::vector<std::size_t>> spectators;
    std::vector<double> conditional, mobility;
    void ReadEnergyShells();
    void ReadLocalEnvironment();
    std::size_t RegisterTranslation(const Offset& offset, int sign, const std::string& source);
    long double ShellEnergyChange(std::uint32_t first, std::uint32_t second) const;
};

// Short-range homogeneous binary model on a regular simple graph. Its signed
// count bound is z-1 on any such graph, even without an FCC seven-site stencil.
class SystemKMCRegularBinaryNN : public SystemKMCConfiguredGeometry {
protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<SystemKMCRegularBinaryNN>(mode);
    }
#endif
    const char* AcceptanceBackendName() const override { return "KMCActiveFilteredBinaryNN (regular lattice)"; }
    void InitializeAcceptanceState() override;
    double PairAcceptanceProbability(std::uint32_t first, std::uint32_t second, int direction) override;
    void BeforeAcceptedLabelSwap(std::uint32_t first, std::uint32_t second,
                                 int oldFirst, int oldSecond, int direction) noexcept override;
#ifdef NANOKMC_COMPONENT_PROFILE
    unsigned AcceptedCacheUpdatesPerSwap() const noexcept override {
        return 2 * static_cast<unsigned>(directionCount);
    }
#endif
    void ValidateAcceptanceStateOrAbort(const char* context) override;
    void BeforeExternalRelabel(std::uint32_t site, int oldLabel, int newLabel) noexcept override;
private:
    std::vector<int> speciesOneCount;
    std::vector<double> probability;
    int CountSpeciesOne(std::uint32_t site) const;
};
