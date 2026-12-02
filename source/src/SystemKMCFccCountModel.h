#pragma once

#include "FccCountExchangeTable.h"
#include "EnergyConditioning.h"
#include "SystemKMCActiveFilteredGeneric.h"

// Supplied probabilities and physical pair energies populate the same table
// at setup. Both use the same proposal evaluator and the inherited exchange loop.
class SystemKMCFccCountModel final : public SystemKMCActiveFilteredPairModel {
public:
    explicit SystemKMCFccCountModel(std::string path, ExchangeTableValues supplied = {})
        : probabilityFile(std::move(path)), values(supplied) {}
protected:
#ifdef NANOKMC_COMPONENT_PROFILE
    ProfileTrial BindProfileTrial(nkprofile::Mode mode) const override {
        return BindFilteredTrial<SystemKMCFccCountModel>(mode);
    }
#endif
    void InitializeAcceptanceState() override {
        if (probabilityFile == "-1") energy_conditioning::checkFccCounts(pairEnergies, NSpecies, kT);
        try {
            if (probabilityFile == "-1") table.initialize(NSpecies, pairEnergies, kT);
            else table.load(NSpecies, RunPath(probabilityFile).string(), values);
        } catch (const std::exception& error) {
            CoreModelInputError("FCC exchange-count table", error.what());
        }
        logging("FCC full exchange-count table: " + std::to_string(table.entryCount()) +
                " thresholds from " + (probabilityFile == "-1" ? "pair energies" : probabilityFile));
    }

    metropolis::Threshold PairAcceptanceThreshold(std::uint32_t first, std::uint32_t second,
                                                   int direction) override {
        const auto* left = &neighborSite[static_cast<std::size_t>(first) * CoordinationNumber];
        const auto* right = &neighborSite[static_cast<std::size_t>(second) * CoordinationNumber];
        const auto& stencil = stencils[direction];
        int key = 0;
        for (int i = 0; i < SpectatorsPerEnd; ++i) {
            key += table.weight(siteSpecies[left[stencil.firstDirections[i]]]);
            key -= table.weight(siteSpecies[right[stencil.secondDirections[i]]]);
        }
        return table.lookup(siteSpecies[first], siteSpecies[second], key);
    }

    double PairAcceptanceProbability(std::uint32_t first, std::uint32_t second, int) override {
        // Independent diagnostic: gather all physical neighbours and let the
        // shared sites cancel in the separate count differences.
        std::array<int, FccCountExchangeTable::MaxSpecies> difference{};
        for (int i = 0; i < CoordinationNumber; ++i) {
            const auto left = neighborSite[static_cast<std::size_t>(first) * CoordinationNumber + i];
            const auto right = neighborSite[static_cast<std::size_t>(second) * CoordinationNumber + i];
            if (left != second) ++difference[siteSpecies[left]];
            if (right != first) --difference[siteSpecies[right]];
        }
        if (probabilityFile == "-1") {
            // Add the old and new bond terms individually. Compensation
            // retains the small residual when large interactions cancel.
            long double sum = 0.0L, correction = 0.0L;
            const auto add = [&](long double term) {
                const auto next = sum + term;
                correction += std::abs(sum) >= std::abs(term)
                    ? (sum - next) + term : (term - next) + sum;
                sum = next;
            };
            for (int s = 0; s < NSpecies; ++s) {
                const long double count = difference[s];
                add(-count * pairEnergies[siteSpecies[first] * NSpecies + s]);
                add(count * pairEnergies[siteSpecies[second] * NSpecies + s]);
            }
            const long double delta = sum + correction;
            return delta <= 0 ? 1.0 : std::exp(static_cast<double>(-delta / kT));
        }
        int key = 0;
        for (int s = 0; s < NSpecies - 1; ++s) key += difference[s] * table.weight(s);
        return metropolis::probability(table.lookup(siteSpecies[first], siteSpecies[second], key));
    }
private:
    std::string probabilityFile;
    FccCountExchangeTable table;
    ExchangeTableValues values;
};
