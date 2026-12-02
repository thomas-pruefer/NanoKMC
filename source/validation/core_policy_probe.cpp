#include "CalcClass.h"
#include "SystemKMCCoreModels.h"

#include <fstream>
#include <iomanip>
#include <limits>

// Validation-only adapter. The Python oracle supplies the reference geometry
// and Hamiltonian. This binary exposes the production incident-energy result
// for every canonical edge, including kinetically forbidden exchanges.
class IncidentEnergyProbe : public SystemKMCRegularPairModel {
public:
    bool writeEdges() const {
        std::ofstream out("probe.tsv");
        out << std::setprecision(std::numeric_limits<long double>::max_digits10);
        for (std::uint32_t i = 0; i < siteSpecies.size(); ++i) {
            for (int d = 0; d < canonicalCount; ++d) {
                const auto j = neighborSite[static_cast<std::size_t>(i) * directionCount + d];
                out << i << ' ' << d << ' ' << j << ' '
                    << static_cast<int>(siteSpecies[i]) << ' ' << static_cast<int>(siteSpecies[j])
                    << ' ' << Eligible(siteSpecies[i], siteSpecies[j]) << ' '
                    << ExchangeEnergyChange(i, j, d) << '\n';
            }
        }
        out.close();
        return static_cast<bool>(out);
    }
};

int main() {
    CalcClass inputs;
    inputs.Init();
    IncidentEnergyProbe system;
    system.Init(inputs.GetStepData(0), inputs.ColumnParam);
    return system.writeEdges() ? 0 : 1;
}
