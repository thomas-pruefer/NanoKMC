#include "SystemKMCHomogenous.h"
#include "NanoKMCError.h"
#include <cmath>
SystemKMCHomogenous::SystemKMCHomogenous() {

}

SystemKMCHomogenous::~SystemKMCHomogenous() {

}

void SystemKMCHomogenous::InitSubSys() {
    try {
        Ea=Str2Double(InputParam("Ea", "nanokmc.in"));
    } catch (const NanoKMCError& error) {
        throw NanoKMCError(std::string("Ea must be finite. ") + error.what());
    }
    dev=Str2Double(InputParam("dev", "nanokmc.in"));

    if (kT <= 0.0) {
        throw NanoKMCError("kT must be > 0.");
    }
    bool hasFractions = false;
    const std::string fractions = InputParam("SpeciesFractions", "nanokmc.in", &hasFractions);
    cumulativeSpeciesFractions.clear();
    if (hasFractions) {
        std::istringstream input(fractions);
        double sum = 0.0;
        for (int species = 0; species < NSpecies; ++species) {
            double fraction;
            if (!(input >> fraction) || !std::isfinite(fraction) || fraction < 0.0 || fraction > 1.0) {
                throw NanoKMCError("SpeciesFractions requires one number in [0,1] for each species.");
            }
            sum += fraction;
            cumulativeSpeciesFractions.push_back(sum);
        }
        std::string extra;
        if (input >> extra || std::abs(sum - 1.0) > 1e-12) {
            throw NanoKMCError("SpeciesFractions requires exactly NSpecies values summing to one.");
        }
        // Normalize rounding error before sampling, including trailing zero-fraction species.
        for (double& threshold : cumulativeSpeciesFractions) threshold /= sum;
        clvl = cumulativeSpeciesFractions.front();
        logging("SpeciesFractions: " + fractions);
    } else {
        clvl = Str2Double(InputParam("clvl", "nanokmc.in"));
        if (clvl < 0.0 || clvl > 1.0) {
            throw NanoKMCError("clvl must satisfy 0 <= clvl <= 1.");
        }
        txtstream << "clvl: " << clvl; logging(txtstream.str());
    }

    txtstream << "Ea: " << Ea; logging(txtstream.str());
    txtstream << "kT: " << kT; logging(txtstream.str());
    txtstream << "dev: " << dev; logging(txtstream.str());
    logging("Base model: homogeneous initial species distribution.");
}

double SystemKMCHomogenous::DistributionFunction(double, double, double, int l) {
    if (!cumulativeSpeciesFractions.empty()) return cumulativeSpeciesFractions[l];
    return l == 0 ? clvl : 1.0;
}


// Homogeneous FCC Active-Filtered clock:
// one selected undirected active A-B pair represents z/(2B)=6/B
// classical MCS for an FCC lattice with coordination z=12.

double SystemKMCHomogenous::MCSIncrementPerAttempt() const {
    if (BondNumber == 0) return 0.0;
    return 6.0 / static_cast<double>(BondNumber);
}

void SystemKMCHomogenous::EvalSysStep(unsigned long long) {

}
