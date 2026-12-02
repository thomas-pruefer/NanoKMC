#include "SystemKMCCoreModels.h"

#include "BinaryPairEnergies.h"
#include "BinaryCoordination.h"
#include "CoreModelPolicies.h"
#include "ExchangeTableValues.h"

#include <cassert>
#include <set>

namespace {

double Metropolis(long double delta, double kT) {
    if (delta <= 0) return 1.0;
    return kT == 0.0 ? 0.0 : static_cast<double>(std::exp(-delta / kT));
}

std::size_t UnorderedSpeciesPair(int a, int b, int count) {
    return static_cast<std::size_t>(std::min(a, b)) * count + std::max(a, b);
}

template<class Number>
bool ReadExactNumber(std::istream& fields, Number& result) {
    std::string token;
    if (!(fields >> token)) return false;
    std::istringstream number(token);
    return (number >> result) && number.peek() == std::char_traits<char>::eof();
}

// Leave room for both shells of before/after energies and an optional on-site
// term, including implementations where long double has no wider exponent.
void CheckEnergyRange(double energy, int degree, const std::string& source) {
    if (!std::isfinite(energy) || std::abs(energy) > std::numeric_limits<double>::max() / (8.0 * degree))
        CoreModelInputError(source, "energy exceeds the supported range for this lattice degree");
}

void CheckPairEnergyRange(const std::vector<double>& energies, double ea, int degree) {
    if (energies.empty()) CheckEnergyRange(-0.5 * ea, degree, "Ea");
    for (double value : energies) CheckEnergyRange(value, degree, "PairEnergiesFile");
}

} // namespace

double SystemKMCLocalHamiltonian::PairAcceptanceProbability(
    std::uint32_t first, std::uint32_t second, int direction) {
    return Metropolis(ExchangeEnergyChange(first, second, direction), kT);
}

const char* SystemKMCRegularPairModel::AcceptanceBackendName() const {
    return binaryOnly ? "KMCActiveFilteredBinaryNN (incident pair energies)"
                      : "KMCActiveFilteredGeneric (incident pair energies)";
}

void SystemKMCRegularPairModel::InitializeAcceptanceState() {
    LoadIncidentEnergies();
    IncidentEnergyBudget().validate(kT, AcceptanceBackendName());
}

energy_conditioning::IncidentBudget SystemKMCRegularPairModel::IncidentEnergyBudget() const {
    energy_conditioning::CoefficientRange pairRange;
    if (hasPairEnergies) {
        for (double energy : pairEnergies) pairRange.include(energy);
    } else {
        pairRange.include(0);
        pairRange.include(-0.5 * Ea);
    }
    for (const auto& edge : edgeOverrides)
        for (const auto& entry : edge.second) pairRange.include(entry.second);
    energy_conditioning::IncidentBudget budget;
    budget.add(2.L * (directionCount - 1), pairRange.span());
    const auto siteSpan = siteField.maximumDifference();
    if (siteSpan != 0) budget.add(2, siteSpan);
    return budget;
}

void SystemKMCRegularPairModel::LoadIncidentEnergies() {
    if (binaryOnly && NSpecies != 2) CoreModelInputError(AcceptanceBackendName(), "requires NSpecies=2");
    CheckPairEnergyRange(pairEnergies, Ea, directionCount);
    edgeOverrides.clear();
    const std::string fieldName = InputParam("SiteEnergiesFile", "nanokmc.in");
    if (fieldName != "-1") {
        siteField.load(RunPath(fieldName).string(), NSpecies, siteSpecies.size(), [this](int x, int y, int z) {
            if (x < 0 || x >= lx1 || y < 0 || y >= ly1 || z < 0 || z >= lz1) return InvalidSite32;
            return coordToSite[CoordLinearIndex(x, y, z)];
        });
    }
    const std::string filename = InputParam("EdgePairEnergyFile", "nanokmc.in");
    if (filename == "-1") return;
    std::ifstream file(RunPath(filename));
    if (!file) CoreModelInputError(filename, "cannot open edge-energy overrides");
    std::istringstream fields;
    while (NextModelRow(file, fields)) {
        int x, y, z, direction, a, b;
        double energy;
        if (!ReadExactNumber(fields, x) || !ReadExactNumber(fields, y) || !ReadExactNumber(fields, z) ||
            !ReadExactNumber(fields, direction) || !ReadExactNumber(fields, a) || !ReadExactNumber(fields, b) ||
            !ReadExactNumber(fields, energy))
            CoreModelInputError(filename, "expected x y z forwardDirection speciesA speciesB energy");
        fields >> std::ws;
        if (!fields.eof()) CoreModelInputError(filename, "unexpected trailing fields");
        if (x < 0 || x >= lx1 || y < 0 || y >= ly1 || z < 0 || z >= lz1)
            CoreModelInputError(filename, "coordinate outside periodic cell");
        if (direction < 0 || direction >= canonicalCount || a < 0 || a >= NSpecies || b < 0 || b >= NSpecies)
            CoreModelInputError(filename, "direction or species outside range");
        CheckEnergyRange(energy, directionCount, filename);
        const auto site = coordToSite[CoordLinearIndex(x, y, z)];
        if (site == InvalidSite32) CoreModelInputError(filename, "coordinate does not contain a lattice site");
        auto& overrides = edgeOverrides[CanonicalBondKey(site, direction)];
        if (!overrides.emplace(UnorderedSpeciesPair(a, b, NSpecies), energy).second)
            CoreModelInputError(filename, "repeated physical bond/species pair");
    }
    if (file.bad()) CoreModelInputError(filename, "error while reading edge energies");
}

double SystemKMCRegularPairModel::BondEnergy(int first, int second, const PairOverrides* overrides) const {
    if (overrides) {
        const auto entry = overrides->find(UnorderedSpeciesPair(first, second, NSpecies));
        if (entry != overrides->end()) return entry->second;
    }
    if (hasPairEnergies) return pairEnergies[static_cast<std::size_t>(first) * NSpecies + second];
    return first == second ? -0.5 * Ea : 0.0;
}

long double SystemKMCRegularPairModel::IncidentEnergyChange(
    std::uint32_t site, int direction, int from, int to) const {
    const auto neighbor = neighborSite[static_cast<std::size_t>(site) * directionCount + direction];
    const int spectator = siteSpecies[neighbor];
    const PairOverrides* overrides = nullptr;
    if (!edgeOverrides.empty()) {
        const auto it = edgeOverrides.find(CanonicalBondKey(site, direction));
        if (it != edgeOverrides.end()) overrides = &it->second;
    }
    return static_cast<long double>(BondEnergy(to, spectator, overrides)) - BondEnergy(from, spectator, overrides);
}

long double SystemKMCRegularPairModel::ExchangeEnergyChange(
    std::uint32_t first, std::uint32_t second, int direction) const {
    const int a = siteSpecies[first];
    const int b = siteSpecies[second];
    const int opposite = OppositeDirection(direction);
    long double delta = siteField.exchangeDelta(first, second, a, b);
    // Only the mutual edge is unchanged for every symmetric edge matrix.
    for (int d = 0; d < directionCount; ++d) {
        if (d != direction) delta += IncidentEnergyChange(first, d, a, b);
        if (d != opposite) delta += IncidentEnergyChange(second, d, b, a);
    }
    return delta;
}

int SystemKMCRegularBinaryNN::CountSpeciesOne(std::uint32_t site) const {
    const auto* neighbors = &neighborSite[static_cast<std::size_t>(site) * directionCount];
    int count = 0;
    for (int d = 0; d < directionCount; ++d) count += siteSpecies[neighbors[d]];
    return count;
}

void SystemKMCRegularBinaryNN::InitializeAcceptanceState() {
    if (NSpecies != 2) CoreModelInputError(AcceptanceBackendName(), "requires NSpecies=2");
    CheckPairEnergyRange(pairEnergies, Ea, directionCount);
    const long double stepEnergy = BinaryPairStepEnergy(pairEnergies, Ea);
    const int limit = directionCount - 1;
    probability.resize(2 * static_cast<std::size_t>(limit) + 1);
    for (int change = -limit; change <= limit; ++change)
        probability[limit + change] = Metropolis(change * stepEnergy, kT);
    InitializeBinaryCoordination(speciesOneCount, siteSpecies, neighborSite, directionCount);
}

double SystemKMCRegularBinaryNN::PairAcceptanceProbability(std::uint32_t first, std::uint32_t second, int) {
    return probability[BinaryCountClass(siteSpecies[first], speciesOneCount[first],
                                       speciesOneCount[second], directionCount - 1)];
}

void SystemKMCRegularBinaryNN::BeforeExternalRelabel(
    std::uint32_t site, int oldLabel, int newLabel) noexcept {
    ApplyBinaryRelabel(speciesOneCount, neighborSite, site, directionCount, newLabel - oldLabel);
}

void SystemKMCRegularBinaryNN::BeforeAcceptedLabelSwap(
    std::uint32_t first, std::uint32_t second, int oldFirst, int oldSecond, int) noexcept {
    const int increment = oldSecond - oldFirst;
    const auto* firstNeighbors = &neighborSite[static_cast<std::size_t>(first) * directionCount];
    const auto* secondNeighbors = &neighborSite[static_cast<std::size_t>(second) * directionCount];
    for (int d = 0; d < directionCount; ++d) {
        speciesOneCount[firstNeighbors[d]] += increment;
        speciesOneCount[secondNeighbors[d]] -= increment;
    }
}

void SystemKMCRegularBinaryNN::ValidateAcceptanceStateOrAbort(const char* context) {
    for (std::uint32_t site = 0; site < siteSpecies.size(); ++site)
        if (speciesOneCount[site] != CountSpeciesOne(site)) CoreModelInputError(context, "binary count mismatch");
}

std::size_t SystemKMCRegularLocalLaw::RegisterTranslation(
    const Offset& offset, int sign, const std::string& source) {
    // All supported geometries are periodic Bravais lattices: the image of
    // one origin identifies the entire translation, including wrapped aliases.
    const auto image = OffsetSite(0, offset, sign);
    if (image == InvalidSite32 || image == 0)
        CoreModelInputError(source, "translation misses the lattice or wraps onto its origin");
    for (std::size_t i = 0; i < translatedSites.size(); ++i)
        if (translatedSites[i][0] == image) return i;
    std::vector<std::uint32_t> sites(siteSpecies.size());
    for (std::uint32_t s = 0; s < sites.size(); ++s) {
        sites[s] = OffsetSite(s, offset, sign);
        if (sites[s] == InvalidSite32) CoreModelInputError(source, "translation misses a lattice site");
    }
    translatedSites.push_back(std::move(sites));
    return translatedSites.size() - 1;
}

void SystemKMCRegularLocalLaw::ReadEnergyShells() {
    std::ifstream file(RunPath(input.shells));
    if (!file) CoreModelInputError(input.shells, "cannot open additional energy shells");
    std::istringstream row;
    std::set<std::size_t> used;
    while (NextModelRow(file, row)) {
        Offset offset{};
        for (int& n : offset)
            if (!ReadExactNumber(row, n)) CoreModelInputError(input.shells, "expected integer dx dy dz");
        PairTerm term;
        term.translations = {RegisterTranslation(offset, +1, input.shells),
                             RegisterTranslation(offset, -1, input.shells)};
        for (auto tr : term.translations)
            if (!used.insert(tr).second) CoreModelInputError(input.shells, "duplicate periodic energy neighbour");
        term.matrix.resize(static_cast<std::size_t>(NSpecies) * NSpecies);
        for (int a = 0; a < NSpecies; ++a) {
            for (int b = a; b < NSpecies; ++b) {
                std::string token;
                if (!(row >> token)) CoreModelInputError(input.shells, "missing upper-triangular pair energy");
                try {
                    const double value = ExchangeTableValues::finiteNumber(token);
                    term.matrix[static_cast<std::size_t>(a) * NSpecies + b] =
                        term.matrix[static_cast<std::size_t>(b) * NSpecies + a] = value;
                } catch (const std::invalid_argument& err) { CoreModelInputError(input.shells, err.what()); }
            }
        }
        std::string extra;
        if (row >> extra) CoreModelInputError(input.shells, "unexpected field after pair energies");
        terms.push_back(std::move(term));
    }
    if (file.bad() || terms.empty()) CoreModelInputError(input.shells, "expected at least one energy displacement");
    if (used.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() - directionCount))
        CoreModelInputError(input.shells, "energy neighbour count exceeds supported range");
    const int degree = static_cast<int>(used.size()) + directionCount;
    CheckPairEnergyRange(pairEnergies, Ea, degree);
    for (const auto& term : terms)
        for (double energy : term.matrix) CheckEnergyRange(energy, degree, input.shells);
    txtstream << "Additional physical energy neighbours per site: " << used.size()
              << "; additional unordered bonds: " << siteSpecies.size() * terms.size();
    logging(txtstream.str());
}

void SystemKMCRegularLocalLaw::ReadLocalEnvironment() {
    std::ifstream file(RunPath(input.stencil));
    if (!file) CoreModelInputError(input.stencil, "cannot open local position stencil");
    std::istringstream row;
    spectators.assign(canonicalCount, {});
    while (NextModelRow(file, row)) {
        int direction;
        Offset offset{};
        if (!ReadExactNumber(row, direction) || direction < 0 || direction >= canonicalCount)
            CoreModelInputError(input.stencil, "expected a valid canonical exchange direction");
        for (auto& n : offset)
            if (!ReadExactNumber(row, n)) CoreModelInputError(input.stencil, "expected integer dx dy dz");
        std::string extra;
        if (row >> extra) CoreModelInputError(input.stencil, "unexpected stencil field");
        const auto t = RegisterTranslation(offset, +1, input.stencil);
        auto& slots = spectators[direction];
        if (translatedSites[t][0] == neighborSite[direction] || std::find(slots.begin(), slots.end(), t) != slots.end())
            CoreModelInputError(input.stencil, "a spectator duplicates an endpoint or another spectator");
        slots.push_back(t);
    }
    if (file.bad()) CoreModelInputError(input.stencil, "failed reading local stencil");
    std::size_t count = 1;
    const std::size_t width = 2 + spectators.front().size();
    for (const auto& slots : spectators)
        if (slots.size() + 2 != width) CoreModelInputError(input.stencil, "all exchange directions need equal stencil width");
    for (std::size_t i = 0; i < width; ++i) {
        if (count > std::vector<double>().max_size() / NSpecies)
            CoreModelInputError(input.stencil, "table exceeds addressable array size");
        count *= NSpecies;
    }
    const auto read = [&](const std::string& path, bool signedEnergy) {
        std::ifstream data(RunPath(path));
        if (!data) CoreModelInputError(path, "cannot open environment table");
        std::vector<double> result;
        std::istringstream fields;
        while (NextModelRow(data, fields)) {
            for (std::string token; fields >> token;) {
                if (result.size() == count) CoreModelInputError(path, "too many environment values");
                try {
                    double value = ExchangeTableValues::finiteNumber(token);
                    if (signedEnergy) value = Metropolis(value, kT);
                    else if (value < 0 || value > 1) CoreModelInputError(path, "probability must be in [0,1]");
                    result.push_back(value);
                } catch (const std::invalid_argument& err) { CoreModelInputError(path, err.what()); }
            }
        }
        if (data.bad() || result.size() != count)
            CoreModelInputError(path, "expected exactly " + std::to_string(count) + " environment values");
        return result;
    };
    if (input.mobility != "-1") mobility = read(input.mobility, false);
    if (input.energyChanges != "-1") conditional = read(input.energyChanges, true);
    if (input.probabilities != "-1") conditional = read(input.probabilities, false);
    if (!mobility.empty() && !conditional.empty()) {
        for (std::size_t key = 0; key < count; ++key) conditional[key] *= mobility[key];
        std::vector<double>().swap(mobility);
    }
    txtstream << "Regular ordered local environment: " << width - 2 << " spectators plus 2 ordered endpoint labels, "
              << count << " values; full positional indexing";
    logging(txtstream.str());
}

void SystemKMCRegularLocalLaw::InitializeAcceptanceState() {
    LoadIncidentEnergies();
    if (input.shells != "-1") ReadEnergyShells();
    if (input.stencil != "-1") ReadLocalEnvironment();
    if (conditional.empty()) {
        auto budget = IncidentEnergyBudget();
        for (const auto& term : terms) {
            energy_conditioning::CoefficientRange range;
            for (double energy : term.matrix) range.include(energy);
            budget.add(4, range.span()); // two translations at each endpoint
        }
        budget.validate(kT, "regular local physical energies");
    }
}

long double SystemKMCRegularLocalLaw::ShellEnergyChange(std::uint32_t first, std::uint32_t second) const {
    const std::size_t a = static_cast<std::size_t>(siteSpecies[first]) * NSpecies;
    const std::size_t b = static_cast<std::size_t>(siteSpecies[second]) * NSpecies;
    long double delta = 0;
    for (const auto& term : terms) {
        for (auto t : term.translations) {
            const auto n = translatedSites[t][first], m = translatedSites[t][second];
            // The mutual bond is unchanged for a symmetric species matrix.
            if (n != second) {
                const int s = siteSpecies[n];
                delta += static_cast<long double>(term.matrix[b+s]) - term.matrix[a+s];
            }
            if (m != first) {
                const int s = siteSpecies[m];
                delta += static_cast<long double>(term.matrix[a+s]) - term.matrix[b+s];
            }
        }
    }
    return delta;
}

double SystemKMCRegularLocalLaw::PairAcceptanceProbability(
    std::uint32_t first, std::uint32_t second, int direction) {
    std::size_t key = 0;
    if (!spectators.empty()) {
        key = static_cast<std::size_t>(siteSpecies[first]) * NSpecies + siteSpecies[second];
        for (auto t : spectators[direction]) key = key * NSpecies + siteSpecies[translatedSites[t][first]];
        if (!conditional.empty()) return conditional[key];
    }
    const long double delta = ExchangeEnergyChange(first, second, direction) + ShellEnergyChange(first, second);
    const double p = Metropolis(delta, kT);
    return mobility.empty() ? p : mobility[key] * p;
}
