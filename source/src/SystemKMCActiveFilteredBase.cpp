#include "SystemKMCActiveFilteredBase.h"
#include "NanoKMCError.h"
#include "AcceptedExchangeLog.h"
#include "CoreModelPolicies.h"
#include <set>

namespace {
[[noreturn]] void TopologyError(const std::string& message) {
    throw NanoKMCError("Active-Filtered topology: " + message);
}

int FccReverse(int d) {
    static constexpr int reverse[]{8,6,7,9,11,10,1,2,0,3,5,4};
    return reverse[d];
}

int PeriodicOffset(int coordinate, int offset, int sign, int period) {
    const auto shifted = coordinate + static_cast<long long>(sign) * offset;
    return static_cast<int>((shifted % period + period) % period);
}

[[noreturn]] void MatrixInputError(const std::string& filename, const std::string& message) {
    throw NanoKMCError("PairEnergiesFile '" + filename + "': " + message);
}
}

void SystemKMCActiveFilteredBase::ReadPairEnergies() {
    const std::string filename = InputParam("PairEnergiesFile", "nanokmc.in");
    hasPairEnergies = filename != "-1";
    pairEnergies.clear();
    if (!hasPairEnergies) return;

    std::ifstream file(RunPath(filename));
    if (!file) MatrixInputError(filename, "cannot open the pair-energy matrix.");
    pairEnergies.reserve(static_cast<std::size_t>(NSpecies) * NSpecies);
    std::string line;
    int row = 0;
    while (std::getline(file, line)) {
        const auto comment = line.find('#');
        if (comment != std::string::npos) line.erase(comment);
        std::istringstream fields(line);
        fields >> std::ws;
        if (fields.eof()) continue;
        if (row == NSpecies) MatrixInputError(filename, "too many matrix rows.");
        for (int col = 0; col < NSpecies; ++col) {
            std::string token;
            if (!(fields >> token)) MatrixInputError(filename, "too few entries in row " + std::to_string(row) + ".");
            double value;
            std::istringstream number(token);
            if (!(number >> value) || !number.eof() || !std::isfinite(value)) {
                MatrixInputError(filename, "invalid energy at (" + std::to_string(row)
                                           + "," + std::to_string(col) + ").");
            }
            // A before/after difference can accumulate two bond energies for
            // each neighbour around either endpoint.
            if (std::abs(value) > std::numeric_limits<double>::max() / (4.0 * directionCount)) {
                MatrixInputError(filename, "energy magnitude exceeds the supported exchange-energy range.");
            }
            if (col < row && value != pairEnergies[static_cast<std::size_t>(col) * NSpecies + row]) {
                MatrixInputError(filename, "matrix must be symmetric at (" + std::to_string(row)
                                           + "," + std::to_string(col) + ").");
            }
            pairEnergies.push_back(value);
        }
        fields >> std::ws;
        if (!fields.eof()) MatrixInputError(filename, "too many entries in row " + std::to_string(row) + ".");
        ++row;
    }
    if (file.bad() || row != NSpecies) MatrixInputError(filename, "expected one complete row per species.");
    txtstream << "Loaded symmetric nearest-neighbour pair energies from " << filename
              << " (" << NSpecies << " species)";
    logging(txtstream.str());
}
SystemKMCActiveFilteredBase::SystemKMCActiveFilteredBase() {
}

SystemKMCActiveFilteredBase::~SystemKMCActiveFilteredBase() {
}

void SystemKMCActiveFilteredBase::EnableAcceptedEvents() {
    if (acceptedEvents) throw std::logic_error("Accepted-event log already enabled.");
    const auto log = RunPath("evaluation/accepted_events.csv");
    std::filesystem::create_directories(log.parent_path());
    acceptedEvents = std::make_unique<AcceptedExchangeLog>(log);
}

void SystemKMCActiveFilteredBase::FlushAcceptedEvents() {
    if (acceptedEvents) acceptedEvents->flush();
}

void SystemKMCActiveFilteredBase::CloseAcceptedEvents() {
    if (acceptedEvents) {
        acceptedEvents->close();
        acceptedEvents.reset();
    }
}

void SystemKMCActiveFilteredBase::ConfigureTracking(const std::string& mode) {
    if (mode == "off") {
        trackParticleIdentity = false;
    } else if (mode == "on") {
        trackParticleIdentity = true;
    } else if (mode == "auto" || mode == "-1") {
        // Existing coordinate exports have an observable particle-based row order.
        trackParticleIdentity = EvalParam.find(" WriteCSV ") != pos ||
            EvalParam.find(" Rasmol ") != pos || EvalParam.find(" OnefileRasmol ") != pos ||
            EvalParam.find(" BlenderSimple ") != pos;
    } else {
        throw NanoKMCError("ParticleTracking must be auto, off, or on.");
    }
    logging(trackParticleIdentity ? "Particle tracking on; particle-ordered exports."
                                  : "Particle tracking off; fixed-site-ordered exports.");
}

void SystemKMCActiveFilteredBase::InitSubSys() {
    SystemKMCHomogenous::InitSubSys();
    if (NSpecies < 2) {
        throw NanoKMCError("Active-Filtered KMC requires at least two species.");
    }
    ConfigureTopology();
    if (static_cast<std::uint64_t>(TotalAtoms) * canonicalCount >= InvalidRow32)
        TopologyError("too many exchange edges for 32-bit canonical keys");
    const auto maskFile = InputParam("ExchangeMaskFile", "nanokmc.in");
    exchangeMask = ReadExchangeMask(maskFile == "-1" ? maskFile : RunPath(maskFile).string(), NSpecies);
    configuredTrial = ConfiguredTrial<nkprofile::Mode::Off>();
    ReadPairEnergies();
    txtstream << "System: " << AcceptanceBackendName();
    logging(txtstream.str());
}

void SystemKMCActiveFilteredBase::ConfigureTopology() {
    auto name = InputParam("CoreTopology", "nanokmc.in");
    if (name == "-1") name = "FCC";
    isFcc = name == "FCC" || name == "Packed";
    const auto filename = InputParam("CoreVectorsFile", "nanokmc.in");
    if (filename != "-1" && name != "Custom" && name != "Packed")
        TopologyError("CoreVectorsFile requires CoreTopology=Custom or Packed.");
    if (name == "FCC") return;
    if (name == "SC" || name == "BCC") {
        forwardOffsets = {{{1,0,0}}, {{0,1,0}}, {{0,0,1}}};
        // Primitive BCC vectors may be chosen as (-1,1,1), (1,-1,1),
        // (1,1,-1) in half-cell units. Their sum is the fourth body diagonal.
        if (name == "BCC") forwardOffsets.push_back({1,1,1});
    } else if (name == "Custom" || name == "Packed") {
        std::ifstream input(RunPath(filename));
        if (!input) TopologyError("cannot open CoreVectorsFile: " + filename);
        for (std::string line; std::getline(input, line);) {
            line = line.substr(0, line.find('#'));
            std::istringstream fields(line);
            fields >> std::ws;
            if (fields.eof()) continue;
            std::array<int, 3> offset{};
            std::string extra;
            if (!(fields >> offset[0] >> offset[1] >> offset[2]) || fields >> extra)
                TopologyError("each vector must contain exactly three integers.");
            forwardOffsets.push_back(offset);
        }
        if (input.bad() || forwardOffsets.empty()) TopologyError("expected at least one translation.");
        if (name == "Packed") {
            // Packed input uses the fixed FCC kernel. This order binds the
            // external vectors to its physical edge IDs and stencil slots.
            const std::vector<std::array<int,3>> native{
                {1,0,1}, {0,-1,1}, {-1,0,1}, {0,1,1}, {1,1,0}, {-1,1,0}};
            if (forwardOffsets != native)
                TopologyError("Packed requires the six native FCC vectors in canonical order.");
            txtstream << "External packed FCC vectors from " << filename << ", fixed FCC kernel.";
            logging(txtstream.str());
            return;
        }
    } else {
        TopologyError("CoreTopology must be FCC, Packed, SC, BCC, or Custom.");
    }
    if (forwardOffsets.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / 2))
        TopologyError("coordination exceeds the supported index range.");
    canonicalCount = static_cast<int>(forwardOffsets.size());
    directionCount = 2 * canonicalCount;
    if (name == "Custom" && !boxCheckpointSignature.empty()) {
        std::ostringstream signature;
        for (const auto& v : forwardOffsets) signature << " (" << v[0] << ',' << v[1] << ',' << v[2] << ')';
        boxCheckpointSignature += signature.str();
    }
    std::set<std::array<int, 3>> points{{0,0,0}};
    for (const auto& v : forwardOffsets) {
        for (const int sign : {-1, 1}) {
            const std::array<int, 3> p{PeriodicOffset(0, v[0], sign, lx1),
                                       PeriodicOffset(0, v[1], sign, ly1),
                                       PeriodicOffset(0, v[2], sign, lz1 / 2)};
            if (!points.insert(p).second)
                TopologyError("a vector wraps onto the origin or duplicates a periodic neighbour. Increase the box or change the vectors.");
        }
    }
    for (const char* token : {" ClusterDistribution ", " AxialCompositionProfile ",
                              " CylindricalCompositionProfile ", " SphericalCompositionProfile ",
                              " ProjectedCompositionXZ ", " Rasmol ", " OnefileRasmol ", " BlenderSimple "}) {
        if (EvalParam.find(token) != pos)
            TopologyError("this geometry-dependent evaluator currently assumes FCC:" + std::string(token));
    }
    txtstream << "Core topology " << name << ", periodic primitive extents " << lx1 << " x "
              << ly1 << " x " << lz1 / 2 << ", z=" << directionCount
              << ". WriteCSV coordinates are packed site labels; primitive coordinates are (x,y,z/2 integer).";
    logging(txtstream.str());
}

unsigned long long SystemKMCActiveFilteredBase::CoordLinearIndex(
    int x, int y, int z) const {
    return (static_cast<unsigned long long>(x) *
            static_cast<unsigned long long>(ly1)
          + static_cast<unsigned long long>(y)) *
            static_cast<unsigned long long>(lz1)
          + static_cast<unsigned long long>(z);
}

void SystemKMCActiveFilteredBase::NeighborCoords(
    int x, int y, int z, int direction,
    int& xn, int& yn, int& zn) const {
    const int xp1 = PeriodicNext(x, lx);
    const int yp1 = PeriodicNext(y, ly);
    const int zp1 = PeriodicNext(z, lz);
    const int xm1 = PeriodicPrevious(x, lx);
    const int ym1 = PeriodicPrevious(y, ly);
    const int zm1 = PeriodicPrevious(z, lz);

    switch (direction) {
        case  0: xn=xp1; yn=  y; zn=zp1; break;
        case  1: xn=  x; yn=ym1; zn=zp1; break;
        case  2: xn=xm1; yn=  y; zn=zp1; break;
        case  3: xn=  x; yn=yp1; zn=zp1; break;
        case  4: xn=xp1; yn=yp1; zn=  z; break;
        case  5: xn=xm1; yn=yp1; zn=  z; break;
        case  6: xn=  x; yn=yp1; zn=zm1; break;
        case  7: xn=xp1; yn=  y; zn=zm1; break;
        case  8: xn=xm1; yn=  y; zn=zm1; break;
        case  9: xn=  x; yn=ym1; zn=zm1; break;
        case 10: xn=xp1; yn=ym1; zn=  z; break;
        case 11: xn=xm1; yn=ym1; zn=  z; break;
        default: xn=x; yn=y; zn=z; break;
    }
}

std::uint32_t SystemKMCActiveFilteredBase::OffsetSite(std::uint32_t site,
    const std::array<int,3>& offset, int sign) const {
    const int x = PeriodicOffset(fixedX[site], offset[0], sign, lx1);
    const int y = PeriodicOffset(fixedY[site], offset[1], sign, ly1);
    const int z = isFcc ? PeriodicOffset(fixedZ[site], offset[2], sign, lz1)
                        : 2 * PeriodicOffset(fixedZ[site] / 2, offset[2], sign, lz1 / 2) + ((x ^ y) & 1);
    return coordToSite[CoordLinearIndex(x,y,z)];
}

int SystemKMCActiveFilteredBase::OppositeDirection(int direction) const {
    if (isFcc) return FccReverse(direction);
    return direction < canonicalCount ? direction + canonicalCount : direction - canonicalCount;
}

std::uint32_t SystemKMCActiveFilteredBase::CanonicalBondKey(std::uint32_t site, int d) const {
    if (d < canonicalCount) return site * canonicalCount + d;
    const auto neighbor = neighborSite[static_cast<std::size_t>(site) * directionCount + d];
    return neighbor * canonicalCount + OppositeDirection(d);
}

void SystemKMCActiveFilteredBase::BuildFixedTopology() {
    const auto nSites = static_cast<unsigned long long>(TotalAtoms);
    if (nSites * static_cast<unsigned long long>(canonicalCount) >=
        static_cast<unsigned long long>(InvalidRow32)) {
        throw NanoKMCError("Active-Filtered: lattice too large for 32-bit canonical keys");
    }

    if (trackParticleIdentity) particleAtSite.resize(nSites);
    fixedX.resize(nSites);
    fixedY.resize(nSites);
    fixedZ.resize(nSites);

    const unsigned long long fullGridSize =
        static_cast<unsigned long long>(lx1) *
        static_cast<unsigned long long>(ly1) *
        static_cast<unsigned long long>(lz1);
    coordToSite.assign(static_cast<std::size_t>(fullGridSize), InvalidSite32);

    for (std::uint32_t site = 0;
         site < static_cast<std::uint32_t>(nSites); ++site) {
        const int x = xpr[site];
        const int y = ypr[site];
        const int z = zpr[site];
        if (trackParticleIdentity) particleAtSite[site] = site;  // Coordinates here came from particle slot site.
        fixedX[site] = x;
        fixedY[site] = y;
        fixedZ[site] = z;
        coordToSite[CoordLinearIndex(x,y,z)] = site;
    }

    neighborSite.resize(static_cast<std::size_t>(nSites) * directionCount);
    for (std::uint32_t site = 0;
         site < static_cast<std::uint32_t>(nSites); ++site) {
        for (int d = 0; d < directionCount; ++d) {
            std::uint32_t nb;
            if (isFcc && forwardOffsets.empty()) {
                int xn, yn, zn;
                NeighborCoords(fixedX[site], fixedY[site], fixedZ[site], d, xn, yn, zn);
                nb = coordToSite[CoordLinearIndex(xn,yn,zn)];
            } else {
                const bool forward = d < canonicalCount;
                const auto& v = forwardOffsets[forward ? d : OppositeDirection(d)];
                nb = OffsetSite(site, v, forward ? 1 : -1);
            }
            if (nb == InvalidSite32) {
                throw NanoKMCError("Active-Filtered: invalid neighbour mapping");
            }
            neighborSite[static_cast<std::size_t>(site) * directionCount + d] = nb;
        }
    }
    if (!isFcc) {
        // A custom generating set may describe independent planes or chains.
        // On a periodic translation graph all components have the same size.
        std::vector<bool> seen(nSites);
        std::vector<std::uint32_t> reached{0};
        seen[0] = true;
        for (std::size_t i = 0; i < reached.size(); ++i) {
            const auto base = static_cast<std::size_t>(reached[i]) * directionCount;
            for (int d = 0; d < directionCount; ++d) {
                const auto nb = neighborSite[base + d];
                if (!seen[nb]) {
                    seen[nb] = true;
                    reached.push_back(nb);
                }
            }
        }
        txtstream << "Periodic graph connected components: " << nSites / reached.size();
        logging(txtstream.str());
    }
}

// All sites of the periodic FCC lattice have the same directed adjacency.
// Cancel the mutual edge and the four spectators shared by both endpoints.
void SystemKMCActiveFilteredBase::InitializePairStencils() {
    constexpr int commonNeighbors = CoordinationNumber - 1 - SpectatorsPerEnd;
    for (int direction = 0; direction < CanonicalDirectionCount; ++direction) {
        const auto partner = neighborSite[direction];  // Representative first site is 0.
        const auto* second = &neighborSite[static_cast<std::size_t>(partner) * CoordinationNumber];
        std::array<bool, CoordinationNumber> omitFirst{}, omitSecond{};
        omitFirst[direction] = true;
        omitSecond[OppositeDirection(direction)] = true;
        int common = 0;
        for (int i = 0; i < CoordinationNumber; ++i) {
            if (omitFirst[i]) continue;
            for (int j = 0; j < CoordinationNumber; ++j) {
                if (!omitSecond[j] && neighborSite[i] == second[j]) {
                    omitFirst[i] = true;
                    omitSecond[j] = true;
                    ++common;
                    break;
                }
            }
        }
        if (common != commonNeighbors) {
            throw NanoKMCError("Active-Filtered: unexpected FCC pair geometry.");
        }
        int nFirst = 0, nSecond = 0;
        for (int d = 0; d < CoordinationNumber; ++d) {
            if (!omitFirst[d]) stencils[direction].firstDirections[nFirst++] = d;
            if (!omitSecond[d]) stencils[direction].secondDirections[nSecond++] = d;
        }
    }
}

void SystemKMCActiveFilteredBase::InitializeSiteSpeciesCache() {
    if (NSpecies > 256) {
        throw NanoKMCError("Active-Filtered currently supports at most 256 species in its fixed-site cache.");
    }
    siteSpecies.resize(static_cast<std::size_t>(TotalAtoms));
    for (std::uint32_t site = 0;
         site < static_cast<std::uint32_t>(TotalAtoms); ++site) {
        const int species =
            (this->*GetSpecies)(fixedX[site], fixedY[site], fixedZ[site]);
        if (species < 0 || species >= NSpecies) {
            throw NanoKMCError("Active-Filtered: invalid species in fixed-site cache");
        }
        siteSpecies[site] = static_cast<unsigned char>(species);
    }
}

template<nkprofile::Mode M>
void SystemKMCActiveFilteredBase::AddActiveKey(std::uint32_t key) {
    NK_COUNT_POLICY(M,active_insertions, 1);
    // Initialization enumerates each key once. During a local exchange, the
    // old endpoint and spectator species establish that this key was inactive.
    const std::uint32_t row = static_cast<std::uint32_t>(activeKeys.size());
    activeRow[key] = row;
    activeKeys.push_back(key);
}

// Swap-delete preserves a dense uniform sampling population in O(1). The row
// order still determines which key a given RNG draw selects. Exact restart
// therefore restores the saved activeKeys sequence before rebuilding activeRow.
template<nkprofile::Mode M>
void SystemKMCActiveFilteredBase::RemoveActiveKey(std::uint32_t key) {
    NK_COUNT_POLICY(M,active_removals, 1);
    const std::uint32_t row = activeRow[key];
    const std::uint32_t lastKey = activeKeys.back();
    activeKeys[row] = lastKey;
    activeRow[lastKey] = row;
    activeKeys.pop_back();
    activeRow[key] = InvalidRow32;
}

// Edits outside advancement use the same list operation without a collector.
template void SystemKMCActiveFilteredBase::AddActiveKey<nkprofile::Mode::Off>(std::uint32_t);
template void SystemKMCActiveFilteredBase::RemoveActiveKey<nkprofile::Mode::Off>(std::uint32_t);

void SystemKMCActiveFilteredBase::InitializeFastActiveList() {
    activeRow.assign(static_cast<std::size_t>(TotalAtoms) * canonicalCount, InvalidRow32);
    activeKeys.clear();
    activeKeys.reserve(static_cast<std::size_t>(BondNumber));

    for (std::uint32_t site = 0;
         site < static_cast<std::uint32_t>(TotalAtoms); ++site) {
        const std::size_t base =
            static_cast<std::size_t>(site) * directionCount;
        for (int d = 0; d < canonicalCount; ++d) {
            const std::uint32_t nb = neighborSite[base+d];
            if (Eligible(siteSpecies[site], siteSpecies[nb])) {
                AddActiveKey(site * canonicalCount +
                             static_cast<std::uint32_t>(d));
            }
        }
    }
    BondNumber = static_cast<unsigned long long>(activeKeys.size());
}

// Each exterior bond touches exactly one exchanged endpoint. The mutual bond
// stays eligible for every symmetric rule. A restricted rule must also
// consider a third spectator species adjacent to either exchanged endpoint.
template<bool FixedFcc, SystemKMCActiveFilteredBase::ExchangeRule Rule, nkprofile::Mode M, bool DeriveFccWork>
void SystemKMCActiveFilteredBase::UpdateEndpointBonds(
    std::uint32_t site, std::uint32_t partner, int oldSpecies, int newSpecies) {
    const int degree = FixedFcc ? CoordinationNumber : directionCount;
    const int half = FixedFcc ? CanonicalDirectionCount : canonicalCount;
    // Exactly one neighbour in this scan is the unchanged mutual bond.
    if constexpr (!DeriveFccWork) {
        NK_COUNT_POLICY(M,endpoint_incidences, degree);
        NK_COUNT_POLICY(M,exterior_bonds_tested, degree - 1);
    }
    const std::size_t base = static_cast<std::size_t>(site) * degree;
    for (int d = 0; d < degree; ++d) {
        const std::uint32_t neighbor = neighborSite[base + d];
        if (neighbor == partner) continue;
        const int spectator = siteSpecies[neighbor];
        bool add = spectator == oldSpecies;
        if constexpr (Rule == ExchangeRule::AllUnlike) {
            if (spectator != oldSpecies && spectator != newSpecies) continue;
        } else if constexpr (Rule == ExchangeRule::Mask) {
            const bool before = exchangeMask[oldSpecies * NSpecies + spectator] != 0;
            const bool after = exchangeMask[newSpecies * NSpecies + spectator] != 0;
            if (before == after) continue;
            add = after;
        }
        const std::uint32_t key = d < half ? site * half + d
            : neighbor * half + (FixedFcc ? FccReverse(d) : OppositeDirection(d));
        if (add) AddActiveKey<M>(key);
        else RemoveActiveKey<M>(key);
    }
}

void SystemKMCActiveFilteredBase::GatherLocalPairEnvironment(
    std::uint32_t firstSite, std::uint32_t secondSite,
    int canonicalDirection, LocalPairEnvironment& env) const {
    env.firstSite = firstSite;
    env.secondSite = secondSite;
    env.selectedDirection = canonicalDirection;
    env.firstSpecies = static_cast<int>(siteSpecies[firstSite]);
    env.secondSpecies = static_cast<int>(siteSpecies[secondSite]);

    const std::size_t firstBase =
        static_cast<std::size_t>(firstSite) * CoordinationNumber;
    const std::size_t secondBase =
        static_cast<std::size_t>(secondSite) * CoordinationNumber;
    for (int d = 0; d < CoordinationNumber; ++d) {
        const std::uint32_t a = neighborSite[firstBase+d];
        const std::uint32_t b = neighborSite[secondBase+d];
        env.firstNeighborSite[d] = a;
        env.secondNeighborSite[d] = b;
        env.firstNeighborSpecies[d] = static_cast<int>(siteSpecies[a]);
        env.secondNeighborSpecies[d] = static_cast<int>(siteSpecies[b]);
    }
}

void SystemKMCActiveFilteredBase::ValidateAcceptanceStateOrAbort(const char*) {
}

void SystemKMCActiveFilteredBase::DetermineBonds() {
    // Build only the structures used by the Active-Filtered engine.
    BuildFixedTopology();
    if (isFcc) InitializePairStencils();
    InitializeSiteSpeciesCache();
    InitializeFastActiveList();
    InitializeAcceptanceState();
#ifdef NANOKMC_COMPONENT_PROFILE
    // The evaluator and validated exchange graph remain fixed for this instance.
    cacheUpdatesPerSwap = AcceptedCacheUpdatesPerSwap();
#endif
    if (pendingAttempts != MeanClock) InitializeAttemptCheckpoint();

    txtstream << "Active-Filtered initialization: B=" << BondNumber
              << " flat_keys=" << activeKeys.size();
    logging(txtstream.str());
}

// A selected eligible pair undergoes the model's conditional acceptance test.
// Rejection consumes the proposal and its clock credit. Occupations, structural
// membership and occupation-dependent evaluator caches change on acceptance.
template<bool FixedFcc, bool Masked, bool NativeThreshold, nkprofile::Mode M, bool DeriveFccWork>
#if defined(_MSC_VER)
__forceinline
#elif defined(__GNUC__) || defined(__clang__)
inline __attribute__((always_inline))
#endif
void SystemKMCActiveFilteredBase::JumpUsingPolicy() {
    static_assert(!DeriveFccWork || (FixedFcc && !Masked && NativeThreshold));
    if (activeKeys.empty()) return;

    NK_PHASE_POLICY(M,Selection);
    const std::uint32_t key = activeKeys[
        RandomIndex<M>(static_cast<unsigned long long>(activeKeys.size()))];
    const auto half = static_cast<std::uint32_t>(FixedFcc ? CanonicalDirectionCount : canonicalCount);
    const int degree = FixedFcc ? CoordinationNumber : directionCount;
    const std::uint32_t firstSite = key / half;
    const int direction = static_cast<int>(key % half);
    const std::uint32_t secondSite =
        neighborSite[static_cast<std::size_t>(firstSite) * degree + direction];

#ifndef NDEBUG
    if (!Eligible(siteSpecies[firstSite], siteSpecies[secondSite])) {
        std::cerr << "Active-Filtered: inactive key selected" << std::endl;
        std::exit(2);
    }
#endif

    NK_PHASE_POLICY(M,EnergyAcceptance);
    ++BenchmarkProbabilityEvaluationCount;
    if constexpr (NativeThreshold) {
        const auto cutoff = PairAcceptanceThreshold(firstSite, secondSite, direction);
        NK_COUNT_POLICY(M,rng_words, cutoff != 0 && cutoff != metropolis::always);
        if (!metropolis::accept(cutoff, randomStream.engine)) return;
    } else {
        const double probability = PairAcceptanceProbability(firstSite, secondSite, direction);
        if (!RandomAccept<M>(probability)) return;
    }

    NK_PHASE_POLICY(M,Exchange);
    const int firstSpecies = static_cast<int>(siteSpecies[firstSite]);
    const int secondSpecies = static_cast<int>(siteSpecies[secondSite]);

    if (trackParticleIdentity) std::swap(particleAtSite[firstSite], particleAtSite[secondSite]);

    // Derived cached descriptors see the pre-exchange species values explicitly.
#ifdef NANOKMC_COMPONENT_PROFILE
    if constexpr (M != nkprofile::Mode::Off) {
        if constexpr (DeriveFccWork) {
            NK_PHASE_POLICY(M,Refresh);
        } else if (cacheUpdatesPerSwap != 0) {
            NK_PHASE_POLICY(M,Refresh);
            NK_COUNT_POLICY(M,cache_updates, cacheUpdatesPerSwap);
        }
    }
#endif
    BeforeAcceptedLabelSwap(firstSite, secondSite, firstSpecies, secondSpecies, direction);
    NK_PHASE_POLICY(M,Exchange);
    siteSpecies[firstSite] = static_cast<unsigned char>(secondSpecies);
    siteSpecies[secondSite] = static_cast<unsigned char>(firstSpecies);

    ++NAccepted;
    ++BenchmarkActiveTableUpdateCount;

    NK_PHASE_POLICY(M,AffectedRefresh);
    if constexpr (Masked) {
        UpdateEndpointBonds<FixedFcc, ExchangeRule::Mask, M, DeriveFccWork>(firstSite, secondSite, firstSpecies, secondSpecies);
        UpdateEndpointBonds<FixedFcc, ExchangeRule::Mask, M, DeriveFccWork>(secondSite, firstSite, secondSpecies, firstSpecies);
    } else if (DeriveFccWork || NSpecies == 2) {
        UpdateEndpointBonds<FixedFcc, ExchangeRule::Binary, M, DeriveFccWork>(firstSite, secondSite, firstSpecies, secondSpecies);
        UpdateEndpointBonds<FixedFcc, ExchangeRule::Binary, M, DeriveFccWork>(secondSite, firstSite, secondSpecies, firstSpecies);
    } else {
        UpdateEndpointBonds<FixedFcc, ExchangeRule::AllUnlike, M, DeriveFccWork>(firstSite, secondSite, firstSpecies, secondSpecies);
        UpdateEndpointBonds<FixedFcc, ExchangeRule::AllUnlike, M, DeriveFccWork>(secondSite, firstSite, secondSpecies, firstSpecies);
    }
    NK_PHASE_POLICY(M,Other);
    if (acceptedEvents) {
        // BondNumber still holds the pre-proposal population used by the mean clock.
        const bool exact = pendingAttempts != MeanClock;
        const auto endpoint = exact ? static_cast<double>(exactEventAttempt) / TotalAtoms
            : static_cast<double>(StepCount) + (MCStepAccount + MCSIncrementPerAttempt());
        BondNumber = activeKeys.size();
        acceptedEvents->accept(exact ? exactEventAttempt : 0, endpoint, firstSite, secondSite,
                               firstSpecies, secondSpecies);
    } else {
        BondNumber = activeKeys.size();
    }
}

template<bool FixedFcc, bool Masked, nkprofile::Mode M>
SystemKMCActiveFilteredBase::ConfiguredTarget<M> SystemKMCActiveFilteredBase::ConfiguredKernel() {
#ifdef NANOKMC_COMPONENT_PROFILE
    if constexpr (M != nkprofile::Mode::Off)
        return &RunFilteredTrial<FixedFcc, Masked, false, M>;
    else
#endif
        return &SystemKMCActiveFilteredBase::JumpUsingPolicy<FixedFcc, Masked, false, M>;
}

template<nkprofile::Mode M>
SystemKMCActiveFilteredBase::ConfiguredTarget<M> SystemKMCActiveFilteredBase::ConfiguredTrial() const {
    if (isFcc)
        return exchangeMask.empty() ? ConfiguredKernel<true, false, M>() : ConfiguredKernel<true, true, M>();
    return exchangeMask.empty() ? ConfiguredKernel<false, false, M>() : ConfiguredKernel<false, true, M>();
}

#ifdef NANOKMC_COMPONENT_PROFILE
template<bool FixedFcc, bool Masked, bool NativeThreshold, nkprofile::Mode M, bool DeriveFccWork>
void SystemKMCActiveFilteredBase::RunFilteredTrial(SystemClass& system) {
    static_cast<SystemKMCActiveFilteredBase&>(system)
        .JumpUsingPolicy<FixedFcc, Masked, NativeThreshold, M, DeriveFccWork>();
}

template<nkprofile::Mode M>
SystemClass::ProfileTrial SystemKMCActiveFilteredBase::ProfiledTrial() const {
    if (UsesConfiguredExchange()) return ConfiguredTrial<M>();
    if (DerivesFccBinaryWork()) return &RunFilteredTrial<true, false, true, M, true>;
    return &RunFilteredTrial<true, false, true, M>;
}

SystemClass::ProfileTrial SystemKMCActiveFilteredBase::SharedFilteredTrial(nkprofile::Mode mode) const {
    // Both the mean and exact clocks call this bound function directly.
    if (mode == nkprofile::Mode::Detailed) return ProfiledTrial<nkprofile::Mode::Detailed>();
    return ProfiledTrial<nkprofile::Mode::Summary>();
}
#endif

// Inline the shared trial into this virtual entry point for native FCC.
// The configurable kernels have their own addresses selected during setup.
void SystemKMCActiveFilteredBase::JumpAttempt() {
    JumpUsingPolicy<true, false, true, nkprofile::Mode::Off>();
}

void SystemKMCActiveFilteredBase::JumpAttemptConfigured() {
    (this->*configuredTrial)();
}

// Trials operate on fixed-site labels. At the interval boundary, synchronize
// the packed lattice and any tracked particle back-references used by observers.
void SystemKMCActiveFilteredBase::FinishEvolutionInterval() {
    if (!trackParticleIdentity) {
        for (std::uint32_t site = 0; site < siteSpecies.size(); ++site) {
            (this->*SetSpecies)(fixedX[site], fixedY[site], fixedZ[site], siteSpecies[site]);
        }
        return;
    }
    for (std::uint32_t site = 0; site < particleAtSite.size(); ++site) {
        const auto particle = particleAtSite[site];
        const int x = fixedX[site], y = fixedY[site], z = fixedZ[site];
        xpr[particle] = x;
        ypr[particle] = y;
        zpr[particle] = z;
        xyzpointer[x][y][z] = &npr[particle];
        (this->*SetSpecies)(x, y, z, siteSpecies[site]);
    }
}

// Explicit audit and session-validation paths check the synchronized lattice,
// eligible membership and inverse rows, then invoke the concrete evaluator audit.
// A mismatch reported here terminates the worker with exit(2), without unwinding
// automatic objects in the calling frames.
void SystemKMCActiveFilteredBase::ValidateBaseStateOrAbort(const char* context) {
    unsigned long long bruteActive = 0;
    for (std::uint32_t site = 0;
         site < static_cast<std::uint32_t>(TotalAtoms); ++site) {
        if (trackParticleIdentity) {
            const auto particle = particleAtSite[site];
            if (xpr[particle] != fixedX[site] || ypr[particle] != fixedY[site] ||
                zpr[particle] != fixedZ[site] ||
                xyzpointer[fixedX[site]][fixedY[site]][fixedZ[site]] != &npr[particle]) {
                std::cerr << "Particle mapping mismatch at " << context << std::endl;
                std::exit(2);
            }
        }
        const int realSpecies =
            (this->*GetSpecies)(fixedX[site], fixedY[site], fixedZ[site]);
        if (realSpecies != static_cast<int>(siteSpecies[site])) {
            std::cerr << "Active-Filtered species-cache mismatch at " << context
                      << " site=" << site << std::endl;
            std::exit(2);
        }
        const std::size_t base =
            static_cast<std::size_t>(site) * directionCount;
        for (int d = 0; d < canonicalCount; ++d) {
            const std::uint32_t key =
                site * canonicalCount + static_cast<std::uint32_t>(d);
            const std::uint32_t nb = neighborSite[base+d];
            const bool expected = Eligible(siteSpecies[site], siteSpecies[nb]);
            const bool listed = activeRow[key] != InvalidRow32;
            if (expected != listed) {
                std::cerr << "Active-Filtered active-list mismatch at " << context
                          << " key=" << key << std::endl;
                std::exit(2);
            }
            if (expected) ++bruteActive;
        }
    }

    if (bruteActive != activeKeys.size() || bruteActive != BondNumber) {
        std::cerr << "Active-Filtered active-count mismatch at " << context
                  << " list=" << activeKeys.size()
                  << " BondNumber=" << BondNumber
                  << " brute=" << bruteActive << std::endl;
        std::exit(2);
    }
    for (std::uint32_t row = 0; row < activeKeys.size(); ++row) {
        const std::uint32_t key = activeKeys[row];
        if (activeRow[key] != row) {
            std::cerr << "Active-Filtered reverse-row mismatch at " << context
                      << " row=" << row << std::endl;
            std::exit(2);
        }
    }
    ValidateAcceptanceStateOrAbort(context);
}

void SystemKMCActiveFilteredBase::CopyOccupationFrame(std::vector<unsigned char>& frame) const {
    // Fixed sites were built in public xyz order, independently of particle identity.
    frame = siteSpecies;
}

unsigned long long SystemKMCActiveFilteredBase::CountUnequalBenchmarkBonds() const {
    unsigned long long count = 0;
    for (std::size_t site = 0; site < siteSpecies.size(); ++site) {
        for (int d = 0; d < canonicalCount; ++d) {
            const auto nb = neighborSite[site * directionCount + d];
            count += siteSpecies[site] != siteSpecies[nb];
        }
    }
    return count;
}

void SystemKMCActiveFilteredBase::EvalSysStep(unsigned long long n) {
    if (SysEvalParam.find(" OptimizationAudit ") != pos ||
        SysEvalParam.find(" ActiveFilteredAudit ") != pos) {
        ValidateBaseStateOrAbort("evaluation checkpoint");
    }
    SystemKMCHomogenous::EvalSysStep(n);
}
