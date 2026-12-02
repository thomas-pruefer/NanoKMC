#include "SystemKMCClassical.h"
#include "NanoKMCError.h"

namespace {
struct Offset {
    int x, y, z;
};

// These entries are indexed directly by the original random direction draw.
constexpr std::array<Offset, 12> directions{{
    { 1, 0, 1}, { 0,-1, 1}, {-1, 0, 1}, { 0, 1, 1},
    { 1, 1, 0}, {-1, 1, 0}, { 0, 1,-1}, { 1, 0,-1},
    {-1, 0,-1}, { 0,-1,-1}, { 1,-1, 0}, {-1,-1, 0}
}};

constexpr auto exteriorOffsets() {
    std::array<std::array<Offset, 7>, directions.size()> result{};
    for (std::size_t i = 0; i < directions.size(); ++i) {
        const Offset partner = directions[i];
        std::size_t n = 0;
        for (const Offset delta : directions) {
            const int x = delta.x - partner.x;
            const int y = delta.y - partner.y;
            const int z = delta.z - partner.z;
            const int squaredDistance = x*x + y*y + z*z;
            // Discard the partner (0) and the four common nearest neighbours (2).
            if (squaredDistance != 0 && squaredDistance != 2) result[i][n++] = delta;
        }
        if (n != result[i].size()) throw "Incorrect FCC exterior stencil";
    }
    return result;
}
constexpr auto exterior = exteriorOffsets();

inline int wrapped(int coordinate, int displacement, int mask) {
    return (static_cast<unsigned>(coordinate) + static_cast<unsigned>(displacement)) & mask;
}
}  // namespace

SystemKMCClassical::SystemKMCClassical() {
    classProbability.fill(0.0);
}

SystemKMCClassical::~SystemKMCClassical() {
}

void SystemKMCClassical::InitSubSys() {
    SystemKMCHomogenous::InitSubSys();
    if (NSpecies != 2) {
        throw NanoKMCError("KMCClassical requires exactly two species.");
    }
    txtstream << "System: KMCClassical";
    logging(txtstream.str());
}

void SystemKMCClassical::CodeCalculation() {
    classProbability[0] = 1.0;
    for (int c = 1; c < RateClassCount; ++c) {
        classProbability[c] = std::exp(-Ea / kT * static_cast<double>(c));
    }
}

void SystemKMCClassical::DetermineBonds() {
    BondNumber = 0;
    for (unsigned long long atom = 0;
         atom < static_cast<unsigned long long>(TotalAtoms); ++atom) {
        const int x = xpr[atom];
        const int y = ypr[atom];
        const int z = zpr[atom];
        const int s = GetSpecies2S(x, y, z);
        for (int d = 0; d < 6; ++d) {
            const Offset step = directions[d];
            if (s != GetSpecies2S(wrapped(x, step.x, lx), wrapped(y, step.y, ly),
                                  wrapped(z, step.z, lz))) ++BondNumber;
        }
    }

    txtstream << "Classical initialization: B=" << BondNumber;
    logging(txtstream.str());
}

double SystemKMCClassical::MCSIncrementPerAttempt() const {
    if (TotalAtoms <= 0) return 0.0;
    // One classical MCS is N random site-neighbour proposals.
    return 1.0 / static_cast<double>(TotalAtoms);
}

int SystemKMCClassical::ExchangeClass(
    int x, int y, int z, int xn, int yn, int zn, int direction, int firstSpecies) const {

    // The four common neighbours cancel in the binary exchange energy. Reflect the
    // seven remaining offsets through the bond midpoint to count both exterior shells.
    int difference = 0;
    for (const Offset delta : exterior[direction]) {
        const int atFirst = GetSpecies2S(wrapped(x, delta.x, lx), wrapped(y, delta.y, ly),
                                         wrapped(z, delta.z, lz));
        const int atSecond = GetSpecies2S(wrapped(xn, -delta.x, lx), wrapped(yn, -delta.y, ly),
                                          wrapped(zn, -delta.z, lz));
        difference += atSecond - atFirst;
    }
    return firstSpecies == 0 ? difference : -difference;
}

void SystemKMCClassical::UpdateBondNumberAfterAcceptedExchange(int exchangeClass) {
    // Each net unit of the signed exchange class adds two unlike bonds.
    const long long delta = 2LL * exchangeClass;
    const long long updated = static_cast<long long>(BondNumber) + delta;
    if (updated < 0) {
        std::cerr << "KMCClassical: BondNumber underflow" << std::endl;
        std::exit(2);
    }
    BondNumber = static_cast<unsigned long long>(updated);
}

void SystemKMCClassical::JumpAttempt() {
    JumpWithPolicy<nkprofile::Mode::Off>();
}
#ifdef NANOKMC_COMPONENT_PROFILE
SystemClass::ProfileTrial SystemKMCClassical::BindProfileTrial(nkprofile::Mode mode) const {
    RequireProfileTrialOwner<SystemKMCClassical>();
    if (mode == nkprofile::Mode::Detailed)
        return [](SystemClass& system) { static_cast<SystemKMCClassical&>(system).JumpWithPolicy<nkprofile::Mode::Detailed>(); };
    return [](SystemClass& system) { static_cast<SystemKMCClassical&>(system).JumpWithPolicy<nkprofile::Mode::Summary>(); };
}
#endif

template<nkprofile::Mode M>
void SystemKMCClassical::JumpWithPolicy() {
    NK_PHASE_POLICY(M, Selection);
    NK_COUNT_POLICY(M, original_trials, 1);
    const unsigned long long selectedAtom =
        RandomIndex<M>(static_cast<unsigned long long>(TotalAtoms));
    const int x = xpr[selectedAtom];
    const int y = ypr[selectedAtom];
    const int z = zpr[selectedAtom];
    const int s = GetSpecies2S(x, y, z);

    const int direction = static_cast<int>(RandomIndex<M>(CoordinationNumber));
    const Offset step = directions[direction];
    const int xn = wrapped(x, step.x, lx);
    const int yn = wrapped(y, step.y, ly);
    const int zn = wrapped(z, step.z, lz);
    const int sn = GetSpecies2S(xn, yn, zn);

    NK_PHASE_POLICY(M, StructuralTest);
    NK_COUNT_POLICY(M, structural_tests, 1);
    if (s == sn) {
        ++BenchmarkInactiveRejectedCount;
        NK_PHASE_POLICY(M, Other);
        return;
    }

    NK_PHASE_POLICY(M, EnergyAcceptance);
    ++BenchmarkProbabilityEvaluationCount;
    const int exchangeClass = ExchangeClass(x, y, z, xn, yn, zn, direction, s);
    const double p = classProbability[exchangeClass > 0 ? exchangeClass : 0];
    if (!RandomAccept<M>(p)) {
        NK_PHASE_POLICY(M, Other);
        return;
    }

    NK_PHASE_POLICY(M, Refresh);
    UpdateBondNumberAfterAcceptedExchange(exchangeClass);

    // Classical blind proposal does not require atom-identity bookkeeping: xpr
    // remains the fixed site enumeration and only the site species are swapped.
    // Fixed-site enumeration keeps the proposal stream deterministic for a fixed seed.
    NK_PHASE_POLICY(M, Exchange);
    SetSpecies2S(x, y, z, sn);
    SetSpecies2S(xn, yn, zn, s);
    ++NAccepted;
    NK_PHASE_POLICY(M, Other);
}
