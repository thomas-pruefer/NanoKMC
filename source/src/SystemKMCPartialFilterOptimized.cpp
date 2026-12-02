#include "SystemKMCPartialFilterOptimized.h"
#include <cassert>

namespace {
struct Offset {
    int x, y, z;
};
struct CountChange {
    Offset site;
    int delta;
};
struct OwnerChange {
    unsigned long long atom;
    int delta;
};

// The trial indexes these in the same order as the core's NeighborCoords.
constexpr std::array<Offset, 12> directions{{
    { 1, 0, 1}, { 0,-1, 1}, {-1, 0, 1}, { 0, 1, 1},
    { 1, 1, 0}, {-1, 1, 0}, { 0, 1,-1}, { 1, 0,-1},
    {-1, 0,-1}, { 0,-1,-1}, { 1,-1, 0}, {-1,-1, 0}
}};

constexpr bool exterior(int x, int y, int z) {
    const int squared = x*x + y*y + z*z;
    return squared != 0 && squared != 2;
}

constexpr auto makeOrderedExterior() {
    std::array<std::array<CountChange, 14>, directions.size()> result{};
    for (std::size_t i = 0; i < directions.size(); ++i) {
        const Offset b = directions[i];
        std::size_t used = 0;
        for (const Offset s : directions) {
            // Retain the first-shell, second-shell visitation order for each
            // direction. Neither the endpoints nor the shared sites can edit
            // the owner vector, so eliminating them preserves swap-delete order.
            if (exterior(s.x-b.x, s.y-b.y, s.z-b.z))
                result[i][used++] = {s, 1};
            const Offset t{b.x+s.x, b.y+s.y, b.z+s.z};
            if (exterior(t.x, t.y, t.z))
                result[i][used++] = {t, -1};
        }
        if (used != result[i].size()) throw "Incorrect Partial-Filter FCC stencil";
    }
    return result;
}
constexpr auto orderedExterior = makeOrderedExterior();

inline int wrapped(int coordinate, int displacement, int mask) {
    return (static_cast<unsigned>(coordinate) + static_cast<unsigned>(displacement)) & mask;
}
}  // namespace

SystemKMCPartialFilterOptimized::SystemKMCPartialFilterOptimized() {
}

SystemKMCPartialFilterOptimized::~SystemKMCPartialFilterOptimized() {
}

void SystemKMCPartialFilterOptimized::InitSubSys() {
    SystemKMCPartialFilterCore::InitSubSys();
    txtstream << "System partial-filter optimized: KMCPartialFilterOptimized";
    logging(txtstream.str());
}

unsigned long long SystemKMCPartialFilterOptimized::CoordLinearIndexFast(
    int x, int y, int z) const {
    return (static_cast<unsigned long long>(x) * static_cast<unsigned long long>(ly1)
          + static_cast<unsigned long long>(y)) * static_cast<unsigned long long>(lz1)
          + static_cast<unsigned long long>(z);
}

unsigned char SystemKMCPartialFilterOptimized::SpeciesOneCountAt(
    int x, int y, int z) const {
    return speciesOneNeighborCount[CoordLinearIndexFast(x, y, z)];
}

void SystemKMCPartialFilterOptimized::SetSpeciesOneCountAt(
    int x, int y, int z, int value) {
    if (value < 0 || value > 12) {
        std::cerr << "KMCPartialFilterOptimized: neighbour-count range error"
                  << std::endl;
        std::exit(2);
    }
    speciesOneNeighborCount[CoordLinearIndexFast(x, y, z)] =
        static_cast<unsigned char>(value);
}

void SystemKMCPartialFilterOptimized::InitializeSpeciesOneNeighborCounts() {
    const unsigned long long fullGridSize =
        static_cast<unsigned long long>(lx1) *
        static_cast<unsigned long long>(ly1) *
        static_cast<unsigned long long>(lz1);
    speciesOneNeighborCount.assign(fullGridSize, 0);

    for (unsigned long long atom = 0;
         atom < static_cast<unsigned long long>(TotalAtoms); ++atom) {
        const int x = xpr[atom];
        const int y = ypr[atom];
        const int z = zpr[atom];
        int count = 0;
        for (int d = 0; d < 12; ++d) {
            int xn, yn, zn;
            NeighborCoords(x, y, z, d, xn, yn, zn);
            if ((this->*GetSpecies)(xn, yn, zn) == 1) ++count;
        }
        SetSpeciesOneCountAt(x, y, z, count);
    }
}

void SystemKMCPartialFilterOptimized::DetermineBonds() {
    // Let the internal core construct the validated initial eligible-A population
    // and structural unlike-bond count.
    SystemKMCPartialFilterCore::DetermineBonds();
    InitializeSpeciesOneNeighborCounts();

    // Verify the cached neighbour counts against the core eligibility definition
    // once at initialization. This is outside the evolution timer.
    for (unsigned long long atom = 0;
         atom < static_cast<unsigned long long>(TotalAtoms); ++atom) {
        const int x = xpr[atom];
        const int y = ypr[atom];
        const int z = zpr[atom];
        const bool fastEligible = ((this->*GetSpecies)(x, y, z) == 0)
                               && (SpeciesOneCountAt(x, y, z) > 0);
        const bool listed = (eligibleRow[atom] != invalidRow);
        if (fastEligible != listed) {
            std::cerr << "KMCPartialFilterOptimized: initial eligibility mismatch"
                      << " atom=" << atom << std::endl;
            std::exit(2);
        }
    }

    ValidateFastProbabilitySampleOrAbort("initialization");  // Included in the first scheduled scalar count.

    txtstream << "Partial-filter optimized initialization: B=" << BondNumber
              << " eligible_A=" << eligibleA.size()
              << " dMCS=" << std::setprecision(16) << partialClockIncrement;
    logging(txtstream.str());
}

double SystemKMCPartialFilterOptimized::FastPairMetropolisProbability(int exchangeClass) {
    ++BenchmarkProbabilityEvaluationCount;
    const int rateClass = std::max(0, exchangeClass);
    if (rateClass >= RateClassCount) {
        std::cerr << "KMCPartialFilterOptimized: invalid rate class "
                  << rateClass << " delta=" << exchangeClass << std::endl;
        std::exit(2);
    }
    return classProbability[rateClass];
}

template<nkprofile::Mode M>
void SystemKMCPartialFilterOptimized::RefreshExteriorAfterExchange(
    int x, int y, int z, int direction) {

    const auto& shell = orderedExterior[direction];
    std::array<CountChange, 14> crossings;
    std::size_t nCrossings = 0;
    for (const CountChange& change : shell) {
        const Offset site{wrapped(x, change.site.x, lx), wrapped(y, change.site.y, ly),
                          wrapped(z, change.site.z, lz)};
        auto& count = speciesOneNeighborCount[CoordLinearIndexFast(site.x, site.y, site.z)];
        const int previous = count;
        const int updated = previous + change.delta;
        assert(updated >= 0 && updated <= 12);
        count = static_cast<unsigned char>(updated);
        if (previous == 0 || updated == 0)
            crossings[nCrossings++] = {site, change.delta};
    }
    NK_COUNT_POLICY(M, cache_updates, 2 + shell.size());  // Endpoints and exterior.

    NK_PHASE_POLICY(M, Affected);
    std::array<OwnerChange, 14> owners;
    std::size_t nOwners = 0;
    for (std::size_t i = 0; i < nCrossings; ++i) {
        const CountChange& change = crossings[i];
        const Offset site = change.site;
        if (GetSpecies2S(site.x, site.y, site.z) == 0)
            owners[nOwners++] = {xyzpointer[site.x][site.y][site.z][0], change.delta};
    }
    NK_COUNT_POLICY(M, incidence_visits, shell.size());  // Distinct exterior incidences examined.
    NK_COUNT_POLICY(M, affected_items, nOwners);

    NK_PHASE_POLICY(M, Refresh);
    const auto oldSize = eligibleA.size();
    for (std::size_t i = 0; i < nOwners; ++i) {
        if (owners[i].delta > 0) AddEligible<M>(owners[i].atom);
        else RemoveEligible<M>(owners[i].atom);
    }
    if (eligibleA.size() != oldSize) UpdateClockIncrement();
}

void SystemKMCPartialFilterOptimized::UpdateBondNumberAnalytically(int exchangeClass) {
    const long long updated = static_cast<long long>(BondNumber) + 2LL * exchangeClass;
    if (updated < 0) {
        std::cerr << "KMCPartialFilterOptimized: BondNumber underflow"
                  << std::endl;
        std::exit(2);
    }
    BondNumber = static_cast<unsigned long long>(updated);
}

void SystemKMCPartialFilterOptimized::JumpAttempt() {
    JumpWithPolicy<nkprofile::Mode::Off>();
}
#ifdef NANOKMC_COMPONENT_PROFILE
SystemClass::ProfileTrial SystemKMCPartialFilterOptimized::BindProfileTrial(nkprofile::Mode mode) const {
    RequireProfileTrialOwner<SystemKMCPartialFilterOptimized>();
    if (mode == nkprofile::Mode::Detailed)
        return [](SystemClass& system) { static_cast<SystemKMCPartialFilterOptimized&>(system).JumpWithPolicy<nkprofile::Mode::Detailed>(); };
    return [](SystemClass& system) { static_cast<SystemKMCPartialFilterOptimized&>(system).JumpWithPolicy<nkprofile::Mode::Summary>(); };
}
#endif

template<nkprofile::Mode M>
void SystemKMCPartialFilterOptimized::JumpWithPolicy() {
    if (eligibleA.empty()) return;

    NK_PHASE_POLICY(M, Selection);
    const unsigned long long selectedAtom =
        eligibleA[RandomIndex<M>(static_cast<unsigned long long>(eligibleA.size()))];
    const int x = xpr[selectedAtom];
    const int y = ypr[selectedAtom];
    const int z = zpr[selectedAtom];

#ifndef NDEBUG
    if ((this->*GetSpecies)(x, y, z) != 0 || SpeciesOneCountAt(x, y, z) == 0) {
        std::cerr << "KMCPartialFilterOptimized: eligible-list invariant failure"
                  << std::endl;
        std::exit(2);
    }
#endif

    const int direction = static_cast<int>(RandomIndex<M>(12ULL));
    const Offset step = directions[direction];
    const int xn = wrapped(x, step.x, lx);
    const int yn = wrapped(y, step.y, ly);
    const int zn = wrapped(z, step.z, lz);
    const int sn = GetSpecies2S(xn, yn, zn);
    NK_PHASE_POLICY(M, StructuralTest);
    NK_COUNT_POLICY(M, structural_tests, 1);
    if (sn != 1) {
        ++BenchmarkInactiveRejectedCount;
        NK_PHASE_POLICY(M, Other);
        return;
    }
    NK_PHASE_POLICY(M, EnergyAcceptance);
    auto& bAtA = speciesOneNeighborCount[CoordLinearIndexFast(x, y, z)];
    auto& bAtB = speciesOneNeighborCount[CoordLinearIndexFast(xn, yn, zn)];
    // Subtract exterior B counts. bAtA includes the B exchange partner, hence +1.
    const int exchangeClass = static_cast<int>(bAtB) - static_cast<int>(bAtA) + 1;
    const double jumpProbability = FastPairMetropolisProbability(exchangeClass);
    if (!RandomAccept<M>(jumpProbability)) {
        NK_PHASE_POLICY(M, Other);
        return;
    }

    NK_PHASE_POLICY(M, Refresh);
    UpdateBondNumberAnalytically(exchangeClass);

    const int s = 0;
    NK_PHASE_POLICY(M, Exchange);
    ExchangeSites(x, y, z, xn, yn, zn, s, sn);
    NK_PHASE_POLICY(M, Refresh);
    // The old A loses its B neighbor, and the old B gains one. The moving
    // A remains eligible because its new neighbor is the exchanged B.
    assert(bAtA > 0 && bAtB < 12);
    --bAtA;
    ++bAtB;
    RefreshExteriorAfterExchange<M>(x, y, z, direction);
    ++NAccepted;
    ++BenchmarkActiveTableUpdateCount;
    NK_PHASE_POLICY(M, Other);

    // BondNumber is maintained exactly by the local binary-exchange identity
    // above and independently recounted by the Benchmark evaluator at checkpoints.
}

void SystemKMCPartialFilterOptimized::ValidateOptimizedStateOrAbort(
    const char* context) {

    unsigned long long eligibleCount = 0;
    for (unsigned long long atom = 0;
         atom < static_cast<unsigned long long>(TotalAtoms); ++atom) {
        const int x = xpr[atom];
        const int y = ypr[atom];
        const int z = zpr[atom];
        int bruteB = 0;
        for (int d = 0; d < 12; ++d) {
            int ax, ay, az;
            NeighborCoords(x, y, z, d, ax, ay, az);
            if ((this->*GetSpecies)(ax, ay, az) == 1) ++bruteB;
        }
        const int cachedB = static_cast<int>(SpeciesOneCountAt(x, y, z));
        if (bruteB != cachedB) {
            std::cerr << "KMCPartialFilterOptimized: cached neighbour-count mismatch at "
                      << context << " atom=" << atom
                      << " cached=" << cachedB << " brute=" << bruteB << std::endl;
            std::exit(2);
        }
        const bool expectedEligible = ((this->*GetSpecies)(x, y, z) == 0) && bruteB > 0;
        const bool listed = (eligibleRow[atom] != invalidRow);
        if (expectedEligible != listed) {
            std::cerr << "KMCPartialFilterOptimized: eligibility mismatch at "
                      << context << " atom=" << atom << std::endl;
            std::exit(2);
        }
        if (expectedEligible) ++eligibleCount;
    }
    if (eligibleCount != eligibleA.size()) {
        std::cerr << "KMCPartialFilterOptimized: eligible-count mismatch at "
                  << context << " cached=" << eligibleA.size()
                  << " brute=" << eligibleCount << std::endl;
        std::exit(2);
    }
}

void SystemKMCPartialFilterOptimized::EvalSysStep(unsigned long long n) {
    if (SysEvalParam.find(" OptimizationAudit ") != pos) {
        ValidateOptimizedStateOrAbort("evaluation checkpoint");
        ValidateFastProbabilitySampleOrAbort("evaluation checkpoint");
    }
    SystemKMCPartialFilterCore::EvalSysStep(n);
}

void SystemKMCPartialFilterOptimized::ValidateFastProbabilitySampleOrAbort(
    const char* context) {
    // Both calls increment the native probability counter per unlike pair. The check selects
    // no proposal and draws no RNG. Profile segments snapshot the counter after initialization.
    unsigned long long checked = 0;
    constexpr unsigned long long maxChecks = 4096ULL;
    for (unsigned long long atom = 0;
         atom < static_cast<unsigned long long>(TotalAtoms) && checked < maxChecks; ++atom) {
        const int x = xpr[atom];
        const int y = ypr[atom];
        const int z = zpr[atom];
        if ((this->*GetSpecies)(x, y, z) != 0) continue;
        for (int d = 0; d < 12 && checked < maxChecks; ++d) {
            int xn, yn, zn;
            NeighborCoords(x, y, z, d, xn, yn, zn);
            if ((this->*GetSpecies)(xn, yn, zn) != 1) continue;
            const int exchangeClass = static_cast<int>(SpeciesOneCountAt(xn, yn, zn))
                                    - static_cast<int>(SpeciesOneCountAt(x, y, z)) + 1;
            const double fast = FastPairMetropolisProbability(exchangeClass);
            const double reference = PairMetropolisProbability(x, y, z, xn, yn, zn);
            const double tol = 1e-14 * std::max(1.0, std::abs(reference));
            if (std::abs(fast - reference) > tol) {
                std::cerr << "KMCPartialFilterOptimized: fast probability mismatch at "
                          << context << " fast=" << std::setprecision(17) << fast
                          << " reference=" << reference << std::endl;
                std::exit(2);
            }
            ++checked;
        }
    }
}
