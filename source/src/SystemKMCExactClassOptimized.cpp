#include "SystemKMCExactClassOptimized.h"
#include "NanoKMCError.h"
#include <algorithm>
#include <cassert>

SystemKMCExactClassOptimized::SystemKMCExactClassOptimized()
    : optimizedClockIncrement(0.0), optimizedEventCount(0) {
}

SystemKMCExactClassOptimized::~SystemKMCExactClassOptimized() {
}

void SystemKMCExactClassOptimized::InitSubSys() {
    SystemKMCExactClassCore::InitSubSys();
    txtstream << "System exact-class optimized: KMCExactClassOptimized";
    logging(txtstream.str());
}

bool SystemKMCExactClassOptimized::RecomputeMCSIncrementEveryAttempt() const {
    // Q is the sum of class population times class probability. Local repair can change Q
    // even when the number of active bonds is constant. AdvanceSegment checks the cached
    // 6/Q mean MCS credit before each event draws a class or changes a site.
    return true;
}

double SystemKMCExactClassOptimized::MCSIncrementPerAttempt() const {
    return CheckedWeightedIncrement("KMCExactClassOptimized", totalRateWeight, optimizedClockIncrement);
}

void SystemKMCExactClassOptimized::InitializeSiteTables() {
    const auto size = static_cast<std::size_t>(TotalAtoms);
    neighbors.resize(size);
    zeroNeighborCount.resize(size);
    speciesAtSite.resize(size);
    for (Site site = 0; site < size; ++site) {
        speciesAtSite[site] = static_cast<unsigned char>(
            (this->*GetSpecies)(fixedX[site], fixedY[site], fixedZ[site]));
    }
    for (Site site = 0; site < size; ++site) {
        int count = 0;
        auto& adjacent = neighbors[site];
        for (int d = 0; d < 12; ++d) {
            int x, y, z;
            NeighborCoords(fixedX[site], fixedY[site], fixedZ[site], d, x, y, z);
            adjacent[d] = FixedSiteIndex(x, y, z);
            count += speciesAtSite[adjacent[d]] == 0;
        }
        zeroNeighborCount[site] = static_cast<unsigned char>(count);
    }
}

void SystemKMCExactClassOptimized::BuildEventPlans() {
    // Translating a periodic FCC bond preserves native direction and first-visit
    // order. Capture the inherited interleaved shell order at the origin.
    for (int axis = 0; axis < 6; ++axis) {
        auto& plan = eventPlans[axis];
        plan = EventPlan{};
        const std::array<Site, 2> endpoints{0, neighbors[0][axis]};
        struct ShellSite { Site site; unsigned char end, direction; int coefficient; };
        std::vector<ShellSite> shell;
        for (int d = 0; d < 12; ++d) {
            for (unsigned char end = 0; end < 2; ++end) {
                const Site site = neighbors[endpoints[end]][d];
                const int delta = end == 0 ? 1 : -1;
                auto existing = std::find_if(shell.begin(), shell.end(),
                    [site](const ShellSite& v) { return v.site == site; });
                if (existing == shell.end())
                    shell.push_back({site, end, static_cast<unsigned char>(d), delta});
                else
                    existing->coefficient += delta;
            }
        }

        std::vector<Site> seenKeys;
        for (const auto& center : shell) {
            const bool centerFlips = center.site == endpoints[0] || center.site == endpoints[1];
            if (center.coefficient == 0 && !centerFlips) continue;
            EventRow row{};
            row.end = center.end;
            row.direction = center.direction;
            row.coefficient = static_cast<signed char>(center.coefficient);
            if (center.coefficient != 0) ++plan.countWrites;
            for (int d = 0; d < 12; ++d) {
                const auto key = CanonicalBondKeyFromIncident(center.site, d);
                if (std::find(seenKeys.begin(), seenKeys.end(), key) != seenKeys.end()) continue;
                seenKeys.push_back(key);
                const Site other = neighbors[center.site][d];
                const bool flip = centerFlips || other == endpoints[0] || other == endpoints[1];
                const auto found = std::find_if(shell.begin(), shell.end(),
                    [other](const ShellSite& v) { return v.site == other; });
                const int otherDelta = found == shell.end() ? 0 : found->coefficient;
                if (!flip && center.coefficient == otherDelta) continue;
                row.visits[row.visitCount++] = {static_cast<unsigned char>(d),
                    static_cast<unsigned char>(key % 6ULL), flip};
                ++plan.incidenceCount;
            }
            plan.rows[plan.rowCount++] = row;
        }
    }
}

signed char SystemKMCExactClassOptimized::RateClassAtSites(Site first, Site second) const {
    if (speciesAtSite[first] == speciesAtSite[second]) return InactiveClass;
    const bool firstIsZero = speciesAtSite[first] == 0;
    const int delta = firstIsZero ? zeroNeighborCount[first] - zeroNeighborCount[second] + 1
                                  : zeroNeighborCount[second] - zeroNeighborCount[first] + 1;
    const int rateClass = std::max(delta, 0);
    if (rateClass >= RateClassCount)
        throw NanoKMCError("KMCExactClassOptimized: invalid FCC rate class");
    return static_cast<signed char>(rateClass);
}

template<nkprofile::Mode M>
void SystemKMCExactClassOptimized::RefreshRows(const EventPlan& plan,
                                               const SiteRows& centers, int sign) {
    // Apply all count changes first, so every subsequent class sees the new state.
    for (unsigned i = 0; i < plan.rowCount; ++i) {
        const int coefficient = plan.rows[i].coefficient;
        if (coefficient == 0) continue;
        auto& n = zeroNeighborCount[centers[i]];
        const int updated = n + sign * coefficient;
        assert(updated >= 0 && updated <= 12);
        n = static_cast<unsigned char>(updated);
    }
    NK_COUNT_POLICY(M, cache_updates, plan.countWrites);
    NK_COUNT_POLICY(M, incidence_visits, plan.incidenceCount);
    unsigned refreshed = 0;
    for (unsigned i = 0; i < plan.rowCount; ++i) {
        const auto& row = plan.rows[i];
        const Site center = centers[i];
        const auto& adjacent = neighbors[center];
        for (unsigned j = 0; j < row.visitCount; ++j) {
            const auto& visit = row.visits[j];
            const Site other = adjacent[visit.direction];
            const Site anchor = visit.direction < 6 ? center : other;
            const auto key = anchor * 6ULL + visit.canonical;
            const signed char oldClass = bondClass[key];
            if (!visit.touchesExchange && oldClass == InactiveClass) continue;
            if constexpr (M != nkprofile::Mode::Off) ++refreshed;
            const signed char newClass = RateClassAtSites(center, other);
            if (newClass == oldClass) continue;
            NK_COUNT_POLICY(M, reclassifications,
                            oldClass != InactiveClass && newClass != InactiveClass);
            if (oldClass != InactiveClass) RemoveBondKey<M>(key);
            if (newClass != InactiveClass) AddBondKey<M>(key, newClass);
        }
    }
    NK_COUNT_POLICY(M, affected_items, refreshed);
}

void SystemKMCExactClassOptimized::UpdateOptimizedClock() {
    optimizedClockIncrement = (totalRateWeight > 0.0)
        ? 6.0 / totalRateWeight : 0.0;
}

void SystemKMCExactClassOptimized::DetermineBonds() {
    SystemKMCExactClassCore::DetermineBonds();
    InitializeSiteTables();
    BuildEventPlans();
    optimizedEventCount = 0;
    UpdateOptimizedClock();
    MCSIncrementPerAttempt();  // Reject an unsafe initial catalogue during native validation.

    // One-time consistency check: the O(1) classifier must reproduce the
    // reference classifier for every canonical bond at initialization.
    const unsigned long long canonicalBondCount =
        static_cast<unsigned long long>(TotalAtoms) * 6ULL;
    for (unsigned long long key = 0; key < canonicalBondCount; ++key) {
        if (RateClassAtSites(key / 6ULL, neighbors[key / 6ULL][key % 6ULL]) != bondClass[key]) {
            std::cerr << "KMCExactClassOptimized: initial fast-class mismatch at key "
                      << key << std::endl;
            std::exit(2);
        }
    }

    txtstream << "Exact-class optimized initialization: B=" << BondNumber
              << " Q=" << std::setprecision(16) << totalRateWeight
              << " dMCS=" << optimizedClockIncrement;
    logging(txtstream.str());
}

void SystemKMCExactClassOptimized::JumpAttempt() {
    JumpWithPolicy<nkprofile::Mode::Off>();
}
#ifdef NANOKMC_COMPONENT_PROFILE
SystemClass::ProfileTrial SystemKMCExactClassOptimized::BindProfileTrial(nkprofile::Mode mode) const {
    RequireProfileTrialOwner<SystemKMCExactClassOptimized>();
    if (mode == nkprofile::Mode::Detailed)
        return [](SystemClass& system) { static_cast<SystemKMCExactClassOptimized&>(system).JumpWithPolicy<nkprofile::Mode::Detailed>(); };
    return [](SystemClass& system) { static_cast<SystemKMCExactClassOptimized&>(system).JumpWithPolicy<nkprofile::Mode::Summary>(); };
}
#endif

template<nkprofile::Mode M>
void SystemKMCExactClassOptimized::JumpWithPolicy() {
    if (BondNumber == 0 || totalRateWeight <= 0.0) return;

    NK_PHASE_POLICY(M, Selection);
    const double target = RandomUnit<M>() * totalRateWeight;
    double cumulative = 0.0;
    int selectedClass = -1;
    for (int c = 0; c < RateClassCount; ++c) {
        cumulative += static_cast<double>(classBonds[c].size()) * classProbability[c];
        if (!classBonds[c].empty() && target < cumulative) {
            selectedClass = c;
            break;
        }
    }
    if (selectedClass < 0) {
        for (int c = RateClassCount - 1; c >= 0; --c) {
            if (!classBonds[c].empty()) { selectedClass = c; break; }
        }
    }
    if (selectedClass < 0) {
        NK_PHASE_POLICY(M, Other);
        return;
    }

    const std::vector<unsigned long long>& selectedList = classBonds[selectedClass];
    const unsigned long long key = selectedList[RandomIndex<M>(selectedList.size())];

    NK_PHASE_POLICY(M, Affected);
    const auto axis = key % 6ULL;
    const Site first = key / 6ULL;
    const Site second = neighbors[first][axis];
    const std::array<Site, 2> endpoints{first, second};
    const auto& plan = eventPlans[axis];
    SiteRows centers;
    for (unsigned i = 0; i < plan.rowCount; ++i) {
        const auto& row = plan.rows[i];
        centers[i] = neighbors[endpoints[row.end]][row.direction];
    }

    NK_PHASE_POLICY(M, Exchange);
    const int s = speciesAtSite[first];
    const int sn = speciesAtSite[second];
    if (s == sn)
        throw NanoKMCError("KMCExactClassOptimized: selected class bond became inactive");
    ExchangeSites(fixedX[first], fixedY[first], fixedZ[first],
                  fixedX[second], fixedY[second], fixedZ[second], s, sn);
    speciesAtSite[first] = static_cast<unsigned char>(sn);
    speciesAtSite[second] = static_cast<unsigned char>(s);

    NK_PHASE_POLICY(M, Refresh);
    ++NAccepted;
    ++BenchmarkActiveTableUpdateCount;
    RefreshRows<M>(plan, centers, s == 0 ? -1 : 1);

    ++optimizedEventCount;
    // Recompute Q from the eight class populations every 65,536 events to limit
    // accumulated rounding error. The pre-trial guard checks each resulting credit.
    if ((optimizedEventCount & 0xFFFFULL) == 0ULL) {
        RecalculateTotalRateWeight();
    }
    UpdateOptimizedClock();
    NK_PHASE_POLICY(M, Other);
}

void SystemKMCExactClassOptimized::ValidateOptimizedStateOrAbort(
    const char* context) {

    // Full O(N) audit used only at evaluation/checkpoint boundaries, outside
    // EvolutionWallSecondsCumulative.  It validates both the cached neighbour
    // counts and every exact class against the original reference classifier.
    for (unsigned long long site = 0;
         site < static_cast<unsigned long long>(TotalAtoms); ++site) {
        int brute = 0;
        const int x = fixedX[site];
        const int y = fixedY[site];
        const int z = fixedZ[site];
        if (speciesAtSite[site] != (this->*GetSpecies)(x, y, z))
            throw NanoKMCError("KMCExactClassOptimized: fixed-site species mismatch");
        for (int d = 0; d < 12; ++d) {
            int ax, ay, az;
            NeighborCoords(x, y, z, d, ax, ay, az);
            if ((this->*GetSpecies)(ax, ay, az) == 0) ++brute;
        }
        if (brute != static_cast<int>(zeroNeighborCount[site])) {
            std::cerr << "KMCExactClassOptimized: cached neighbour-count mismatch at "
                      << context << " site=" << site
                      << " cached=" << static_cast<int>(zeroNeighborCount[site])
                      << " brute=" << brute << std::endl;
            std::exit(2);
        }
    }

    unsigned long long activeCount = 0;
    double q = 0.0;
    const unsigned long long canonicalBondCount =
        static_cast<unsigned long long>(TotalAtoms) * 6ULL;
    for (unsigned long long key = 0; key < canonicalBondCount; ++key) {
        const signed char expected = RateClassForKey(key);
        if (expected != bondClass[key]) {
            std::cerr << "KMCExactClassOptimized: class mismatch at "
                      << context << " key=" << key
                      << " cached=" << static_cast<int>(bondClass[key])
                      << " expected=" << static_cast<int>(expected) << std::endl;
            std::exit(2);
        }
        if (expected != InactiveClass) {
            ++activeCount;
            q += classProbability[static_cast<int>(expected)];
        }
    }
    if (activeCount != BondNumber) {
        std::cerr << "KMCExactClassOptimized: active-count mismatch at "
                  << context << " cached=" << BondNumber
                  << " brute=" << activeCount << std::endl;
        std::exit(2);
    }
    const double tol = 1e-10 * std::max(1.0, std::abs(q));
    if (std::abs(q - totalRateWeight) > tol) {
        std::cerr << "KMCExactClassOptimized: Q mismatch at " << context
                  << " cached=" << std::setprecision(17) << totalRateWeight
                  << " brute=" << q << std::endl;
        std::exit(2);
    }
}

void SystemKMCExactClassOptimized::EvalSysStep(unsigned long long n) {
    if (SysEvalParam.find(" OptimizationAudit ") != pos) {
        ValidateOptimizedStateOrAbort("evaluation checkpoint");
    }
    SystemKMCExactClassCore::EvalSysStep(n);
}
