#include <algorithm>
#include "SystemKMCRateCategoryOptimized.h"
#include "NanoKMCError.h"
#include <cassert>
SystemKMCRateCategoryOptimized::SystemKMCRateCategoryOptimized()
    : rateCategoryCount(4), rateCategoryWidth(2), totalMajorantWeight(0.0),
      categoryClockIncrement(0.0), categoryEventCount(0) {
    categoryUpperProbability.fill(0.0);
}

SystemKMCRateCategoryOptimized::~SystemKMCRateCategoryOptimized() {
}

void SystemKMCRateCategoryOptimized::InitSubSys() {
    SystemKMCBinaryRateBase::InitSubSys();
    if (NSpecies != 2) {
        throw NanoKMCError("KMCRateCategoryOptimized requires exactly two species.");
    }

    bool supplied = false;
    const auto setting = InputParam("RateCategoryCount", "nanokmc.in", &supplied);
    rateCategoryCount = supplied ? Str2Int(setting) : 4;
    if (rateCategoryCount != 1 && rateCategoryCount != 2 &&
        rateCategoryCount != 4 && rateCategoryCount != 8) {
        throw NanoKMCError("KMCRateCategoryOptimized: RateCategoryCount must be "
                           "1, 2, 4, or 8 (default: 4).");
    }
    rateCategoryWidth = RateClassCount / rateCategoryCount;

    txtstream << "System rate-category optimized: KMCRateCategoryOptimized"
              << " - RateCategoryCount=" << rateCategoryCount
              << " - exact classes/category=" << rateCategoryWidth;
    logging(txtstream.str());
}

bool SystemKMCRateCategoryOptimized::RecomputeMCSIncrementEveryAttempt() const {
    // Qhat changes after accepted exchanges.  The value itself is cached, so
    // requesting it per proposal checks the cached credit before selection.
    return true;
}

double SystemKMCRateCategoryOptimized::MCSIncrementPerAttempt() const {
    return CheckedWeightedIncrement("KMCRateCategoryOptimized", totalMajorantWeight, categoryClockIncrement);
}

int SystemKMCRateCategoryOptimized::CategoryForRateClass(int rateClass) const {
    if (rateClass < 0 || rateClass >= RateClassCount) return -1;
    return rateClass / rateCategoryWidth;
}

void SystemKMCRateCategoryOptimized::InitializeCategoryBounds() {
    categoryUpperProbability.fill(0.0);
    for (int g = 0; g < rateCategoryCount; ++g) {
        const int firstClass = g * rateCategoryWidth;
        // p_c decreases monotonically with c, hence the first exact class in
        // each contiguous category is its valid majorant probability.
        categoryUpperProbability[g] = classProbability[firstClass];
    }
}

void SystemKMCRateCategoryOptimized::InitializeZeroNeighborCounts() {
    speciesAtSite.resize(static_cast<std::size_t>(TotalAtoms));
    zeroNeighborCount.assign(static_cast<std::size_t>(TotalAtoms), 0);
    for (unsigned long long site = 0;
         site < static_cast<unsigned long long>(TotalAtoms); ++site) {
        int count = 0;
        const int x = fixedX[site];
        const int y = fixedY[site];
        const int z = fixedZ[site];
        for (int d = 0; d < 12; ++d) {
            int xn, yn, zn;
            NeighborCoords(x, y, z, d, xn, yn, zn);
            if ((this->*GetSpecies)(xn, yn, zn) == 0) ++count;
        }
        speciesAtSite[site] = static_cast<unsigned char>(GetSpecies2S(x,y,z));
        zeroNeighborCount[site] = static_cast<unsigned char>(count);
    }
}

signed char SystemKMCRateCategoryOptimized::RateClassAtSites(
    unsigned long long siteA, unsigned long long siteB) const {

    const int sA = speciesAtSite[siteA];
    const int sB = speciesAtSite[siteB];
    if (sA == sB) return InactiveClass;

    unsigned long long site0, site1;
    if (sA == 0 && sB == 1) {
        site0 = siteA;
        site1 = siteB;
    } else if (sA == 1 && sB == 0) {
        site0 = siteB;
        site1 = siteA;
    } else {
        std::cerr << "KMCRateCategoryOptimized requires binary species 0/1."
                  << std::endl;
        std::exit(2);
    }

    const int delta = static_cast<int>(zeroNeighborCount[site0])
                    - static_cast<int>(zeroNeighborCount[site1]) + 1;
    const int rateClass = (delta > 0) ? delta : 0;
    if (rateClass < 0 || rateClass >= RateClassCount) {
        std::cerr << "KMCRateCategoryOptimized: invalid exact class "
                  << rateClass << " delta=" << delta << std::endl;
        std::exit(2);
    }
    return static_cast<signed char>(rateClass);
}

template<nkprofile::Mode M>
void SystemKMCRateCategoryOptimized::AddCategoryBond(
    unsigned long long key, signed char category) {

    if (category == InactiveCategory) return;
    if (bondCategory[key] != InactiveCategory) {
        std::cerr << "KMCRateCategoryOptimized: duplicate category insertion"
                  << std::endl;
        std::exit(2);
    }

    const int g = static_cast<int>(category);
    categoryRow[key] = categoryBonds[g].size();
    NK_COUNT_POLICY(M, active_insertions, 1);
    categoryBonds[g].push_back(key);
    bondCategory[key] = category;
    ++BondNumber;
    totalMajorantWeight += categoryUpperProbability[g];
}

template<nkprofile::Mode M>
void SystemKMCRateCategoryOptimized::RemoveCategoryBond(
    unsigned long long key) {

    const signed char category = bondCategory[key];
    if (category == InactiveCategory) return;

    const int g = static_cast<int>(category);
    std::vector<unsigned long long>& list = categoryBonds[g];
    const unsigned long long row = categoryRow[key];
    const unsigned long long lastKey = list.back();

    list[row] = lastKey;
    categoryRow[lastKey] = row;
    NK_COUNT_POLICY(M, active_removals, 1);
    list.pop_back();

    bondCategory[key] = InactiveCategory;
    categoryRow[key] = 0;
    --BondNumber;
    totalMajorantWeight -= categoryUpperProbability[g];
}

void SystemKMCRateCategoryOptimized::RecalculateMajorantWeight() {
    totalMajorantWeight = 0.0;
    for (int g = 0; g < rateCategoryCount; ++g) {
        totalMajorantWeight += static_cast<double>(categoryBonds[g].size())
                             * categoryUpperProbability[g];
    }
}

void SystemKMCRateCategoryOptimized::UpdateClockIncrement() {
    categoryClockIncrement = (totalMajorantWeight > 0.0)
        ? 6.0 / totalMajorantWeight : 0.0;
}

void SystemKMCRateCategoryOptimized::BuildStencils() {
    // Generate the parent's *wrapped*, first-visit sequence at the origin.
    // Every allowed FCC translation maps this sequence to the same local
    // closure. Deduplication here also handles overlapping periodic images.
    for (int direction = 0; direction < 6; ++direction) {
        Stencil& plan = stencils[direction];
        plan = Stencil{};
        int bx, by, bz;
        NeighborCoords(0,0,0,direction,bx,by,bz);
        const auto partner = FixedSiteIndex(bx,by,bz);
        std::vector<unsigned long long> sites;
        auto slot = [&](unsigned long long site) {
            const auto found = std::find(sites.begin(), sites.end(), site);
            if (found != sites.end())
                return static_cast<unsigned char>(found - sites.begin());
            if (sites.size() >= MaxLocalSites)
                throw NanoKMCError("Rate-category local site capacity exceeded");
            auto index = static_cast<unsigned char>(sites.size());
            sites.push_back(site);
            plan.sites.push_back({fixedX[site], fixedY[site], fixedZ[site]});
            return index;
        };

        std::array<int, MaxLocalSites> coefficients{};
        for (int d = 0; d < 12; ++d) {
            int x, y, z;
            NeighborCoords(0,0,0,d,x,y,z);
            ++coefficients[slot(FixedSiteIndex(x,y,z))];
            NeighborCoords(bx,by,bz,d,x,y,z);
            --coefficients[slot(FixedSiteIndex(x,y,z))];
        }
        const std::size_t shellSites = sites.size();
        std::vector<unsigned long long> seen;
        for (std::size_t i = 0; i < shellSites; ++i) {
            if (!coefficients[i]) continue;
            plan.countChanges.push_back({static_cast<unsigned char>(i),
                                         static_cast<signed char>(coefficients[i])});
            const auto center = sites[i];
            for (int d = 0; d < 12; ++d) {
                const auto key = CanonicalBondKeyFromIncident(center,d);
                if (std::find(seen.begin(),seen.end(),key) != seen.end()) continue;
                seen.push_back(key);
                const auto first = key / 6;
                const int canonical = static_cast<int>(key % 6);
                int x, y, z;
                NeighborCoords(fixedX[first],fixedY[first],fixedZ[first],canonical,x,y,z);
                const auto second = FixedSiteIndex(x,y,z);
                const auto u = slot(first);
                const auto v = slot(second);
                const bool flip = first == 0 || first == partner || second == 0 || second == partner;
                if (flip || coefficients[u] != coefficients[v])
                    plan.bonds.push_back({u,v,static_cast<unsigned char>(canonical),flip});
            }
        }
    }
}

void SystemKMCRateCategoryOptimized::ResolveSites(const Stencil& stencil, int x, int y,
                                                  int z, LocalSites& sites) const {
    for (std::size_t i = 0; i < stencil.sites.size(); ++i) {
        const auto& offset = stencil.sites[i];
        const auto px = (static_cast<unsigned>(x) + offset.x) & lx;
        const auto py = (static_cast<unsigned>(y) + offset.y) & ly;
        const auto pz = (static_cast<unsigned>(z) + offset.z) & lz;
        // BuildFixedSiteMap numbers every second z in x/y/z order.
        sites[i] = ((static_cast<unsigned long long>(px)*ly1 + py)*lz1 + pz) / 2;
    }
}

template<nkprofile::Mode M>
void SystemKMCRateCategoryOptimized::RefreshAffected(
    const Stencil& stencil, const LocalSites& sites, int sign) {
    for (const auto& change : stencil.countChanges) {
        auto& count = zeroNeighborCount[sites[change.slot]];
        const int updated = count + sign * change.coefficient;
        assert(updated >= 0 && updated <= 12);
        count = static_cast<unsigned char>(updated);
    }
    NK_COUNT_POLICY(M, cache_updates, stencil.countChanges.size());
    NK_COUNT_POLICY(M, incidence_visits, stencil.bonds.size());
    unsigned int refreshed = 0;
    for (const auto& visit : stencil.bonds) {
        const auto first = sites[visit.first];
        const auto key = first * 6ULL + visit.direction;
        const auto old = bondCategory[key];
        // No flip at either endpoint: equal labels stay equal.
        if (!visit.touchesExchange && old == InactiveCategory) continue;
        if constexpr (M != nkprofile::Mode::Off) ++refreshed;
        RefreshBondKeyDifferential<M>(key, old, RateClassAtSites(first,sites[visit.second]));
    }
    NK_COUNT_POLICY(M, affected_items, refreshed);
}

template<nkprofile::Mode M>
void SystemKMCRateCategoryOptimized::RefreshBondKeyDifferential(
    unsigned long long key, signed char oldCategory, signed char exactClass) {
    const signed char newCategory = (exactClass == InactiveClass)
        ? InactiveCategory
        : static_cast<signed char>(CategoryForRateClass(static_cast<int>(exactClass)));

    if (oldCategory == newCategory) return;
    NK_COUNT_POLICY(M, reclassifications, oldCategory != InactiveCategory && newCategory != InactiveCategory);
    if (oldCategory != InactiveCategory) RemoveCategoryBond<M>(key);
    if (newCategory != InactiveCategory) AddCategoryBond<M>(key, newCategory);
}

void SystemKMCRateCategoryOptimized::DetermineBonds() {
    BuildFixedSiteMap();
    InitializeCategoryBounds();
    for (int g = 0; g < MaxCategoryCount; ++g) categoryBonds[g].clear();

    const unsigned long long canonicalBondCount =
        static_cast<unsigned long long>(TotalAtoms) * 6ULL;
    bondCategory.assign(canonicalBondCount, InactiveCategory);
    categoryRow.assign(canonicalBondCount, 0ULL);

    InitializeZeroNeighborCounts();
    BuildStencils();

    BondNumber = 0;
    totalMajorantWeight = 0.0;
    categoryEventCount = 0;

    for (unsigned long long key = 0; key < canonicalBondCount; ++key) {
        int x, y, z, xn, yn, zn;
        ResolveCanonicalBond(key, x, y, z, xn, yn, zn);
        const signed char exactClass = RateClassAtSites(key/6ULL, FixedSiteIndex(xn,yn,zn));
        if (exactClass == InactiveClass) continue;
        const signed char category = static_cast<signed char>(
            CategoryForRateClass(static_cast<int>(exactClass)));
        AddCategoryBond(key, category);
    }

    RecalculateMajorantWeight();
    UpdateClockIncrement();
    MCSIncrementPerAttempt();  // Reject an unsafe initial catalogue during native validation.

    txtstream << "Rate-category initialization: B=" << BondNumber
              << " M=" << rateCategoryCount
              << " Qhat=" << std::setprecision(16) << totalMajorantWeight
              << " dMCS=" << categoryClockIncrement;
    logging(txtstream.str());
    for (int g = 0; g < rateCategoryCount; ++g) {
        const int firstClass = g * rateCategoryWidth;
        const int lastClass = firstClass + rateCategoryWidth - 1;
        txtstream << "Rate category " << g
                  << " exact_classes=" << firstClass << ".." << lastClass
                  << " N=" << categoryBonds[g].size()
                  << " p_hat=" << categoryUpperProbability[g];
        logging(txtstream.str());
    }

    ValidateOptimizedStateOrAbort("initialization");
}

void SystemKMCRateCategoryOptimized::JumpAttempt() {
    JumpWithPolicy<nkprofile::Mode::Off>();
}
#ifdef NANOKMC_COMPONENT_PROFILE
SystemClass::ProfileTrial SystemKMCRateCategoryOptimized::BindProfileTrial(nkprofile::Mode mode) const {
    RequireProfileTrialOwner<SystemKMCRateCategoryOptimized>();
    if (mode == nkprofile::Mode::Detailed)
        return [](SystemClass& system) { static_cast<SystemKMCRateCategoryOptimized&>(system).JumpWithPolicy<nkprofile::Mode::Detailed>(); };
    return [](SystemClass& system) { static_cast<SystemKMCRateCategoryOptimized&>(system).JumpWithPolicy<nkprofile::Mode::Summary>(); };
}
#endif

template<nkprofile::Mode M>
void SystemKMCRateCategoryOptimized::JumpWithPolicy() {
    if (BondNumber == 0 || totalMajorantWeight <= 0.0) return;

    NK_PHASE_POLICY(M, Selection);
    const double target = RandomUnit<M>() * totalMajorantWeight;
    double cumulative = 0.0;
    int selectedCategory = -1;
    for (int g = 0; g < rateCategoryCount; ++g) {
        cumulative += static_cast<double>(categoryBonds[g].size())
                    * categoryUpperProbability[g];
        if (!categoryBonds[g].empty() && target < cumulative) {
            selectedCategory = g;
            break;
        }
    }
    if (selectedCategory < 0) {
        for (int g = rateCategoryCount - 1; g >= 0; --g) {
            if (!categoryBonds[g].empty()) { selectedCategory = g; break; }
        }
    }
    if (selectedCategory < 0) {
        NK_PHASE_POLICY(M, Other);
        return;
    }

    const std::vector<unsigned long long>& selectedList =
        categoryBonds[selectedCategory];
    const unsigned long long key =
        selectedList[RandomIndex<M>(static_cast<unsigned long long>(selectedList.size()))];

    NK_PHASE_POLICY(M, EnergyAcceptance);
    int x, y, z, xn, yn, zn;
    ResolveCanonicalBond(key,x,y,z,xn,yn,zn);
    const auto first = key / 6ULL;
    const auto second = FixedSiteIndex(xn,yn,zn);
    const signed char exactClass = RateClassAtSites(first,second);
    if (exactClass == InactiveClass) {
        std::cerr << "KMCRateCategoryOptimized: selected category bond became inactive"
                  << std::endl;
        std::exit(2);
    }
    if (CategoryForRateClass(static_cast<int>(exactClass)) != selectedCategory) {
        std::cerr << "KMCRateCategoryOptimized: selected bond/category mismatch"
                  << std::endl;
        std::exit(2);
    }

    ++BenchmarkProbabilityEvaluationCount;
    const double exactProbability = classProbability[static_cast<int>(exactClass)];
    const double upperProbability = categoryUpperProbability[selectedCategory];
    // A bond was proposed in proportion to its category bound. This residual restores
    // its exact weight. AdvanceSegment credits the pre-trial mean time on a rejection too.
    const double residualAcceptance = exactProbability / upperProbability;
    if (!RandomAccept<M>(residualAcceptance)) {
        NK_PHASE_POLICY(M, Other);
        return;
    }

    NK_PHASE_POLICY(M, Affected);
    const auto& stencil = stencils[key % 6ULL];
    LocalSites sites;
    ResolveSites(stencil,x,y,z,sites);

    NK_PHASE_POLICY(M, Exchange);
    const int s = speciesAtSite[first];
    const int sn = speciesAtSite[second];
    ExchangeSites(x,y,z,xn,yn,zn,s,sn);
    speciesAtSite[first] = static_cast<unsigned char>(sn);
    speciesAtSite[second] = static_cast<unsigned char>(s);
    NK_PHASE_POLICY(M, Refresh);
    ++NAccepted;
    ++BenchmarkActiveTableUpdateCount;
    RefreshAffected<M>(stencil,sites,s == 0 ? -1 : 1);

    ++categoryEventCount;
    if ((categoryEventCount & 0xFFFFULL) == 0ULL) {
        RecalculateMajorantWeight();
    }
    UpdateClockIncrement();
    NK_PHASE_POLICY(M, Other);
}

void SystemKMCRateCategoryOptimized::ValidateOptimizedStateOrAbort(
    const char* context) {

    for (unsigned long long site = 0;
         site < static_cast<unsigned long long>(TotalAtoms); ++site) {
        if (speciesAtSite[site] != GetSpecies2S(fixedX[site],fixedY[site],fixedZ[site]))
            throw NanoKMCError("Rate-category cached site label mismatch");
        int brute = 0;
        const int x = fixedX[site];
        const int y = fixedY[site];
        const int z = fixedZ[site];
        for (int d = 0; d < 12; ++d) {
            int ax, ay, az;
            NeighborCoords(x, y, z, d, ax, ay, az);
            if ((this->*GetSpecies)(ax, ay, az) == 0) ++brute;
        }
        if (brute != static_cast<int>(zeroNeighborCount[site])) {
            std::cerr << "KMCRateCategoryOptimized: cached neighbour-count mismatch at "
                      << context << " site=" << site
                      << " cached=" << static_cast<int>(zeroNeighborCount[site])
                      << " brute=" << brute << std::endl;
            std::exit(2);
        }
    }

    unsigned long long activeCount = 0;
    double qhat = 0.0;
    const unsigned long long canonicalBondCount =
        static_cast<unsigned long long>(TotalAtoms) * 6ULL;
    for (unsigned long long key = 0; key < canonicalBondCount; ++key) {
        const signed char exactClass = RateClassForKey(key);
        const signed char expectedCategory = (exactClass == InactiveClass)
            ? InactiveCategory
            : static_cast<signed char>(
                CategoryForRateClass(static_cast<int>(exactClass)));
        if (expectedCategory != bondCategory[key]) {
            std::cerr << "KMCRateCategoryOptimized: category mismatch at "
                      << context << " key=" << key
                      << " cached=" << static_cast<int>(bondCategory[key])
                      << " expected=" << static_cast<int>(expectedCategory)
                      << std::endl;
            std::exit(2);
        }
        if (expectedCategory != InactiveCategory) {
            ++activeCount;
            qhat += categoryUpperProbability[static_cast<int>(expectedCategory)];
        }
    }

    if (activeCount != BondNumber) {
        std::cerr << "KMCRateCategoryOptimized: active-count mismatch at "
                  << context << " cached=" << BondNumber
                  << " brute=" << activeCount << std::endl;
        std::exit(2);
    }
    const double tol = 1e-10 * std::max(1.0, std::abs(qhat));
    if (std::abs(qhat - totalMajorantWeight) > tol) {
        std::cerr << "KMCRateCategoryOptimized: Qhat mismatch at " << context
                  << " cached=" << std::setprecision(17) << totalMajorantWeight
                  << " brute=" << qhat << std::endl;
        std::exit(2);
    }

    unsigned long long listPopulation = 0;
    for (int g = 0; g < rateCategoryCount; ++g) {
        listPopulation += categoryBonds[g].size();
    }
    if (listPopulation != BondNumber) {
        std::cerr << "KMCRateCategoryOptimized: list population mismatch at "
                  << context << std::endl;
        std::exit(2);
    }
}

void SystemKMCRateCategoryOptimized::EvalSysStep(unsigned long long n) {
    if (SysEvalParam.find(" OptimizationAudit ") != pos) {
        ValidateOptimizedStateOrAbort("evaluation checkpoint");
    }
    SystemKMCHomogenous::EvalSysStep(n);
}
