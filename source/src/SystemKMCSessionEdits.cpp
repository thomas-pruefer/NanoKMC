#include "SystemKMCActiveFilteredBase.h"

#include <stdexcept>

std::vector<int> SystemKMCActiveFilteredBase::SessionRead(
    const std::vector<std::uint32_t>& sites) const {
    std::vector<int> labels;
    labels.reserve(sites.size());
    for (auto site : sites) labels.push_back(siteSpecies.at(site));
    return labels;
}

std::vector<std::array<int, 3>> SystemKMCActiveFilteredBase::SessionCoordinates(
    const std::vector<std::uint32_t>& sites) const {
    std::vector<std::array<int, 3>> coordinates;
    coordinates.reserve(sites.size());
    for (auto site : sites) {
        if (site >= siteSpecies.size()) throw std::out_of_range("site ID outside the lattice");
        coordinates.push_back({fixedX[site], fixedY[site], isFcc ? fixedZ[site] : fixedZ[site] / 2});
    }
    return coordinates;
}

std::vector<std::string> SystemKMCActiveFilteredBase::SessionSpeciesNames() const {
    return {SpeciesName, SpeciesName + NSpecies};
}

std::uint64_t SystemKMCActiveFilteredBase::SessionEligible() const { return BondNumber; }
std::uint64_t SystemKMCActiveFilteredBase::SessionAccepted() const { return NAccepted; }
std::uint64_t SystemKMCActiveFilteredBase::SessionSelected() const { return NJumps; }
std::uint64_t SystemKMCActiveFilteredBase::SessionSites() const { return siteSpecies.size(); }

void SystemKMCActiveFilteredBase::SessionValidate() {
    FinishEvolutionInterval();
    ValidateBaseStateOrAbort("live session");
    std::vector<long> totals(NSpecies);
    for (auto species : siteSpecies) ++totals[species];
    if (!std::equal(totals.begin(), totals.end(), AtomNumber))
        throw std::logic_error("live session species inventory differs from site occupations");
}

void SystemKMCActiveFilteredBase::SessionApply(
    const std::vector<std::pair<std::uint32_t, int>>& changes) {
    if (trackParticleIdentity)
        throw std::invalid_argument("editable sessions require ParticleTracking=off");
    if (pendingAttempts == MeanClock)
        throw std::invalid_argument("editable sessions require AttemptClock=exact");
    if (changes.empty()) return;

    // Canonicalize the incoming transaction before editing any solver state.
    // Different orderings of the same batch produce the same active-list order.
    auto edits = changes;
    std::sort(edits.begin(), edits.end());
    for (std::size_t i = 0; i < edits.size(); ++i) {
        const auto [site, label] = edits[i];
        if (site >= siteSpecies.size()) throw std::out_of_range("site ID outside the lattice");
        if (label < 0 || label >= NSpecies) throw std::out_of_range("unknown species label");
        if (i && site == edits[i-1].first) throw std::invalid_argument("duplicate site in edit batch");
    }
    edits.erase(std::remove_if(edits.begin(), edits.end(), [this](const auto& edit) {
        return siteSpecies[edit.first] == edit.second;
    }), edits.end());
    if (edits.empty()) return;

    // Secure enough capacity before commit so allocation failure cannot split a batch.
    // Geometric growth keeps repeated single-site insertions amortized.
    const auto current = activeKeys.size();
    const auto limit = activeRow.size();
    const auto extra = std::min(limit - current, edits.size() * directionCount);
    if (activeKeys.capacity() < current + extra) {
        const auto capacity = activeKeys.capacity();
        const auto doubled = capacity + std::min(capacity, limit - capacity);
        activeKeys.reserve(std::max(doubled, current + extra));
    }

    for (const auto& [site, label] : edits) {
        const int old = siteSpecies[site];
        BeforeExternalRelabel(site, old, label);
        --AtomNumber[old];
        ++AtomNumber[label];
        siteSpecies[site] = static_cast<unsigned char>(label);
    }

    // Both ends may change. Visit a shared bond only from its canonical end
    // in that case and evaluate its permission using the final occupations.
    const auto bySite = [](const auto& lhs, const auto& rhs) { return lhs.first < rhs.first; };
    for (const auto& [site, label] : edits) {
        const auto offset = static_cast<std::size_t>(site) * directionCount;
        for (int d = 0; d < directionCount; ++d) {
            const auto neighbor = neighborSite[offset + d];
            if (d >= canonicalCount && edits.size() > 1 &&
                std::binary_search(edits.begin(), edits.end(), std::make_pair(neighbor, 0), bySite))
                continue;
            const auto key = CanonicalBondKey(site, d);
            const bool eligible = Eligible(label, siteSpecies[neighbor]);
            const bool listed = activeRow[key] != InvalidRow32;
            if (eligible && !listed) AddActiveKey(key);
            if (!eligible && listed) RemoveActiveKey(key);
        }
    }
    BondNumber = activeKeys.size();
    pendingAttempts = 0;
}

