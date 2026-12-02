#include "SystemKMCActiveFilteredBase.h"
#include "NewmanBarkemaMethod.h"
#include "NanoKMCError.h"

#include <filesystem>
#include <stdexcept>
#include <system_error>

namespace {
[[noreturn]] void ClockError(const std::string& detail) {
    throw NanoKMCError("Exact attempt clock: " + detail);
}

std::uint64_t HashBytes(std::uint64_t hash, const void* bytes, std::size_t length) {
    const auto* data = static_cast<const unsigned char*>(bytes);
    for (std::size_t i = 0; i < length; ++i) {
        hash ^= data[i];
        hash *= 1099511628211ULL;
    }
    return hash;
}

template<class T>
void WriteVector(std::ostream& stream, const std::vector<T>& values) {
    if (!values.empty())
        stream.write(reinterpret_cast<const char*>(values.data()), values.size() * sizeof(T));
}

template<class T>
void ReadVector(std::istream& stream, std::vector<T>& values) {
    if (!values.empty())
        stream.read(reinterpret_cast<char*>(values.data()), values.size() * sizeof(T));
    if (!stream) ClockError("truncated checkpoint vector.");
}
}

void SystemKMCActiveFilteredBase::ConfigureAttemptClock(const std::string& mode) {
    if (mode == "exact") {
        pendingAttempts = 0;
        logging("AttemptClock=exact: uniform exchange opportunities, geometric waiting in integer trials.");
    } else if (mode != "mean" && mode != "-1") {
        ClockError("AttemptClock must be mean or exact.");
    }
}

template<nkprofile::Mode M>
void SystemKMCActiveFilteredBase::AdvanceOriginalAttempts(std::uint64_t count, std::uint64_t endAttempt,
                                                          ProfileTrial boundTrial) {
    const auto opportunities = static_cast<std::uint64_t>(TotalAtoms) * canonicalCount;
    NK_COUNT_POLICY(M, original_trials, count);
    while (count && BondNumber) {
        if (!pendingAttempts) {
            if (BondNumber == opportunities) {
                pendingAttempts = 1;
            } else {
                const double q = static_cast<double>(BondNumber) / opportunities;
                const double failures = std::log1p(-RandomUnit<M>()) / std::log1p(-q);
                pendingAttempts = 1 + static_cast<std::uint64_t>(failures);
            }
        }
        if (pendingAttempts > count) {
            pendingAttempts -= count;
            break;
        }
        count -= pendingAttempts;
        pendingAttempts = 0;
        if (acceptedEvents) exactEventAttempt = endAttempt - count;
        Trial<M>(boundTrial);
        NK_PHASE_POLICY(M, Other);
        ++NJumps;
    }
}

void SystemKMCActiveFilteredBase::SessionAdvanceTo(std::uint64_t target) {
    if (pendingAttempts == MeanClock)
        throw std::invalid_argument("An exchange session requires AttemptClock=exact.");
    if (target < sessionAttempt)
        throw std::invalid_argument("The requested attempt precedes the session clock.");
    const auto sites = static_cast<std::uint64_t>(TotalAtoms);
    if (!sites || StepCount != sessionAttempt / sites)
        throw std::logic_error("A new session must start at zero MCS.");
    AdvanceOriginalAttempts<nkprofile::Mode::Off>(target - sessionAttempt, target, nullptr);
    sessionAttempt = target;
    StepCount = target / sites;
    MCStepAccount = static_cast<double>(target % sites) / static_cast<double>(sites);
}

std::uint64_t SystemKMCActiveFilteredBase::SessionAttempt() const {
    return sessionAttempt;
}

template<nkprofile::Mode M>
void SystemKMCActiveFilteredBase::AdvanceExactClockPolicy(unsigned long long targetMCS, ProfileTrial boundTrial) {
    if (pendingAttempts == MeanClock) return;
    const std::uint64_t sites = static_cast<std::uint64_t>(TotalAtoms);
    if (targetMCS > std::numeric_limits<unsigned long>::max() ||
        targetMCS > std::numeric_limits<std::uint64_t>::max() / sites)
        ClockError("checkpoint exceeds the supported lattice filename or integer attempt range.");
    while (StepCount < targetMCS) {
        if (BondNumber == 0) {
            NK_COUNT_POLICY(M, original_trials, (targetMCS - StepCount) * sites);
            StepCount = targetMCS;
            NK_PROGRESS_POLICY(M);
            break;
        }
        AdvanceOriginalAttempts<M>(sites, (StepCount + 1) * sites, boundTrial);
        ++StepCount;
        EvalStep();  // A terminal trial at this boundary has already happened.
        NK_PROGRESS_POLICY(M);
    }
    MCStepAccount = 0.0;
}

void SystemKMCActiveFilteredBase::AdvanceExactClock(unsigned long long targetMCS) {
    AdvanceExactClockPolicy<nkprofile::Mode::Off>(targetMCS, nullptr);
}

#ifdef NANOKMC_COMPONENT_PROFILE
void SystemKMCActiveFilteredBase::AdvanceExactClockSummary(unsigned long long targetMCS, ProfileTrial boundTrial) {
    AdvanceExactClockPolicy<nkprofile::Mode::Summary>(targetMCS, boundTrial);
}

void SystemKMCActiveFilteredBase::AdvanceExactClockDetailed(unsigned long long targetMCS, ProfileTrial boundTrial) {
    AdvanceExactClockPolicy<nkprofile::Mode::Detailed>(targetMCS, boundTrial);
}
#endif

std::uint64_t SystemKMCActiveFilteredBase::AttemptCheckpointFingerprint() const {
    return HashBytes(clockModelFingerprint, siteSpecies.data(), siteSpecies.size());
}

void SystemKMCActiveFilteredBase::InitializeAttemptCheckpoint() {
    const int geometry[] = {lx1, ly1, lz1, NSpecies, directionCount};
    clockModelFingerprint = HashBytes(14695981039346656037ULL, geometry, sizeof geometry);
    clockModelFingerprint = HashBytes(clockModelFingerprint, neighborSite.data(),
                                     neighborSite.size() * sizeof(neighborSite.front()));
    clockModelFingerprint = HashBytes(clockModelFingerprint, exchangeMask.data(), exchangeMask.size());
    clockModelFingerprint = HashBytes(clockModelFingerprint, &kT, sizeof kT);
    clockModelFingerprint = HashBytes(clockModelFingerprint, &Ea, sizeof Ea);
    for (const char* key : {"SystemID", "ExchangeTableLayout"}) {
        const auto value = InputParam(key, "nanokmc.in");
        clockModelFingerprint = HashBytes(clockModelFingerprint, value.data(), value.size());
    }
    // Legacy IDs already identify their variation. Preserve their frozen fingerprints.
    if (InputParam("SystemID", "nanokmc.in") == NewmanBarkemaId) {
        auto variation = InputParam("NewmanBarkemaVariation", "nanokmc.in");
        if (variation == "-1") variation = "auto";
        clockModelFingerprint = HashBytes(clockModelFingerprint, variation.data(), variation.size());
    }
    // These data are owned by the energy evaluator. Binding the checkpoint
    // to the supplied files catches changes between two restart processes.
    for (const char* key : {"PairEnergiesFile", "EdgePairEnergyFile", "SiteEnergiesFile",
                            "LocalExchangeProbabilitiesFile", "PositionalExchangeProbabilitiesFile",
                            "CountExchangeProbabilitiesFile", "ExchangeEnergyChangesFile",
                            "EnergyShellsFile", "LocalStencilFile", "LocalPositionProbabilitiesFile",
                            "LocalMobilityFile"}) {
        const auto name = InputParam(key, "nanokmc.in");
        if (name == "-1") continue;
        clockModelFingerprint = HashBytes(clockModelFingerprint, key, std::strlen(key));
        std::ifstream model(RunPath(name), std::ios::binary);
        if (!model) ClockError("cannot fingerprint model input " + name);
        char buffer[8192];
        while (model.read(buffer, sizeof buffer) || model.gcount())
            clockModelFingerprint = HashBytes(clockModelFingerprint, buffer, model.gcount());
        if (model.bad()) ClockError("cannot read model input " + name);
    }
    std::string filename = "output/bit/" + GetBitfileName(StepCount) + ".attempt";
    // An explicit raw initial occupation defines a fresh draw stream at zero.
    // A sidecar from a previous run in the same directory cannot override it.
    if (scheduledObservations && StepCount == 0 && InputParam("InitialOccupationsFile", "nanokmc.in") != "-1")
        return;
    const bool loading = StepData[1] != 0 || StepData[2] > 0;
    if (!loading || !std::filesystem::exists(RunPath(filename))) {
        if (StepCount != 0) ClockError("a positive-time restart needs " + filename);
        // A legacy lattice at zero MCS is a valid initial occupation.
        if (!scheduledObservations) SaveAttemptCheckpoint();
        return;
    }

    std::ifstream input(RunPath(filename), std::ios::binary);
    std::string header;
    std::getline(input, header);
    if (header != "NanoKMC exact attempts 1") ClockError("unrecognized checkpoint " + filename);
    // Formatted extraction into unsigned integers also accepts negative text.
    const auto readUnsigned = [&]() {
        std::string token;
        if (!(input >> token)) ClockError("missing unsigned checkpoint field in " + filename);
        return Str2UInt64(token);
    };
    const auto step = readUnsigned(), seed = readUnsigned(), fingerprint = readUnsigned();
    const auto activeCount = readUnsigned(), particleCount = readUnsigned(), savedWait = readUnsigned();
    if (step != StepCount || randomStream.seed != seed || fingerprint != AttemptCheckpointFingerprint()
        || activeCount != activeKeys.size() || particleCount != particleAtSite.size()
        || savedWait == MeanClock || (!BondNumber && savedWait))
        ClockError("checkpoint does not match lattice, active graph, model inputs, seed or tracking mode.");
    // Install the saved draw position only after validating this run's complete sidecar.
    std::mt19937_64 restoredEngine;
    WorkCounts counts;
    double elapsed;
    counts.selected = readUnsigned();
    if (!(input >> counts.accepted >> counts.probabilities >> counts.inactive >> counts.updates >> elapsed))
        ClockError("invalid work counters or elapsed time in " + filename);
    // A filtered proposal evaluates once, has no inactive rejection and
    // updates the active table once per accepted exchange. These relations
    // apply to both the legacy interval and the scheduled cumulative counters.
    const auto sites = static_cast<std::uint64_t>(TotalAtoms);
    if (counts.accepted < 0 || counts.probabilities < 0 || counts.inactive != 0
        || counts.updates != counts.accepted || static_cast<std::uint64_t>(counts.accepted) > counts.selected
        || static_cast<std::uint64_t>(counts.probabilities) != counts.selected
        || !sites || step > std::numeric_limits<std::uint64_t>::max() / sites || counts.selected > step * sites
        || !std::isfinite(elapsed) || elapsed < 0.0)
        ClockError("inconsistent filtered work counters or elapsed time in " + filename);
    if (!(input >> restoredEngine) || input.get() != '\n')
        ClockError("invalid counters or random engine in " + filename);

    std::vector<std::uint32_t> restored(activeKeys.size());
    ReadVector(input, restored);
    // Consume every originally eligible key once. The removed row sentinel
    // detects duplicates as well as keys absent from this occupation.
    for (auto key : restored) {
        if (key >= activeRow.size() || activeRow[key] == InvalidRow32)
            ClockError("invalid or duplicate active key in " + filename);
        activeRow[key] = InvalidRow32;
    }
    // The draw addresses a row. Restore the saved sequence before deriving its inverse.
    activeKeys.swap(restored);
    for (std::uint32_t row = 0; row < activeKeys.size(); ++row) activeRow[activeKeys[row]] = row;
    if (trackParticleIdentity) {
        ReadVector(input, particleAtSite);
        std::vector<bool> seen(particleAtSite.size());
        for (auto particle : particleAtSite) {
            if (particle >= seen.size() || seen[particle]) ClockError("invalid particle order in " + filename);
            seen[particle] = true;
        }
        FinishEvolutionInterval();
    }
    if (input.peek() != std::istream::traits_type::eof()) ClockError("unexpected trailing checkpoint data.");
    if (input.bad()) ClockError("could not finish reading " + filename);
    NJumps = counts.selected;
    NAccepted = counts.accepted;
    BenchmarkProbabilityEvaluationCount = counts.probabilities;
    BenchmarkInactiveRejectedCount = counts.inactive;
    BenchmarkActiveTableUpdateCount = counts.updates;
    EvolutionWallSecondsCumulative = elapsed;
    randomStream.engine = restoredEngine;
    pendingAttempts = savedWait;
    logging("Restored exact attempt clock and active-list order from " + filename);
}

void SystemKMCActiveFilteredBase::SaveAttemptCheckpoint() {
    if (pendingAttempts == MeanClock) return;
    const auto filename = "output/bit/" + GetBitfileName(StepCount) + ".attempt";
    const auto temporary = filename + ".tmp";
    std::ofstream output(RunPath(temporary), std::ios::binary | std::ios::trunc);
    output << "NanoKMC exact attempts 1\n" << StepCount << ' ' << *randomStream.seed << ' '
           << AttemptCheckpointFingerprint() << ' ' << activeKeys.size() << ' ' << particleAtSite.size()
           << ' ' << pendingAttempts << '\n' << NJumps << ' ' << NAccepted << ' '
           << BenchmarkProbabilityEvaluationCount << ' ' << BenchmarkInactiveRejectedCount << ' '
           << BenchmarkActiveTableUpdateCount << ' ' << std::setprecision(17)
           << EvolutionWallSecondsCumulative << '\n' << randomStream.engine << '\n';
    WriteVector(output, activeKeys);
    WriteVector(output, particleAtSite);
    output.close();
    if (!output) ClockError("could not write " + temporary);
    std::error_code error;
    std::filesystem::rename(RunPath(temporary), RunPath(filename), error);
    if (error) ClockError("could not publish " + filename + ": " + error.message());
}

void SystemKMCActiveFilteredBase::Zip() {
    if (pendingAttempts == MeanClock) {
        SystemClass::Zip();
        return;
    }
    // Publish the lattice snapshots and their continuations in one archive
    // transaction. If compression fails, the last archive and loose files
    // remain available for recovery.
    if (!RunArchive("zip -0 -q output/bit/data.zip output/bit/[0-9]*.zip output/bit/*.attempt"))
        ClockError("could not consolidate lattice and exact continuation files in output/bit/data.zip.");
}
