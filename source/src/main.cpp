#include <cstdlib>
#include <fstream>
#include <sstream>
#include <vector>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>

#include "CalcClass.h"
#include "CaseCli.h"
#include "NanoKMCSession.h"
#include "NewmanBarkemaMethod.h"
#include "SystemClass.h"
#include "SystemKMCActiveFilteredBinaryNN.h"
#include "SystemKMCActiveFilteredGeneric.h"
#include "SystemKMCFccCountModel.h"
#include "SystemKMCFccPositionalLaw.h"
#include "WithBinaryDifferenceProbabilities.h"
#include "SystemKMCCoreModels.h"
#include "SystemKMCClassical.h"
#include "SystemKMCExactClassOptimized.h"
#include "SystemKMCPartialFilterOptimized.h"
#include "SystemKMCRateCategoryOptimized.h"

namespace {

constexpr const char* kSolverIds[] = {
    "KMCClassical",
    NewmanBarkemaId,
    GenericExchangeId,
    BinaryExchangeId,
    "KMCPartialFilterOptimized",
    "KMCRateCategoryOptimized",
    "KMCExactClassOptimized",
};

void PrintSupportedSolvers(std::ostream& out) {
    for (const char* id : kSolverIds) {
        out << "  " << id << '\n';
    }
}

struct ModelOptions {
    bool configuredTopology;
    bool masked;
    bool directEnergy;
    int speciesCount;
    std::string pairFile, countFile, positionalFile;
    std::optional<FccExchangeProbabilities> local;
    std::optional<FccExchangeProbabilities::DifferenceRow> reduced;
    ExchangeTableValues values;
    RegularLocalInputs regular;
};

bool UseBinaryVariation(const std::string& systemId, const std::string& variation,
                        const ModelOptions& options) {
    if (variation != "-1" && systemId != NewmanBarkemaId)
        CoreModelInputError("NewmanBarkemaVariation", "requires SystemID=KMCNewmanBarkema");
    if (!IsNewmanBarkemaMethod(systemId)) return false;
    if (systemId == GenericExchangeId || variation == "generic") return false;
    if (systemId == BinaryExchangeId || variation == "binary_nn") {
        if (options.speciesCount != 2) CoreModelInputError("BinaryNN", "requires NSpecies=2");
        return true;
    }
    if (variation != "-1" && variation != "auto")
        CoreModelInputError("NewmanBarkemaVariation", "expected auto, generic or binary_nn");
    // Cached counts apply to homogeneous binary nearest-neighbour laws. A full
    // positional or incident-energy law keeps its declared representation.
    return options.speciesCount == 2 && !options.regular.requested() && !options.directEnergy &&
           options.positionalFile == "-1" && (!options.local || options.reduced.has_value());
}

struct SelectedSystem {
    std::unique_ptr<SystemClass> system;
    std::string description;
};

SelectedSystem Selected(const char* method, const char* variation,
                        const char* evaluator, std::unique_ptr<SystemClass> system) {
    return {std::move(system), std::string("NanoKMC resolved: method=") + method +
                               " variation=" + variation + " evaluator=" + evaluator};
}

SelectedSystem CreateSystem(const std::string& systemId, const ModelOptions& options,
                            const std::string& requestedVariation) {
    const bool binary = UseBinaryVariation(systemId, requestedVariation, options);
    if (IsNewmanBarkemaMethod(systemId)) {
        const auto selected = [binary](const char* evaluator, auto system) {
            return Selected("newman_barkema", binary ? "binary_nn" : "generic", evaluator, std::move(system));
        };
        const char* label = binary ? BinaryExchangeId : GenericExchangeId;
        if (options.regular.requested())
            return selected("regular_local_law", std::make_unique<SystemKMCRegularLocalLaw>(binary, options.regular));
        if (options.positionalFile != "-1")
            return selected("fcc_ordered_positions", std::make_unique<SystemKMCFccPositionalLaw>(label, options.positionalFile, options.values));
        if (options.reduced) {
            if (binary)
                return selected("fcc_cached_binary_counts", std::make_unique<WithBinaryDifferenceProbabilities<SystemKMCBinaryThreshold>>(*options.reduced));
            return selected("fcc_binary_spectator_counts", std::make_unique<WithBinaryDifferenceProbabilities<SystemKMCActiveFilteredPairModel>>(*options.reduced));
        }
        if (options.local)
            return selected("fcc_union_counts", std::make_unique<SystemKMCUnionCountTable>(label, *options.local));
        if (options.directEnergy || (options.configuredTopology && !binary))
            return selected("incident_pair_energies", std::make_unique<SystemKMCRegularPairModel>(binary));
        if (options.configuredTopology)
            return selected("regular_cached_binary_counts", std::make_unique<SystemKMCRegularBinaryNN>());
        if (options.masked) {
            if (binary)
                return selected("fcc_masked_binary_counts", std::make_unique<WithConfiguredExchange<SystemKMCActiveFilteredBinaryNN>>());
            return selected("fcc_masked_pair_energies", std::make_unique<WithConfiguredExchange<SystemKMCActiveFilteredPairModel>>());
        }
        if (binary)
            return selected("fcc_cached_binary_counts", std::make_unique<SystemKMCBinaryThreshold>());
        if (options.countFile != "-1" || (options.pairFile != "-1" && options.speciesCount >= 3 &&
                                          options.speciesCount <= FccCountExchangeTable::MaxSpecies))
            return selected("fcc_species_count_table", std::make_unique<SystemKMCFccCountModel>(options.countFile, options.values));
        return selected(options.speciesCount == 2 ? "fcc_binary_spectator_counts" : "fcc_species_spectator_counts",
                        std::make_unique<SystemKMCActiveFilteredPairModel>());
    }

    if (systemId == "KMCClassical")
        return Selected("classical", "default", "classical", std::make_unique<SystemKMCClassical>());
    if (systemId == "KMCPartialFilterOptimized")
        return Selected("partial_filter", "default", "partial_filter", std::make_unique<SystemKMCPartialFilterOptimized>());
    if (systemId == "KMCRateCategoryOptimized")
        return Selected("rate_category", "default", "rate_category", std::make_unique<SystemKMCRateCategoryOptimized>());
    if (systemId == "KMCExactClassOptimized")
        return Selected("exact_class", "default", "exact_class", std::make_unique<SystemKMCExactClassOptimized>());

    std::cerr << "Unsupported SystemID: " << systemId << "\n"
              << "Supported SystemID values:\n";
    PrintSupportedSolvers(std::cerr);
    return {};
}

void PrintVersion() {
    std::cout << "NanoKMC " << NANOKMC_VERSION;
#ifdef NANOKMC_PAPER_BUILD_ENABLED
    std::cout << " (manuscript-benchmark compiler policy)";
#else
    std::cout << " (standard compiler policy)";
#endif
    std::cout << '\n';
}

void PrintWorkerInfo() {
#ifdef NANOKMC_COMPONENT_PROFILE
    constexpr bool profiling = true;
#else
    constexpr bool profiling = false;
#endif
#ifdef NANOKMC_PAPER_BUILD_ENABLED
    constexpr const char* policy = "paper";
#else
    constexpr const char* policy = "standard";
#endif
    std::cout << R"({"name":"NanoKMC","version":")" << NANOKMC_VERSION
              << R"(","public_case_protocol":1,"compiler_policy":")" << policy
              << R"(","case_bundle_sha256":")" << NANOKMC_CASE_BUNDLE_SHA256
              << R"(","profiling":)" << (profiling ? "true" : "false") << "}\n";
}

void PrintHelp() {
    PrintVersion();
    std::cout << "Usage: nanokmc case CASE --output FRESH_RESULT [--validate]\n"
              << "       nanokmc [run-directory]\n\n"
              << "Select a case folder or case.toml. Use --validate to initialize the model without advancing.\n"
                 "Read resolved.json for the effective inputs, worker and evaluator; run.json lists outputs.\n"
                 "Use the ordinary executable for production or the instrumented executable for profiling.\n\n"
              << "NanoKMC reads nanokmc.in and output/CalcData.csv from the "
                 "selected run directory (or the current directory when no "
                 "directory is supplied).\n\n"
              << "Options:\n"
              << "  -h, --help          Show this help text\n"
              << "  --version           Show the software version\n"
              << "  --worker-info       Show worker version, compiler policy and profiling capability as JSON\n"
              << "  --session DIR       Open an exact-attempt Generic or BinaryNN session\n"
              << "  --list-solvers      List supported SystemID values\n\n"
              << "Supported solvers:\n";
    PrintSupportedSolvers(std::cout);
    std::cout << "\nKMCRateCategoryOptimized: RateCategoryCount=1|2|4|8 "
                 "(default validated setting: 4).\n\n"
              << "Simulation / morphology EvalParam tokens:\n"
              << "  Benchmark\n"
              << "  ClusterDistribution\n"
              << "  AxialCompositionProfile\n"
              << "  CylindricalCompositionProfile\n"
              << "  SphericalCompositionProfile\n"
              << "  ProjectedCompositionXZ\n\n"
              << "State / visualization EvalParam tokens:\n"
              << "  Rasmol\n"
              << "  OnefileRasmol\n"
              << "  BlenderSimple\n"
              << "  WriteCSV\n\n"
              << "Profile axes: AxialCompositionProfileAxis=X|Y|Z and "
                 "CylindricalCompositionProfileAxis=X|Y|Z.\n";
}

bool CheckRunDirectory(const std::filesystem::path& directory) {
    namespace fs = std::filesystem;
    bool ok = true;
    if (!fs::is_regular_file(directory / "nanokmc.in")) {
        std::cerr << "Missing required input file: nanokmc.in\n";
        ok = false;
    }
    if (!fs::is_regular_file(directory / "output" / "CalcData.csv")) {
        std::cerr << "Missing required checkpoint file: output/CalcData.csv\n";
        ok = false;
    }
    return ok;
}

struct ScheduledTarget {
    long long mcs;
    bool scalar, frame, restart;
};

std::vector<ScheduledTarget> ReadObservationSchedule(CalcClass& calc, const std::string& filename,
                                                     bool canRestart) {
    std::ifstream input(calc.RunPath(filename));
    if (!input) throw std::runtime_error("Could not open observation schedule: " + filename);
    std::vector<ScheduledTarget> targets;
    std::string line;
    for (int i = 0; i < calc.RecordNumber; ++i) {
        if (!std::getline(input, line)) throw std::runtime_error("Observation schedule ended before CalcData.csv");
        std::istringstream fields(line);
        long long target;
        int scalar, frame, restart;
        std::string extra;
        if (!(fields >> target >> scalar >> frame >> restart) || (fields >> extra) ||
            target != calc.GetStepData(i)[0] || (i && target <= targets.back().mcs) ||
            scalar < 0 || scalar > 1 || frame < 0 || frame > 1 || restart < 0 || restart > 1)
            throw std::runtime_error("Invalid observation schedule row " + std::to_string(i + 1));
        if (restart && !canRestart)
            throw std::runtime_error("Scheduled restart requires an exact active-filtered simulation");
        if (i && calc.Recorded[i])
            throw std::runtime_error("Only the initial row of an observation schedule may reference a prior state");
        if (i == 0 && target > 0 && (!canRestart || !calc.Recorded[0]))
            throw std::runtime_error("Positive observation start requires a declared exact restart row");
        if (restart) RunDirectory::CheckCheckpointCoordinate(target);
        targets.push_back({target, scalar != 0, frame != 0, restart != 0});
    }
    if (std::getline(input, line) || input.bad())
        throw std::runtime_error("Observation schedule and CalcData.csv lengths differ");
    return targets;
}

void RunObservationSchedule(SystemClass& system, const std::vector<ScheduledTarget>& targets,
                            SystemKMCActiveFilteredBase* events) {
    std::ofstream frames;
    SystemClass::WorkCounts previous;
    int scalarRecord = 0;
    for (std::size_t i = 0; i < targets.size(); ++i) {
        const auto& target = targets[i];
        if (i) system.AdvanceTo(static_cast<unsigned long long>(target.mcs));
        if (events) NK_OUTPUT(system,target.mcs,"event_flush",events->FlushAcceptedEvents());
        if (target.frame) {
            if (!frames.is_open()) frames.open(system.RunPath("evaluation/occupations.u8"), std::ios::binary);
            if (!frames) throw std::runtime_error("Could not open requested occupation frames");
            NK_OUTPUT(system,target.mcs,"frame",system.WriteFrame(frames));
        }
        if (target.restart)
            NK_OUTPUT(system,target.mcs,"restart",system.SaveRestart(static_cast<unsigned long long>(target.mcs), static_cast<int>(i + 1)));
        if (target.scalar) {
            NK_OUTPUT(system,target.mcs,"scalar",system.ObserveScalars(target.mcs, previous, ++scalarRecord));
            previous = system.Work();
        }
    }
    if (frames.is_open()) {
        NK_OUTPUT(system,targets.back().mcs,"frame_close",frames.close());
        if (!frames) throw std::runtime_error("Could not finish writing requested occupation frames");
    }
    if (events) NK_OUTPUT(system,targets.back().mcs,"event_close",events->CloseAcceptedEvents());
}

}  // namespace

int main(int argc, char* argv[]) try {
    if (argc > 1 && std::string(argv[1]) == "case") return RunCaseCli(argc, argv);
    const bool session = argc > 1 && std::string(argv[1]) == "--session";
    const bool validate = argc > 1 && std::string(argv[1]) == "--validate-native";
    if (validate && argc != 3) {
        std::cerr << "--validate-native requires one prepared run directory.\n";
        return 2;
    }
    if (argc > (session || validate ? 3 : 2)) {
        std::cerr << "Too many arguments.\n";
        PrintHelp();
        return 2;
    }

    if (!session && argc == 2) {
        const std::string arg = argv[1];
        if (arg == "--help" || arg == "-h") {
            PrintHelp();
            return 0;
        }
        if (arg == "--worker-info") {
            PrintWorkerInfo();
            return 0;
        }
        if (arg == "--version") {
            PrintVersion();
            return 0;
        }
        if (arg == "--list-solvers") {
            PrintSupportedSolvers(std::cout);
            return 0;
        }
    }

    const auto directory = std::filesystem::absolute(
        (session || validate) && argc == 3 ? argv[2] : !session && argc == 2 ? argv[1] : ".");
    if (!std::filesystem::is_directory(directory)) {
        std::cerr << "Could not open run directory: " << directory << '\n';
        return 1;
    }
    if (!CheckRunDirectory(directory)) {
        std::cerr << "See docs/quickstart.md and docs/input-output.md for the required "
                     "run-directory layout.\n";
        return 2;
    }

    CalcClass calc;
    calc.SetRunDirectory(directory);
    calc.ReadSchedule();

    const auto option = [&calc](const char* key) { return calc.InputParam(key, "nanokmc.in"); };
    const bool newmanBarkema = IsNewmanBarkemaMethod(calc.SystemID);
    if (!newmanBarkema && option("CoreBoxCells") != "-1")
        CoreModelInputError("CoreBoxCells", "explicit cell repeats require an active-filtered solver");
    if (session && !newmanBarkema) {
        std::cerr << "Sessions require a Newman-Barkema active-filtered solver.\n";
        return 2;
    }
    if (session && (calc.GetStepData(0)[0] != 0 || option("AttemptClock") != "exact")) {
        std::cerr << "Sessions require a time-zero initial state and AttemptClock=exact.\n";
        return 2;
    }
    const auto topology = option("CoreTopology");
    auto localFile = option("LocalExchangeProbabilitiesFile");
    const auto deltaFile = option("ExchangeEnergyChangesFile");
    const auto layout = option("ExchangeTableLayout");
    ModelOptions options{topology != "-1" && topology != "FCC" && topology != "Packed",
                         option("ExchangeMaskFile") != "-1",
                         option("EdgePairEnergyFile") != "-1" || option("SiteEnergiesFile") != "-1",
                         calc.Str2Int(option("NSpecies")), option("PairEnergiesFile"),
                         option("CountExchangeProbabilitiesFile"), option("PositionalExchangeProbabilitiesFile"),
                         std::nullopt, std::nullopt, {}, {}};
    options.regular.shells = option("EnergyShellsFile");
    options.regular.stencil = option("LocalStencilFile");
    options.regular.probabilities = option("LocalPositionProbabilitiesFile");
    options.regular.mobility = option("LocalMobilityFile");
    if (layout == "local-positions") options.regular.energyChanges = deltaFile;
    const int lawFiles = (localFile != "-1") + (options.countFile != "-1") +
                         (options.positionalFile != "-1") + (deltaFile != "-1");
    if ((layout == "-1") != (deltaFile == "-1")) {
        std::cerr << "ExchangeEnergyChangesFile and ExchangeTableLayout must be supplied together.\n";
        return 2;
    }
    if (options.regular.requested()) {
        const auto& in = options.regular;
        const bool suppliedLaw = in.energyChanges != "-1" || in.probabilities != "-1";
        if (!newmanBarkema)
            CoreModelInputError("Regular local model", "requires an Active-Filtered solver");
        if (in.energyChanges != "-1" && in.probabilities != "-1")
            CoreModelInputError("Regular local model", "choose signed exchange energies or complete probabilities");
        if (localFile != "-1" || options.countFile != "-1" || options.positionalFile != "-1" ||
            (deltaFile != "-1" && layout != "local-positions"))
            CoreModelInputError("Regular local model", "native FCC table cannot also specify acceptance");
        if (suppliedLaw && (in.shells != "-1" || options.directEnergy || options.pairFile != "-1"))
            CoreModelInputError("Regular local model", "supplied local exchange table conflicts with explicit physical energy inputs");
        if (in.probabilities != "-1" && in.mobility != "-1")
            CoreModelInputError("Regular local model", "complete probabilities already include mobility");
        if ((suppliedLaw || in.mobility != "-1") != (in.stencil != "-1"))
            CoreModelInputError("Regular local model", "supply LocalStencilFile with a local table or mobility");
        if (in.energyChanges != "-1") {
            try {
                ExchangeTableValues::energies(ExchangeTableValues::runThermalEnergy(option("kT")));
            } catch (const std::invalid_argument& error) { CoreModelInputError("kT", error.what()); }
        }
    } else if (lawFiles) {
        if (lawFiles != 1 || options.configuredTopology || options.masked || options.directEnergy ||
            options.pairFile != "-1" ||
            !newmanBarkema) {
            std::cerr << "Provide one exchange probability file or energy-change table for an unmasked native FCC Active-Filtered run "
                         "without an explicit pair, edge or site energy file.\n";
            return 2;
        }
        if (deltaFile != "-1") {
            if (layout == "binary-counts") localFile = deltaFile;
            else if (layout == "species-counts") options.countFile = deltaFile;
            else if (layout == "positions") options.positionalFile = deltaFile;
            else {
                std::cerr << "ExchangeTableLayout must be binary-counts, species-counts or positions.\n";
                return 2;
            }
            try {
                const double kT = ExchangeTableValues::runThermalEnergy(option("kT"));
                options.values = ExchangeTableValues::energies(kT);
                std::cout << "Exchange energy changes: Metropolis thresholds at kT=" << kT << '\n';
            } catch (const std::invalid_argument& error) {
                CoreModelInputError("kT", error.what());
            }
        }
        if (options.countFile != "-1") {
            if (calc.SystemID == BinaryExchangeId || options.speciesCount < 3 ||
                options.speciesCount > FccCountExchangeTable::MaxSpecies) {
                std::cerr << "CountExchangeProbabilitiesFile requires Generic with 3-5 species.\n";
                return 2;
            }
        } else if (options.speciesCount != 2) {
            std::cerr << "LocalExchangeProbabilitiesFile and PositionalExchangeProbabilitiesFile require two species.\n";
            return 2;
        }
        if (localFile != "-1") {
            options.local = FccExchangeProbabilities::read(calc.RunPath(localFile).string(), options.values);
            options.reduced = options.local->reduceToDifference();
        }
    }
    if (topology != "Custom" && topology != "Packed" && option("CoreVectorsFile") != "-1") {
        std::cerr << "CoreVectorsFile requires CoreTopology=Custom or Packed.\n";
        return 2;
    }
    if ((options.configuredTopology || topology == "Packed" || options.masked || options.directEnergy || options.pairFile != "-1") &&
        !newmanBarkema) {
        std::cerr << "Core topology, exchange masks and model energy inputs (including PairEnergiesFile) require an Active-Filtered solver.\n";
        return 2;
    }
    const auto variation = option("NewmanBarkemaVariation");
    const auto scheduleFile = option("ObservationScheduleFile");
    const bool scheduled = scheduleFile != "-1";
    if (session && scheduled) throw std::runtime_error("A live session takes its schedule from advance requests");
    const auto targets = scheduled ? ReadObservationSchedule(calc, scheduleFile, newmanBarkema && option("AttemptClock") == "exact")
                                   : std::vector<ScheduledTarget>{};
    const auto eventMode = option("EventTracking");
    if (eventMode != "-1" && eventMode != "off" &&
        (eventMode != "accepted" || !newmanBarkema || !(scheduled || session)))
        throw std::runtime_error("Accepted EventTracking requires a scheduled or live active-filtered run");

    const bool directSession = session && option("InitialOccupationsFile") != "-1";
    const auto initializeAt = [&](int row, std::unique_ptr<SystemClass> previousRow = nullptr) {
        auto choice = CreateSystem(calc.SystemID, options, variation);
        if (choice.system) {
            choice.system->SetRunDirectory(directory);
            if (scheduled || directSession || validate) choice.system->SetScheduledObservations();
            choice.system->Init(calc.GetStepData(row), calc.ColumnParam, std::move(previousRow));
            choice.system->logging(choice.description);
        }
        return std::move(choice.system);
    };
    const auto profileMode = option("ProfileMode");
    if (profileMode != "-1" && profileMode != "off") {
#ifndef NANOKMC_COMPONENT_PROFILE
        throw std::runtime_error("Profiling requires a worker built with NANOKMC_COMPONENT_PROFILE=ON");
#else
        if (!scheduled || session) throw std::runtime_error("Profiling requires a scheduled batch run");
        if (profileMode != "summary" && profileMode != "detailed") throw std::runtime_error("Invalid ProfileMode");
#endif
    }
    // Both destinations already have an exclusive creation contract.
    if (!validate && profileMode != "-1" && profileMode != "off" &&
        std::filesystem::exists(std::filesystem::symlink_status(calc.RunPath("evaluation/profile"))))
        throw std::runtime_error("Profile output directory already exists: " + calc.RunPath("evaluation/profile").string());
    if (session && eventMode == "accepted" &&
        std::filesystem::exists(std::filesystem::symlink_status(calc.RunPath("evaluation/accepted_events.csv"))))
        throw std::runtime_error("Accepted-event destination already exists: " + calc.RunPath("evaluation/accepted_events.csv").string());
    calc.PrepareCheckpointInputs();
    auto system = initializeAt(0);
    if (!system) return 2;
#ifdef NANOKMC_COMPONENT_PROFILE
    if (profileMode != "-1" && profileMode != "off") {
        const auto text = option("ProfileSeed");
        std::uint32_t seed = 24681357;
        if (text != "-1") {
            std::size_t pos = 0;
            const auto parsed = std::stoull(text, &pos);
            if (text.empty() || text[0]=='-' || pos!=text.size() || parsed>std::numeric_limits<std::uint32_t>::max())
                throw std::runtime_error("ProfileSeed must be an unsigned 32-bit integer");
            seed=static_cast<std::uint32_t>(parsed);
        }
        if (validate) system->ValidateProfileTrial(profileMode == "detailed" ? nkprofile::Mode::Detailed : nkprofile::Mode::Summary);
        else {
            calc.PreserveEvaluation();
            system->ConfigureProfile(profileMode,seed);
        }
    }
#endif
    if (validate) return 0;
    if (!session && (profileMode == "-1" || profileMode == "off")) calc.PreserveEvaluation();
    SystemKMCActiveFilteredBase* events = nullptr;
    if (eventMode == "accepted") {
        events = static_cast<SystemKMCActiveFilteredBase*>(system.get());
        events->EnableAcceptedEvents();
    }
    if (scheduled) {
        RunObservationSchedule(*system, targets, events);
        return 0;
    }
    if (session) return RunNanoKMCSession(static_cast<SystemKMCActiveFilteredBase&>(*system));

    for (int i = 0; i < calc.RecordNumber; ++i) {
        if (calc.Recorded[i] == 0) {
            calc.CalcData[i][2] = i;
            if (i > 0 && calc.Recorded[i - 1] == 1) {
                system = initializeAt(i - 1, std::move(system));
            }
            system->RunMC(calc.GetStepData(i));
        } else if (i > 0) {
            system = initializeAt(i, std::move(system));
        }
        calc.AddCalcData(system->GetStepData(), i);
        system->RunEval(calc.GetStepData(i));
    }

    calc.PrepareCalcData();
    system->Zip();
    system.reset();
    calc.PublishCalcData();
    return 0;
} catch (const std::exception& error) {
    std::cerr << "NanoKMC: " << error.what() << '\n';
    return 2;
}
