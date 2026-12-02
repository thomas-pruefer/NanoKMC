#include "CalcClass.h"
#include "LegacyNumber.h"
#include "NanoKMCError.h"
#include <filesystem>
#include <charconv>
#include <regex>
#include <sstream>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
#ifdef _WIN32
#include <windows.h>
#endif

namespace {
bool LinkedOutputPath(const std::filesystem::path& path) {
#ifdef _WIN32
    // A Windows junction can appear to std::filesystem as an ordinary directory.
    const auto attributes = GetFileAttributesW(path.c_str());
    if (attributes != INVALID_FILE_ATTRIBUTES)
        return (attributes & FILE_ATTRIBUTE_REPARSE_POINT) != 0;
    const auto error = GetLastError();
    if (error == ERROR_FILE_NOT_FOUND || error == ERROR_PATH_NOT_FOUND) return false;
    throw std::filesystem::filesystem_error("Could not inspect evaluation path", path,
                                            std::error_code(error, std::system_category()));
#else
    return std::filesystem::is_symlink(std::filesystem::symlink_status(path));
#endif
}
} // namespace


CalcClass::CalcClass() {

}

CalcClass::~CalcClass() {
    if (CalcData != nullptr) {
        for (int i = 0; i < RecordNumber; ++i) {
            delete[] CalcData[i];
        }
        delete[] CalcData;
    }
    delete[] Recorded;
}

double CalcClass::Str2Double (const std::string &str) {
    return legacy_number::real(str);
}

int CalcClass::Str2Int (const std::string &str) {
    return legacy_number::integer(str);
}

void CalcClass::Init(bool preservePriorEvaluation) {
    ReadSchedule();
    PrepareCheckpointInputs();
    if (preservePriorEvaluation) PreserveEvaluation();
}

void CalcClass::ReadSchedule() {
    if (CalcData) throw std::logic_error("Schedule instance was already initialized; construct a new instance.");
    LockRunDirectory();
    const bool namedRows = InputParam("ObservationScheduleFile", "nanokmc.in") == "-1";
    NSpecies = Str2Int(InputParam("NSpecies", "nanokmc.in"));
    if (NSpecies < 2 || NSpecies > 16) {
        throw NanoKMCError("NSpecies must be between 2 and 16 for the packed lattice.");
    }
    ColumnParam = 5 + NSpecies;

    // Blank lines are ignored deliberately. Each nonblank row is one checkpoint
    // record; accepting an empty row as an all-zero record can silently create an
    // unintended extra checkpoint.
    std::ifstream input(RunPath("output/CalcData.csv"));
    if (!input) {
        throw NanoKMCError("Could not open output/CalcData.csv");
    }
    std::vector<std::string> rows;
    std::string line;
    while (std::getline(input, line)) {
        if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
        rows.push_back(line);
    }
    if (input.bad()) throw NanoKMCError("Could not read output/CalcData.csv");
    input.close();

    RecordNumber = static_cast<int>(rows.size());
    if (RecordNumber == 0) {
        throw NanoKMCError("output/CalcData.csv contains no checkpoint records");
    }

    CalcData = new long long *[RecordNumber]();
    for (int j = 0; j < RecordNumber; ++j) {
        CalcData[j] = new long long[ColumnParam]();
    }

    Recorded = new long long[RecordNumber]();
    RecordCount = RecordNumber;

    for (int j = 0; j < RecordNumber; ++j) {
        std::stringstream row(rows[j]);
        std::string field;
        int column = 0;
        while (std::getline(row, field, ';') && column < ColumnParam) {
            const std::size_t first = field.find_first_not_of(" \t\r\n");
            const std::size_t last = field.find_last_not_of(" \t\r\n");
            if (first == std::string::npos) {
                field = "0";
            } else {
                field = field.substr(first, last - first + 1);
            }
            try {
                std::size_t parsed = 0;
                const long long value = std::stoll(field, &parsed, 10);
                if (parsed != field.size()) throw std::invalid_argument("trailing characters");
                CalcData[j][column++] = value;
            } catch (const std::exception&) {
                throw NanoKMCError("Invalid integer in output/CalcData.csv row " + std::to_string(j + 1)
                        + ", column " + std::to_string(column + 1) + ": " + field);
            }
        }
        if (column < ColumnParam) {
            throw NanoKMCError("output/CalcData.csv row " + std::to_string(j + 1) + " has " +
                    std::to_string(column) + " fields; expected at least " + std::to_string(ColumnParam));
        }
        if (CalcData[j][0] < 0) {
            throw NanoKMCError("output/CalcData.csv row " + std::to_string(j + 1) +
                    " has a negative requested MCS checkpoint");
        }
        if (namedRows || CalcData[j][1] != 0 || CalcData[j][2] > 0)
            CheckCheckpointCoordinate(CalcData[j][0]);
        if (j > 0 && CalcData[j][0] < CalcData[j - 1][0]) {
            throw NanoKMCError("output/CalcData.csv checkpoints must be nondecreasing; row " +
                    std::to_string(j + 1) + " is smaller than the previous row");
        }

        if (CalcData[j][2] == 0 && RecordNumber == RecordCount) {
            RecordCount = j;
        }
        // A completed checkpoint can have zero eligible exchanges.
        if (CalcData[j][1] != 0 || CalcData[j][2] > 0) {
            Recorded[j] = 1;
        }
    }

    SystemID = InputParam("SystemID", "nanokmc.in");
}

void CalcClass::PrepareCheckpointInputs() {
    if (LinkedOutputPath(RunPath("evaluation")))
        throw NanoKMCError("Refusing linked evaluation directory");
    std::filesystem::create_directories(RunPath("evaluation"));
    std::filesystem::create_directories(RunPath("output/bit"));
    if (std::filesystem::exists(RunPath("output/bit/data.zip")) &&
        !RunArchive("unzip -o -q output/bit/data.zip"))
        throw NanoKMCError("Could not extract checkpoint archive output/bit/data.zip");
}

void CalcClass::PreserveEvaluation() const {
    namespace fs = std::filesystem;
    const auto base = RunPath("evaluation");
    // Match only worker product paths. Leave other files, including notes in
    // product directories, in place. Never follow links to another tree.
#ifdef _WIN32
    constexpr auto matchFlags = std::regex_constants::ECMAScript | std::regex_constants::icase;
#else
    constexpr auto matchFlags = std::regex_constants::ECMAScript;
#endif
    static const std::regex products(
        R"((Benchmark\.csv|eval\.sce(\.tmp)?|occupations\.u8|accepted_events\.csv|(clusters|clusterbonds|surfaceatoms)_S([0-9]|1[0-5])\.csv|CSV/[0-9]{8,}\.csv|Rasmol/[0-9]{8,}(_S([0-9]|1[0-5])\.xyz|\.rsm)|(OnefileRasmol|BlenderSimple)/[0-9]{8,}\.(rsm|xyz)|(AxialCompositionProfile|CylindricalCompositionProfile)/axis_[XYZ]\.csv|SphericalCompositionProfile/profile\.csv|ProjectedCompositionXZ/projection\.csv))",
        matchFlags);
    static const std::regex directories(
        "CSV|Rasmol|OnefileRasmol|BlenderSimple|AxialCompositionProfile|CylindricalCompositionProfile|SphericalCompositionProfile|ProjectedCompositionXZ",
        matchFlags);
    std::vector<fs::path> previous;
    for (fs::recursive_directory_iterator it(base), end; it != end; ++it) {
        const auto relative = it->path().lexically_relative(base);
        const auto status = it->symlink_status();
        const bool productDirectory = it.depth() == 0 && std::regex_match(relative.generic_u8string(), directories);
        if (!productDirectory) it.disable_recursion_pending();
        bool product = std::regex_match(relative.generic_u8string(), products);
        const auto name = relative.filename().u8string();
        if (product && name.front() >= '0' && name.front() <= '9') {
            const auto digits = name.find_first_not_of("0123456789");
            unsigned long coordinate;
            const auto parsed = std::from_chars(name.data(), name.data() + digits, coordinate);
            product = parsed.ec == std::errc{} && (digits == 8 || name.front() != '0');
        }
        if ((productDirectory || product) && LinkedOutputPath(it->path()))
            throw NanoKMCError("Refusing linked evaluation product: " + it->path().string());
        if (product && fs::is_regular_file(status)) previous.push_back(relative);
    }
    if (previous.empty()) return;
    fs::path backup;
    for (unsigned int n = 1;; ++n) {
        backup = RunPath("evaluation.previous-" + std::to_string(n));
        if (fs::exists(fs::symlink_status(backup))) continue;
        if (fs::create_directory(backup)) break;
    }
    std::cout << "Preserving previous evaluation products in " << backup << '\n';
    std::size_t moved = 0;
    try {
        for (const auto& relative : previous) {
            fs::create_directories((backup / relative).parent_path());
            fs::rename(base / relative, backup / relative);
            ++moved;
        }
    } catch (...) {
        while (moved > 0) {
            const auto& relative = previous[--moved];
            std::error_code error;
            fs::rename(backup / relative, base / relative, error);
            if (error)
                std::cerr << "Previous evaluation product retained at " << (backup / relative) << '\n';
        }
        throw;
    }
}

void CalcClass::AddCalcData(long long* SystemData, int i) {
    for (int j=0; j<ColumnParam; j++) {
        CalcData[i][j]=SystemData[j];
    }
}

void CalcClass::PrepareCalcData() {
    int j, i;
    std::string str, str2, index;
    std::ofstream schedule(RunPath("output/CalcData.csv.tmp"));
    if (!schedule) throw NanoKMCError("Could not open output/CalcData.csv.tmp for writing");
    for (i=0; i<RecordNumber; i++) {
        for (j=0; j<ColumnParam; j++) {
            schedule << CalcData[i][j] << ";";
        }
        schedule << '\n';
    }
    schedule.close();
    if (!schedule) throw NanoKMCError("Could not finish writing output/CalcData.csv.tmp");

    // write index parameter settings
    std::ofstream evalfile(RunPath("evaluation/eval.sce.tmp"));
    if (!evalfile) throw NanoKMCError("Could not open evaluation/eval.sce.tmp for writing");
    index=InputParam("Index", "nanokmc.in");
    while (index.find("_") != std::string::npos) {
        j=index.find("_");
        str=index.substr(0,j);
        index=index.substr(j+1,index.size());
        if (str.substr(0,3)=="Int") {
            str=str.substr(3,str.size());
            if (str.substr(0,3)=="Sys") {
                str2=str.substr(3,str.size());
            } else {
                str2=str.substr(4,str.size());
            }
            str2=InputParam(str2, "nanokmc.in");
            evalfile << "setIntMeta(\"" << str << "\"," << str2 << ");" << std::endl;
        }
    }
    if (index.substr(0,3)=="Int") {
        index=index.substr(3,index.size());
        if (index.substr(0,3)=="Sys") {
            str2=index.substr(3,index.size());
        } else {
            str2=index.substr(4,index.size());
        }
        str2=InputParam(str2, "nanokmc.in");
        evalfile << "setIntMeta(\"" << index << "\"," << str2 << ");" << std::endl;
    }
    str2=InputParam("Fluence", "nanokmc.in");
    evalfile << "setIntMeta(\"" << "SysFluence" << "\"," << str2 << ");" << std::endl;
    str2=InputParam("Seed", "nanokmc.in");
    evalfile << "setIntMeta(\"" << "CalcSeed" << "\"," << str2 << ");" << std::endl;
    evalfile.close();
    if (!evalfile) throw NanoKMCError("Could not finish writing evaluation/eval.sce.tmp");
}

void CalcClass::PublishCalcData() {
    // A completed schedule may refer only to archives that have been published.
    // Replace each destination directly; deleting it first loses the prior run
    // when a write or rename fails.
    std::filesystem::rename(RunPath("evaluation/eval.sce.tmp"), RunPath("evaluation/eval.sce"));
    std::filesystem::rename(RunPath("output/CalcData.csv.tmp"), RunPath("output/CalcData.csv"));
}

long long* CalcClass::GetStepData(int i) {

    return CalcData[i];

}
