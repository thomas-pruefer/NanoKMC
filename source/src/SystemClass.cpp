#include "SystemClass.h"
#include "LegacyNumber.h"
#include "ExchangeTableValues.h"
#include "CoreModelPolicies.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <cstdlib>
#include <filesystem>
#include <system_error>
#include <utility>

void SystemClass::InitializeRandom(std::uint64_t seed) {
    if (randomStream.seed != seed) {
        randomStream.engine.seed(seed);
        randomStream.seed = seed;
    }
}

template<nkprofile::Mode M>
std::uint64_t SystemClass::RandomIndex(std::uint64_t upperExclusive) {
    if (upperExclusive <= 1) return 0;

    // The rejection threshold (2^64 modulo the bound) is smaller than the
    // bound itself. Most draws are already above it and need no threshold.
    NK_COUNT_POLICY(M, rng_words, 1);
    std::uint64_t value = randomStream.engine();
    if (value < upperExclusive) {
        const std::uint64_t threshold = (0ULL - upperExclusive) % upperExclusive;
        while (value < threshold) {
            NK_COUNT_POLICY(M, rng_words, 1);
            value = randomStream.engine();
        }
    }
    return value % upperExclusive;
}

template<nkprofile::Mode M>
double SystemClass::RandomUnit() {
    // 53 random bits fill the precision of an IEEE-754 double and guarantee
    // 0 <= u < 1.  This is used for distribution functions that need one
    // shared uniform variate across several cumulative species thresholds.
    NK_COUNT_POLICY(M, rng_words, 1);
    return static_cast<double>(randomStream.engine() >> 11) * (1.0 / 9007199254740992.0);
}

template<nkprofile::Mode M>
bool SystemClass::RandomAccept(double probability) {
    if (probability >= 1.0) return true;
    if (probability <= 0.0) return false;

    // The probability is already a double from the scientific model. Scaling
    // by exactly 2^64 maps that binary probability to the corresponding number
    // of accepted 64-bit RNG outcomes.  This is an integer-threshold Metropolis
    // test: one raw RNG call and one integer comparison in the hot path.
    const double scaled = probability * 18446744073709551616.0; // 2^64
    const unsigned long long threshold = static_cast<unsigned long long>(scaled);
    if (threshold == 0) return false;
    NK_COUNT_POLICY(M, rng_words, 1);
    return randomStream.engine() < threshold;
}

template std::uint64_t SystemClass::RandomIndex<nkprofile::Mode::Off>(std::uint64_t);
template double SystemClass::RandomUnit<nkprofile::Mode::Off>();
template bool SystemClass::RandomAccept<nkprofile::Mode::Off>(double);
#ifdef NANOKMC_COMPONENT_PROFILE
template std::uint64_t SystemClass::RandomIndex<nkprofile::Mode::Summary>(std::uint64_t);
template double SystemClass::RandomUnit<nkprofile::Mode::Summary>();
template bool SystemClass::RandomAccept<nkprofile::Mode::Summary>(double);
template std::uint64_t SystemClass::RandomIndex<nkprofile::Mode::Detailed>(std::uint64_t);
template double SystemClass::RandomUnit<nkprofile::Mode::Detailed>();
template bool SystemClass::RandomAccept<nkprofile::Mode::Detailed>(double);
#endif

SystemClass::SystemClass() = default;

SystemClass::~SystemClass() {
    delete[] xpr;
    delete[] ypr;
    delete[] zpr;
    delete[] npr;
    delete[] StepData;
    delete[] AtomNumber;

    if (git) {
        for (int i = 0; i < cubx; ++i) {
            if (git[i]) {
                for (int j = 0; j < cuby; ++j) delete[] git[i][j];
                delete[] git[i];
            }
        }
        delete[] git;
    }

    if (xyzpointer) {
        for (int i = 0; i < lx1; ++i) {
            if (xyzpointer[i]) {
                for (int j = 0; j < ly1; ++j) delete[] xyzpointer[i][j];
                delete[] xyzpointer[i];
            }
        }
        delete[] xyzpointer;
    }
    delete[] SpeciesName;
    delete[] SpeciesColor;
    delete[] RasmolSpeciesPlot;

}

void SystemClass::Init(long long* SystemInit, int ColumnParam,
                       std::unique_ptr<SystemClass> previousRow) {
    if (StepData) throw std::logic_error("System instance was already initialized; construct a new instance.");
    if (SystemInit[1] > 0 || SystemInit[2] > 0) CheckCheckpointCoordinate(SystemInit[0]);
    LockRunDirectory();
    if (previousRow) {
        randomStream = std::move(previousRow->randomStream);
        previousRow.reset(); // Close the preceding row's files before loading this row.
    }
    int i, j, k, s;
    std::string txt;

    time1=0;
    tstart = clock();
    // Initialize system
    StepCount=SystemInit[0];
    BondNumber=SystemInit[1];
    RecordCount=SystemInit[2];
    StepData=new long long[ColumnParam];
    for (i=0; i<ColumnParam; i++) {
        StepData[i]=SystemInit[i];
    }

    // Open logfile
    Logfile.open(RunPath("log.dat"), std::ios::out | std::ios::app);
    logging("===========================================");
    logging("=========  System Initialization  =========");
    txtstream << "=========  BondNumber: " << BondNumber ; logging(txtstream.str());
    txtstream << "=========  StepCount: " << StepCount ; logging(txtstream.str());
    txtstream << "=========  RecordCount: " << RecordCount ; logging(txtstream.str());
    logging("===========================================");

    // load system settings
    logging("load system settings...");
    InputSystem();
    ConfigureTracking(InputParam("ParticleTracking", "nanokmc.in"));
    ConfigureAttemptClock(InputParam("AttemptClock", "nanokmc.in"));

    // Set species number
    AtomNumber=new long [NSpecies];
    if (NSpecies <= 2) {
        SetSpecies=&SystemClass::SetSpecies2S;
        GetSpecies=&SystemClass::GetSpecies2S;
    } else if (NSpecies <= 4) {
        SetSpecies=&SystemClass::SetSpecies4S;
        GetSpecies=&SystemClass::GetSpecies4S;
    } else {
        // InputSystem() validates NSpecies <= 16.
        SetSpecies=&SystemClass::SetSpecies16S;
        GetSpecies=&SystemClass::GetSpecies16S;
    }

    // The bit blocks cover just the real box and final partial blocks.
    lx = lx1 - 1;
    ly = ly1 - 1;
    lz = lz1 - 1;
    cubx = 1 + lx / (NSpecies > 4 ? 2 : 4);
    cuby = 1 + ly / 4;
    cubz = 1 + lz / 4;
    txtstream << "nx: \t " << nx; logging(txtstream.str());
    txtstream << "ny: \t " << ny; logging(txtstream.str());
    txtstream << "nz: \t " << nz; logging(txtstream.str());
    txtstream << "lx: \t " << lx; logging(txtstream.str());
    txtstream << "ly: \t " << ly; logging(txtstream.str());
    txtstream << "lz: \t " << lz; logging(txtstream.str());

    // Initialize Subsystem
    logging("Initialize Subsystem...");
    InitSubSys();

    logging("Initialize arrays and pointers...");
    // Null owner slots distinguish unfinished rows if a later allocation throws.
    git = new unsigned long long**[cubx]();
    for (i = 0; i < cubx; i++) {
        git[i] = new unsigned long long*[cuby]();
        for (j = 0; j < cuby; j++) {
            git[i][j] = new unsigned long long[cubz];
        }
    }

    if (trackParticleIdentity) {
        xyzpointer = new unsigned long ***[lx1]();
        for (i=0; i<lx1; i++) {
            xyzpointer[i] = new unsigned long **[ly1]();
            for (j=0; j<ly1; j++) {
                xyzpointer[i][j] = new unsigned long *[lz1];
            }
        }
    }

    for (i = 0; i < cubx; i++) {
        for (j = 0; j < cuby; j++) {
            for (k = 0; k < cubz; k++) {
                git[i][j][k] = 0;
            }
        }
    }

    logging("Initialize bitfile...");
    const auto initial = scheduledObservations && StepCount == 0 ?
        InputParam("InitialOccupationsFile", "nanokmc.in") : "-1";
    if (initial != "-1") {
        std::ifstream file(RunPath(initial), std::ios::binary);
        if (!file) CoreModelInputError(initial, "could not open initial occupations");
        std::vector<unsigned char> labels(TotalAtoms);
        file.read(reinterpret_cast<char*>(labels.data()), static_cast<std::streamsize>(labels.size()));
        if (!file || file.peek() != std::char_traits<char>::eof())
            CoreModelInputError(initial, "expected one occupation byte per site");
        std::size_t site = 0;
        for (int x = 0; x < lx1; ++x)
            for (int y = 0; y < ly1; ++y)
                for (int z = (x ^ y) & 1; z < lz1; z += 2) {
                    const int label = labels.at(site++);
                    if (label >= NSpecies) CoreModelInputError(initial, "invalid species label");
                    (this->*SetSpecies)(x, y, z, label);
                }
        CountAtoms();
    } else if (BondNumber > 0 || SystemInit[2] > 0) {

        // Loading existing bitfile
        LoadBitfile(StepCount);

        CountAtoms();

    } else {

        // Generating bitfile
        DistributeAtoms ();

    }

    txtstream << "StepCount: " << StepCount; logging(txtstream.str());
    txtstream << "TotalAtoms: " << TotalAtoms; logging(txtstream.str());

    long long SumAtoms=0;
    for (i=0;i<NSpecies;i++) {
        SumAtoms=SumAtoms+AtomNumber[i];
    }
    txtstream << "SumAtoms: " << SumAtoms; logging(txtstream.str());

    // Solver-specific precomputation.
    CodeCalculation();

    // Determine number of active bonds and active bonds array
    logging("Determine bonds...");
    DetermineBonds();
    StepData[1]=BondNumber;
    txtstream << "BondNumber: " << BondNumber; logging(txtstream.str());


}


void SystemClass::CodeCalculation() {
    // Optional solver-specific precomputation hook.
}

void SystemClass::SetSpecies16S (int x, int y, int z, unsigned long long s) {
    git[xyz2cubx16S(x)][xyz2cubyz16S(y)][xyz2cubyz16S(z)]=(~(Long15<<(xyz2bi16S(x, y, z))) & git[xyz2cubx16S(x)][xyz2cubyz16S(y)][xyz2cubyz16S(z)]);
    if (s>0) {
        git[xyz2cubx16S(x)][xyz2cubyz16S(y)][xyz2cubyz16S(z)]=((s<<(xyz2bi16S(x, y, z))) | git[xyz2cubx16S(x)][xyz2cubyz16S(y)][xyz2cubyz16S(z)]);
    }
}

void SystemClass::SetSpecies4S (int x, int y, int z, unsigned long long s) {
    switch (s) {
        case   0: git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]=(~(LongThree<<(xyz2bi4S(x, y, z))) & git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]); break;
        case   1: git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]=((LongOne<<(xyz2bi4S(x, y, z))) | git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]);
                  git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]=(~(LongOne<<(1+xyz2bi4S(x, y, z))) & git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]);break;
        case   2: git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]=(~(LongOne<<(xyz2bi4S(x, y, z))) & git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]);
                  git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]=((LongOne<<(1+xyz2bi4S(x, y, z))) | git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]);break;
        case   3: git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]=((LongThree<<(xyz2bi4S(x, y, z))) | git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)]); break;}
}

void SystemClass::SetSpecies2S (int x, int y, int z, unsigned long long s) {
    switch (s) {
        case   0: git[xyz2cubxyz2S(x)][xyz2cubxyz2S(y)][xyz2cubxyz2S(z)]=(git[xyz2cubxyz2S(x )][xyz2cubxyz2S(y )][xyz2cubxyz2S(z )]&(~(LongOne<<xyz2bi2S( x, y, z)))); break;
        case   1: git[xyz2cubxyz2S(x)][xyz2cubxyz2S(y)][xyz2cubxyz2S(z)]=(git[xyz2cubxyz2S(x )][xyz2cubxyz2S(y )][xyz2cubxyz2S(z )]|((LongOne<<xyz2bi2S( x, y, z)))); break;}
}

void SystemClass::InputSystem() {
    int s;

    const std::uint64_t seedInput = Str2UInt64(InputParam("Seed", "nanokmc.in"));
    InitializeRandom(seedInput);
    txtstream << "Random engine: mt19937_64, Seed: " << seedInput; logging(txtstream.str());
    try {
        kT = ExchangeTableValues::runThermalEnergy(InputParam("kT", "nanokmc.in"));
    } catch (const std::invalid_argument& error) {
        CoreModelInputError("kT", error.what());
    }
    lc=Str2Double(InputParam("lc", "nanokmc.in"));
    EvalParam=InputParam("EvalParam", "nanokmc.in");
    SysEvalParam=InputParam("SysEvalParam", "nanokmc.in");
    NSpecies=Str2Int(InputParam("NSpecies", "nanokmc.in"));
    nx=Str2Int(InputParam("knx", "nanokmc.in"));
    ny=Str2Int(InputParam("kny", "nanokmc.in"));
    nz=Str2Int(InputParam("knz", "nanokmc.in"));
    // Backward compatibility with older example files that used nx/ny/nz.
    if (nx < 0) nx=Str2Int(InputParam("nx", "nanokmc.in"));
    if (ny < 0) ny=Str2Int(InputParam("ny", "nanokmc.in"));
    if (nz < 0) nz=Str2Int(InputParam("nz", "nanokmc.in"));

    if (NSpecies < 2 || NSpecies > 16) {
        throw NanoKMCError("NSpecies must be between 2 and 16 for the current lattice "
                           "storage implementation.");
    }
    ConfigureDimensions();

    txtstream << "NSpecies: \t" << NSpecies; logging(txtstream.str());
    SpeciesName= new std::string [NSpecies];
    for (s=0; s<NSpecies; s++) {
        strcpy(st2, "SpeciesName(");
        strcat(st2, Int2Str(s+1).c_str());
        strcat(st2, ")");
        SpeciesName[s]=InputParam(st2, "nanokmc.in");
        txtstream << "Species " << s << ": \t" << SpeciesName[s]; logging(txtstream.str());
    }

    txtstream << "RasmolSpeciesPlot "; logging(txtstream.str());
	RasmolSpeciesPlot = new int [NSpecies];
    for (s=0; s<NSpecies; s++) {
        strcpy(st2, "RasmolSpeciesPlot(");
        strcat(st2, Int2Str(s+1).c_str());
        strcat(st2, ")");
        RasmolSpeciesPlot[s]=Str2Int(InputParam(st2, "nanokmc.in"));
        txtstream << "RasmolSpeciesPlot Species " << s << ": \t" << RasmolSpeciesPlot[s]; logging(txtstream.str());
    }

    SpeciesColor = new std::string [NSpecies];
    for (s=0; s<NSpecies; s++) {
        strcpy(st2, "SpeciesColor(");
        strcat(st2, Int2Str(s+1).c_str());
        strcat(st2, ")");
        SpeciesColor[s]=InputParam(st2, "nanokmc.in");
    }

    txtstream << "nx: \t" << nx; logging(txtstream.str());
    txtstream << "ny: \t" << ny; logging(txtstream.str());
    txtstream << "nz: \t" << nz; logging(txtstream.str());
    txtstream << "kT: \t" << kT; logging(txtstream.str());
    txtstream << "lc: \t" << lc; logging(txtstream.str());
    txtstream << "EvalParam: \t" << EvalParam; logging(txtstream.str());
    txtstream << "SysEvalParam: \t" << SysEvalParam; logging(txtstream.str());


}

void SystemClass::ConfigureDimensions() {
    bool explicitBox = false;
    const auto spec = InputParam("CoreBoxCells", "nanokmc.in", &explicitBox);
    if (!explicitBox) {
        if (nx < 2 || ny < 2 || nz < 2)
            CoreModelInputError("packed storage", "knx, kny and knz must each be >= 2");
        if (nx >= std::numeric_limits<int>::digits || ny >= std::numeric_limits<int>::digits ||
            nz >= std::numeric_limits<int>::digits)
            CoreModelInputError("knx, kny and knz", "too large for integer coordinates");
        const int exponent = nx + ny + nz - 1;
        if (exponent >= std::numeric_limits<long>::digits)
            CoreModelInputError("FCC lattice", "requested lattice is too large for TotalAtoms");
        lx1 = 1 << nx;
        ly1 = 1 << ny;
        lz1 = 1 << nz;
        TotalAtoms = static_cast<long>(1ULL << exponent);
        return;
    }

    auto topology = InputParam("CoreTopology", "nanokmc.in");
    if (topology == "-1" || topology == "Packed") topology = "FCC";
    const bool fcc = topology == "FCC";
    const int perCell = fcc ? 4 : 1;
    std::array<int,3> cells{};
    std::istringstream input(spec);
    std::string extra;
    if (!(input >> cells[0] >> cells[1] >> cells[2]) || input >> extra)
        CoreModelInputError("CoreBoxCells", "expected three integer repeat counts");
    long sites = perCell;
    const long limit = std::min<long>(std::numeric_limits<int>::max(), std::numeric_limits<long>::max());
    for (int axis = 0; axis < 3; ++axis) {
        const int repeats = cells[axis];
        if (repeats <= 0 || (fcc && repeats < 2))
            CoreModelInputError("CoreBoxCells", "positive repeats required, and each FCC direction needs at least two conventional cells");
        if (((fcc || axis == 2) && repeats > std::numeric_limits<int>::max() / 2) ||
            sites > limit / repeats)
            CoreModelInputError("CoreBoxCells", "box exceeds supported coordinate or site index range");
        sites *= repeats;
    }
    TotalAtoms = sites;
    lx1 = fcc ? 2 * cells[0] : cells[0];
    ly1 = fcc ? 2 * cells[1] : cells[1];
    lz1 = 2 * cells[2];
    std::ostringstream box;
    box << "NanoKMC-box-v1 " << topology << (fcc ? " conventional" : " primitive")
        << ' ' << cells[0] << ' ' << cells[1] << ' ' << cells[2]
        << " species " << NSpecies << " order xyz-even-parity";
    boxCheckpointSignature = box.str();
    logging(boxCheckpointSignature);
}

std::string SystemClass::GetBitfileName(unsigned long n) {
    char s[255];
    char jst[50];
    sprintf(jst, "%lu", n);
    strcpy(s, "");

    if(n==0) strcat(s, "00000000");
    else {
        double lo = log10((double)(n));
        int nullen = 1+(int)(lo);
        int maxnullen = 8 - nullen;
        for(int zahl=1; zahl<=maxnullen; zahl++) strcat(s, "0");
        strcat(s, jst);
    }
    return s;
}

void SystemClass::CountAtoms() {
    int i, j, k, l, n;

    // make xyz arrays
    xpr = new int [TotalAtoms];
    ypr = new int [TotalAtoms];
    zpr = new int [TotalAtoms];
    if (trackParticleIdentity) npr = new unsigned long [TotalAtoms];
    for (i=0;i<NSpecies;i++) {
        AtomNumber[i]=0;
    }

    n=0;
    for (i=0; i<lx1; i++){
        for (j=0; j<ly1; j++){
            for (k=0; k<lz1; k++){
                if (((i ^ j ^ k) & LongOne)==0){
                    if (trackParticleIdentity) npr[n]=n;
                    xpr[n]=i;
                    ypr[n]=j;
                    zpr[n]=k;
                    l=(this->*GetSpecies)(i, j, k);
                    if (l >= NSpecies)
                        CoreModelInputError("packed checkpoint", "site contains a label outside NSpecies");
                    AtomNumber[l]++;
                    if (trackParticleIdentity) xyzpointer[i][j][k]=&npr[n];
                    n++;
                }
            }
        }
    }

    for (i=0; i<NSpecies; i++) {
        StepData[5+i]=AtomNumber[i];
    }

    txtstream << "Counted atoms: "; logging(txtstream.str());
    for (i=0; i<NSpecies; i++) {
        txtstream << "Species " << i << ": \t " << AtomNumber[i]; logging(txtstream.str());
    }
}

void SystemClass::LoadBitfile(unsigned long checkpoint) {
    int i,j,k;
    const auto Filename = GetBitfileName(checkpoint);

    // Read this archive in its own directory, leaving prior loose files intact.
    struct RestoreDirectory {
        std::filesystem::path path;
        ~RestoreDirectory() {
            std::error_code ignored;
            std::filesystem::remove_all(path, ignored);
        }
    };
    std::string directory;
    for (unsigned i = 0; ; ++i) {
        directory = ".nanokmc-restore-" + Filename + "-" + std::to_string(i);
        if (std::filesystem::create_directory(RunPath(directory))) break;
    }
    const RestoreDirectory scratch{RunPath(directory)};
    const auto metadata = Filename + ".geometry";
    const auto packed = Filename + ".dat";
    const auto extract = "unzip -o -q output/bit/" + Filename + ".zip -d " + directory;
    if (!RunArchive(extract)) CoreModelInputError(Filename, "could not extract packed checkpoint");

    std::ifstream geometry(scratch.path / metadata);
    if (geometry) {
        std::string signature;
        std::getline(geometry, signature);
        if (signature != boxCheckpointSignature)
            CoreModelInputError(Filename, "checkpoint topology, repeats, species or site order differ from this run");
        geometry.close();
    } else if (!boxCheckpointSignature.empty()) {
        // Legacy snapshots have no shape information. Accept an explicit
        // reinterpretation only when the deck also specifies matching legacy dimensions.
        auto matchesLegacy = [](int exponent, int extent) {
            return exponent >= 2 && exponent < std::numeric_limits<int>::digits && (1 << exponent) == extent;
        };
        if (!matchesLegacy(nx,lx1) || !matchesLegacy(ny,ly1) || !matchesLegacy(nz,lz1))
            CoreModelInputError(Filename, "missing geometry metadata for explicit box dimensions");
    }

    // load bitfile
    std::ifstream bitfile(scratch.path / packed, std::ios::binary);
    if (!bitfile) CoreModelInputError(Filename, "could not open packed occupation");
    for (i=0; i<cubx; i++){
        for (j=0; j<cuby; j++){
            for (k=0; k<cubz; k++){
                bitfile.read((char *) &git[i][j][k], 8);
            }
        }
    }
    if (!bitfile || bitfile.peek() != std::char_traits<char>::eof())
        CoreModelInputError(Filename, "packed occupation byte length does not match box and species");
    bitfile.close();

    txtstream << "Bitfile loaded: \t " << packed; logging(txtstream.str());

}

void SystemClass::DistributeAtoms () {
    int i, j, k, l, n;
    double rnd, x, y, z;

    // make xyz arrays
    xpr = new int [TotalAtoms];
    ypr = new int [TotalAtoms];
    zpr = new int [TotalAtoms];
    if (trackParticleIdentity) npr = new unsigned long [TotalAtoms];
    for (i=0;i<NSpecies;i++) {
        AtomNumber[i]=0;
    }

    n=0;
    for (i=0; i<lx1; i++){
        for (j=0; j<ly1; j++){
            for (k=0; k<lz1; k++){
                if (((i ^ j ^ k) & LongOne)==0){
                    x=lc*i/2;
                    y=lc*j/2;
                    z=lc*k/2;
                    rnd=RandomUnit();
                    for (l=0; l<NSpecies; l++) {
                        if (rnd<DistributionFunction(x, y, z, l)) {
                            if (trackParticleIdentity) npr[n]=n;
                            xpr[n]=i;
                            ypr[n]=j;
                            zpr[n]=k;
                            AtomNumber[l]++;
                            (this->*SetSpecies)(i, j, k, l);
                            if (trackParticleIdentity) xyzpointer[i][j][k]=&npr[n];
                            n++;
                            break;
                        }

                    }
                }
            }
        }
    }

    txtstream << "Placed atoms: "; logging(txtstream.str());
    for (i=0; i<NSpecies; i++) {
        txtstream << "Species " << i << ": \t " << AtomNumber[i]; logging(txtstream.str());
    }

    if (!scheduledObservations) SaveBitFile(0);
    //RunEval(StepData);
}

int SystemClass::xyz2nn(int i) {
    switch(i){
        case 0: return 8; break;
        case 1: return 6; break;
        case 2: return 7; break;
        case 3: return 9; break;
        case 4: return 11; break;
        case 5: return 10; break;
        case 6: return 1; break;
        case 7: return 2; break;
        case 8: return 0; break;
        case 9: return 3; break;
        case 10: return 5; break;
        case 11: return 4; break;
        case 12: return 8; break;
        case 13: return 6; break;
        case 14: return 7; break;
        case 15: return 9; break;
        case 16: return 11; break;
        case 17: return 10; break;
        case 18: return 1; break;
        case 19: return 2; break;
        case 20: return 0; break;
        case 21: return 3; break;
        case 22: return 5; break;
        case 23: return 4;
        default: return -1;
    }
}

/////////////////////////////////////////////////////////////////////////
void SystemClass::ExchangeSites(int x, int y, int z, int xn, int yn, int zn, int s, int sn) {
    long long iiin, iii;

    iiin=xyzpointer[xn][yn][zn][0];
    iii=xyzpointer[x][y][z][0];
    xpr[iiin]=x;
    ypr[iiin]=y;
    zpr[iiin]=z;
    xyzpointer[x][y][z]=&npr[iiin];

    (this->*SetSpecies)(x, y, z, sn);
    (this->*SetSpecies)(xn, yn, zn, s);

    xpr[iii]=xn;
    ypr[iii]=yn;
    zpr[iii]=zn;
    xyzpointer[xn][yn][zn]=&npr[iii];
}

#ifdef NANOKMC_COMPONENT_PROFILE
SystemClass::ProfileTrial SystemClass::CheckedProfileTrial(nkprofile::Mode mode) const {
    const auto trial = BindProfileTrial(mode);
    if (!trial)
        throw std::runtime_error("Profiling requires a non-null trial binding for this concrete solver");
    return trial;
}

void SystemClass::ConfigureProfile(const std::string& mode, std::uint32_t seed) {
    if (mode == "off" || mode == "-1") { profile_.reset(); return; }
    if (mode != "summary" && mode != "detailed") throw std::runtime_error("Invalid ProfileMode");
    ValidateProfileTrial(mode == "detailed" ? nkprofile::Mode::Detailed : nkprofile::Mode::Summary);
    const bool original = InputParam("SystemID","nanokmc.in") == "KMCClassical" ||
                          InputParam("AttemptClock","nanokmc.in") == "exact";
    profile_ = std::make_unique<nkprofile::Collector>(RunPath("evaluation/profile"),mode=="detailed",seed,original);
}
#endif

void SystemClass::AdvanceTo(unsigned long long target) {
#ifdef NANOKMC_COMPONENT_PROFILE
    if (profile_) {
        nkprofile::Collector::SegmentGuard guard{profile_.get()};
        const auto mode = profile_->detailed() ? nkprofile::Mode::Detailed : nkprofile::Mode::Summary;
        const auto boundTrial = CheckedProfileTrial(mode);
        profile_->start(target, static_cast<double>(StepCount) + MCStepAccount,
                        ProfileNative(), DerivesFccBinaryWork());
        if (mode == nkprofile::Mode::Detailed) AdvanceSegment<nkprofile::Mode::Detailed>(target, boundTrial);
        else AdvanceSegment<nkprofile::Mode::Summary>(target, boundTrial);
        return;
    }
#endif
    AdvanceSegment<nkprofile::Mode::Off>(target, nullptr);
}

template<nkprofile::Mode M>
void SystemClass::AdvanceSegment(unsigned long long target, ProfileTrial boundTrial) {
    const auto evolutionStart = std::chrono::steady_clock::now();

    // An exact-clock override consumes integer attempts up to the target here.
    // The loop below advances mean-clock routes using their pre-trial credit.
    unsigned long long cachedBondNumber = LongN;
    double cachedMCSIncrement = 0.0;

#ifdef NANOKMC_COMPONENT_PROFILE
    if constexpr (M == nkprofile::Mode::Summary) AdvanceExactClockSummary(target, boundTrial);
    else if constexpr (M == nkprofile::Mode::Detailed) AdvanceExactClockDetailed(target, boundTrial);
    else
#endif
        AdvanceExactClock(target);
    while (StepCount < target) {
        // Recompute only when the state-dependent denominator changes.
        if (RecomputeMCSIncrementEveryAttempt() ||
            BondNumber != cachedBondNumber || cachedMCSIncrement <= 0.0) {
            cachedMCSIncrement = MCSIncrementPerAttempt();
            cachedBondNumber = BondNumber;
        }

        // A zero increment denotes an absorbing state for catalogue-based
        // solvers. The classical solver always returns 1/N.
        if (cachedMCSIncrement <= 0.0) {
            StepCount = target;
            MCStepAccount = 0.0;
            NK_PROGRESS_POLICY(M);
            break;
        }

        // The increment belongs to the pre-attempt state. JumpAttempt may
        // change BondNumber on acceptance.
        Trial<M>(boundTrial);
        NK_PHASE_POLICY(M, Other);
        NJumps++;
        MCStepAccount += cachedMCSIncrement;

        while (MCStepAccount >= 1.0) {
            MCStepAccount -= 1.0;
            StepCount++;
            EvalStep();
            NK_PROGRESS_POLICY(M);
        }
    }

    const auto evolutionEnd = std::chrono::steady_clock::now();
    const double seconds = std::chrono::duration<double>(evolutionEnd - evolutionStart).count();
#ifdef NANOKMC_COMPONENT_PROFILE
    if constexpr (M != nkprofile::Mode::Off)
        profile_->end(evolutionStart, evolutionEnd, static_cast<double>(StepCount) + MCStepAccount,
                      ProfileNative());
#endif
    AdvanceWallSecondsCumulative += seconds;
    EvolutionWallSecondsCumulative += seconds;
}

void SystemClass::SynchronizeLegacyView() {
    const auto start = std::chrono::steady_clock::now();
    FinishEvolutionInterval();
    EvolutionWallSecondsCumulative += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
}

SystemClass::WorkCounts SystemClass::Work() const {
    return {NJumps, NAccepted, BenchmarkProbabilityEvaluationCount,
            BenchmarkInactiveRejectedCount, BenchmarkActiveTableUpdateCount};
}

void SystemClass::ObserveScalars(unsigned long long target, const WorkCounts& previous, int record) const {
    WorkCounts counts{NJumps - previous.selected, NAccepted - previous.accepted,
        BenchmarkProbabilityEvaluationCount - previous.probabilities,
        BenchmarkInactiveRejectedCount - previous.inactive, BenchmarkActiveTableUpdateCount - previous.updates};
    const auto cpuMs = static_cast<long long>(1000.0 * (clock() - tstart) / CLOCKS_PER_SEC);
    BenchmarkEvaluation(target, counts, record, cpuMs);
}

void SystemClass::CopyOccupationFrame(std::vector<unsigned char>& frame) const {
    frame.clear();
    frame.reserve(TotalAtoms);
    for (int x = 0; x < lx1; ++x)
        for (int y = 0; y < ly1; ++y)
            for (int z = (x ^ y) & 1; z < lz1; z += 2)
                frame.push_back(static_cast<unsigned char>((this->*GetSpecies)(x, y, z)));
}

void SystemClass::WriteFrame(std::ostream& output) {
    const auto start = std::chrono::steady_clock::now();
    std::vector<unsigned char> frame;
    CopyOccupationFrame(frame);
    EvolutionWallSecondsCumulative += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    output.write(reinterpret_cast<const char*>(frame.data()), static_cast<std::streamsize>(frame.size()));
    if (!output) throw NanoKMCError("Could not write requested occupation frame");
}

void SystemClass::SaveRestart(unsigned long long target, int record) {
    if (target != StepCount || target > std::numeric_limits<unsigned long>::max())
        throw NanoKMCError("Restart target cannot be represented as an exact packed checkpoint");
    const auto stem = "output/bit/" + GetBitfileName(static_cast<unsigned long>(target));
    const auto marker = RunPath(stem + ".row");
    if (std::filesystem::exists(marker))
        throw NanoKMCError("Restart already published at " + stem);
    SynchronizeLegacyView();
    SaveBitFile(static_cast<unsigned long>(target));
    SaveAttemptCheckpoint();
    // Publish the schedule row only after both checkpoint components succeed.
    const auto temporary = RunPath(stem + ".row.tmp");
    std::ofstream row(temporary);
    row << target << ';' << BondNumber << ';' << record << ';'
        << static_cast<long long>(1000.0 * (clock() - tstart) / CLOCKS_PER_SEC) << ';' << NJumps << ';';
    for (int s = 0; s < NSpecies; ++s) row << AtomNumber[s] << ';';
    row << '\n';
    row.close();
    if (!row) throw NanoKMCError("Could not write restart row at " + stem);
    std::filesystem::rename(temporary, marker);
}

void SystemClass::RunMC(long long* in) {
    int i;
    const long long n = in[0];
    CheckCheckpointCoordinate(n);
    RecordCount=in[2];
    NJumps=0;
    NAccepted=0;
    BenchmarkProbabilityEvaluationCount=0;
    BenchmarkInactiveRejectedCount=0;
    BenchmarkActiveTableUpdateCount=0;

    AdvanceTo(n);
    SynchronizeLegacyView();

    RecordCount++;
    txtstream << "RunMC - StepCount: " << StepCount
              << " - CommonMCSExact: " << (static_cast<double>(StepCount) + MCStepAccount)
              << " - BondNumber: " << BondNumber
              << " - RecordCount: " << RecordCount; logging(txtstream.str());
    txtstream << "EvolutionWallSecondsCumulative: " << EvolutionWallSecondsCumulative;
    logging(txtstream.str());

    // Retain the process-CPU field in CalcData for compatibility.
    // It is NOT the clean benchmark timer because it starts in Init().
    time1 = clock() - tstart;
    time1 = time1/CLOCKS_PER_SEC;
    txtstream << "Legacy process Time : " << time1; logging(txtstream.str());

    // save results
    // 0: requested MCStep record
    // 1: BondNumber
    // 2: RecordCount
    // 3: legacy process time in ms (compatibility only)
    // 4: jump attempts during record
    // 5+: atoms of each species

    StepData[0]=n;
    StepData[1]=BondNumber;
    StepData[2]=RecordCount;
    StepData[3]=abs(time1*1000);
    StepData[4]=NJumps;
    for (i=0; i<NSpecies; i++) {
        StepData[5+i]=AtomNumber[i];
    }
    SaveBitFile(n);
    SaveAttemptCheckpoint();
}

void SystemClass::RunEval(long long* in) {
    CheckCheckpointCoordinate(in[0]);
    const unsigned long long checkpoint = static_cast<unsigned long long>(in[0]);
    RecordCount=in[2];

    txtstream << "RunEval - StepCount: " << StepCount << " - BondNumber: " << BondNumber
              << " - RecordCount: " << RecordCount;
    logging(txtstream.str());

    // ---------------------------------------------------------------------
    // Simulation / morphology observables
    // ---------------------------------------------------------------------
    if (EvalParam.find(" Benchmark ")!=pos) {
        logging("Running Benchmark");
        BenchmarkEvaluation(checkpoint, Work(), RecordCount, StepData[3]);
    }
    if (EvalParam.find(" ClusterDistribution ")!=pos) {
        logging("Running ClusterDistribution");
        EvalClustDist(checkpoint);
    }
    if (EvalParam.find(" AxialCompositionProfile ")!=pos) {
        logging("Running AxialCompositionProfile");
        AxialCompositionProfile();
    }
    if (EvalParam.find(" CylindricalCompositionProfile ")!=pos) {
        logging("Running CylindricalCompositionProfile");
        CylindricalCompositionProfile();
    }
    if (EvalParam.find(" SphericalCompositionProfile ")!=pos) {
        logging("Running SphericalCompositionProfile");
        SphericalCompositionProfile();
    }
    if (EvalParam.find(" ProjectedCompositionXZ ")!=pos) {
        logging("Running ProjectedCompositionXZ");
        ProjectedCompositionXZ();
    }

    // ---------------------------------------------------------------------
    // State / visualization exports
    // ---------------------------------------------------------------------
    const std::string checkpointName = GetBitfileName(checkpoint);
    if (EvalParam.find(" Rasmol ")!=pos) {
        logging("Running Rasmol");
        WriteRasmol(checkpointName);
    }
    if (EvalParam.find(" OnefileRasmol ")!=pos) {
        logging("Running OnefileRasmol");
        WriteOnefileRasmol(checkpointName);
    }
    if (EvalParam.find(" BlenderSimple ")!=pos) {
        logging("Running BlenderSimple");
        WriteBlenderSimple(checkpointName);
    }
    if (EvalParam.find(" WriteCSV ")!=pos) {
        logging("Running WriteCSV");
        WriteCSV(checkpointName);
    }

    EvalSysStep(checkpoint);
}

void SystemClass::SaveBitFile(unsigned long n) {
    const auto stem = GetBitfileName(n);
    const auto data = stem + ".dat";
    std::ofstream bitfile(RunPath(data), std::ios::binary | std::ios::trunc);
    if (!bitfile) CoreModelInputError(data, "could not open packed checkpoint for writing");
    for (int i = 0; i < cubx; ++i)
        for (int j = 0; j < cuby; ++j)
            for (int k = 0; k < cubz; ++k)
                bitfile.write(reinterpret_cast<const char*>(&git[i][j][k]), 8);
    bitfile.close();
    if (!bitfile) CoreModelInputError(data, "could not finish writing packed checkpoint");

    const auto archive = "output/bit/" + stem + ".zip";
    std::string pack = "zip -o -q -m " + archive + " " + data;
    if (!boxCheckpointSignature.empty()) {
        const auto name = stem + ".geometry";
        std::ofstream metadata(RunPath(name));
        if (!metadata) CoreModelInputError(name, "could not open box metadata for writing");
        metadata << boxCheckpointSignature << '\n';
        metadata.close();
        if (!metadata) CoreModelInputError(name, "could not write box metadata");
        pack += " " + name;
    }
    if (!RunArchive(pack)) CoreModelInputError(archive, "could not archive packed checkpoint");
    logging("Bitfile saved: " + archive);
}

void SystemClass::ConfigureTracking(const std::string& mode) {
    if (mode != "-1") {
        throw NanoKMCError("ParticleTracking is supported by the active-filtered solvers only.");
    }
}

void SystemClass::InitSubSys() {

}

void SystemClass::EvalSysStep(unsigned long long) {

}

bool SystemClass::RecomputeMCSIncrementEveryAttempt() const {
    return false;
}

void SystemClass::ConfigureAttemptClock(const std::string& mode) {
    if (mode != "-1" && mode != "mean") {
        throw NanoKMCError("AttemptClock=exact requires an Active-Filtered solver.");
    }
}

void SystemClass::EvalStep() {

}

long long* SystemClass::GetStepData() {
    return StepData;
}

double SystemClass::Str2Double (const std::string &str) {
    return legacy_number::real(str);
}

int SystemClass::Str2Int (const std::string &str) {
    return legacy_number::integer(str);
}

std::uint64_t SystemClass::Str2UInt64(const std::string &str) {
    if (str.empty() || str.front() == '-') {
        throw NanoKMCError("Expected a non-negative uint64_t value, got: " + str);
    }

    std::uint64_t value = 0;
    const char* begin = str.data();
    const char* end = begin + str.size();
    const auto result = std::from_chars(begin, end, value, 10);
    if (result.ec != std::errc() || result.ptr != end) {
        throw NanoKMCError("Invalid uint64_t value: " + str);
    }
    return value;
}

std::string SystemClass::Int2Str (int n) {

    std::ostringstream convert;

    convert << n;
    return convert.str();
}

void SystemClass::Zip() {
    if (!RunArchive("zip -0 -o -q -m output/bit/data.zip output/bit/[0-9]*.zip"))
        CoreModelInputError("output/bit/data.zip", "could not consolidate packed checkpoints");
    SysZip();
    logging("Bitfiles zipped");
}

void SystemClass::SysZip() {

}

void SystemClass::logging(std::string txt) {
    Logfile << txt << std::endl;
    std::cout << txt << std::endl;
    txtstream.str(std::string());;
}
