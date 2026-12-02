#include "SystemClass.h"
#include "LegacyOutput.h"
// NanoKMC public evaluation/output layer.
//
// The public surface is intentionally split into:
//   (1) simulation / morphology observables, and
//   (2) state / visualization exports.
//
// The public evaluator provides generic, solver-independent spatial profiles
// and state/visualization exports as self-describing outputs.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

std::string NormalizeAxis(std::string axis, const char* fallback = "X") {
    if (axis.empty() || axis == "-1") axis = fallback;
    const char c = static_cast<char>(std::toupper(static_cast<unsigned char>(axis[0])));
    if (c == 'X' || c == 'Y' || c == 'Z') return std::string(1, c);
    return fallback;
}

bool IsEmptyOrMissing(const std::filesystem::path& path) {
    std::error_code ec;
    return !std::filesystem::exists(path, ec) || std::filesystem::file_size(path, ec) == 0;
}

int AxisCoordinate(const std::string& axis, int x, int y, int z) {
    if (axis == "Y") return y;
    if (axis == "Z") return z;
    return x;
}

int AxisLength(const std::string& axis, int lx1, int ly1, int lz1) {
    if (axis == "Y") return ly1;
    if (axis == "Z") return lz1;
    return lx1;
}

void PerpendicularCoordinates(const std::string& axis, int x, int y, int z,
                              int& u, int& v) {
    if (axis == "Y") { u = x; v = z; return; }
    if (axis == "Z") { u = x; v = y; return; }
    u = y; v = z;
}

void PerpendicularLengths(const std::string& axis, int lx1, int ly1, int lz1,
                          int& lu, int& lv) {
    if (axis == "Y") { lu = lx1; lv = lz1; return; }
    if (axis == "Z") { lu = lx1; lv = ly1; return; }
    lu = ly1; lv = lz1;
}

} // namespace

void SystemClass::CalcClustDist(int s, int sn, ClusterHistogram& histogram) {
    int xx, yy, zz, at, i;

    unsigned long long x_minus, y_minus, z_minus, x__plus, y__plus, z__plus, x__zero, y__zero, z__zero;
    atx.reset(new int[TotalAtoms]);
    atz.reset(new int[TotalAtoms]);
    aty.reset(new int[TotalAtoms]);

    // calculating clusters
    for(zz=0;zz<lz1;zz++) {
        for(yy=0;yy<ly1;yy++) {
            for(xx=0;xx<lx1;xx++) {
                if(((xx^yy^zz)&LongOne)==0) {
                    if ((this->*GetSpecies)(xx, yy, zz)==s) {
                        (this->*SetSpecies)(xx, yy, zz, sn);
                        kk      =  0;
                        at		=  0;
                        atx[0]	= xx;
                        aty[0]	= yy;
                        atz[0]	= zz;
                        do {
                            top(atx[at], aty[at], atz[at], s, sn);
                            at++;
                        } while(at<=kk);

                        for (i=0;i<at;i++) {
                            (this->*SetSpecies)(atx[i], aty[i], atz[i], s);
                        }

                        std::uint64_t nclusterbonds = 0;
                        std::uint64_t clusteredSites = 0;
                        for (i=0;i<at;i++) {
                            x_minus = PeriodicPrevious(atx[i], lx), y_minus = PeriodicPrevious(aty[i], ly), z_minus = PeriodicPrevious(atz[i], lz),
                            x__plus = PeriodicNext(atx[i], lx), y__plus = PeriodicNext(aty[i], ly), z__plus = PeriodicNext(atz[i], lz),
                            x__zero =   atx[i]        , y__zero =   aty[i]        , z__zero =   atz[i]        ;
                            bool hasSameSpeciesNeighbor = false;
                            if ((this->*GetSpecies)(x_minus,y__zero,z__plus)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x__zero,y__plus,z__plus)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x__plus,y__zero,z__plus)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x__zero,y_minus,z__plus)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x_minus,y__zero,z_minus)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x__zero,y_minus,z_minus)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x__zero,y__plus,z_minus)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x__plus,y__zero,z_minus)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x_minus,y_minus,z__zero)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x_minus,y__plus,z__zero)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x__plus,y_minus,z__zero)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if ((this->*GetSpecies)(x__plus,y__plus,z__zero)==s) {nclusterbonds++; hasSameSpeciesNeighbor=true;}
                            if (hasSameSpeciesNeighbor) {
                                ++clusteredSites;
                            }
                        }

                        for (i=0;i<at;i++) {
                            (this->*SetSpecies)(atx[i], aty[i], atz[i], sn);
                        }

                        histogram.AddComponent(at, nclusterbonds, clusteredSites);
                    }
                }
            }
        }
    }
    atx.reset();
    aty.reset();
    atz.reset();

}


unsigned long long SystemClass::CountUnequalBenchmarkBonds() const {
    unsigned long long unequalBondCount = 0;
    for (long atom=0; atom<TotalAtoms; atom++) {
        int x = xpr[atom];
        int y = ypr[atom];
        int z = zpr[atom];
        int xn = x;
        int yn = y;
        int zn = z;
        int s0 = (this->*GetSpecies)(x, y, z);

        for (int j=1; j<7; j++) {
            switch (j) {
                case  1: xn=(PeriodicNext(x, lx)); yn=( y         ); zn=(PeriodicNext(z, lz)); break;
                case  2: xn=( x         ); yn=(PeriodicPrevious(y, ly)); zn=(PeriodicNext(z, lz)); break;
                case  3: xn=(PeriodicPrevious(x, lx)); yn=( y         ); zn=(PeriodicNext(z, lz)); break;
                case  4: xn=( x         ); yn=(PeriodicNext(y, ly)); zn=(PeriodicNext(z, lz)); break;
                case  5: xn=(PeriodicNext(x, lx)); yn=(PeriodicNext(y, ly)); zn=( z         ); break;
                case  6: xn=(PeriodicPrevious(x, lx)); yn=(PeriodicNext(y, ly)); zn=( z         ); break;
            }
            if (s0 != (this->*GetSpecies)(xn, yn, zn)) {
                unequalBondCount++;
            }
        }
    }

    return unequalBondCount;
}

void SystemClass::BenchmarkEvaluation(unsigned long long n, WorkCounts counts, int record, long long cpuMs) const {
    std::fstream BenchmarkFile;
    std::ifstream ExistingBenchmarkFile(RunPath("evaluation/Benchmark.csv"));
    bool writeHeader = (ExistingBenchmarkFile.peek() == std::ifstream::traits_type::eof());
    ExistingBenchmarkFile.close();

    BenchmarkFile.open(RunPath("evaluation/Benchmark.csv"), std::ios::out | std::ios::app);
    BenchmarkFile << std::setprecision(15);
    const int coordinationNumber = BenchmarkDegree();
    const double totalUndirectedBonds = 0.5 * coordinationNumber * static_cast<double>(TotalAtoms);
    const auto unequalBondCount = CountUnequalBenchmarkBonds();
    const double interfaceDensity = unequalBondCount / totalUndirectedBonds;
    const double activeFraction = BondNumber / totalUndirectedBonds;

    double attemptsPerAccepted = 0.0;
    double probabilityEvaluationsPerAccepted = 0.0;
    double acceptedFraction = 0.0;
    double inactiveRejectedFraction = 0.0;
    double probabilityEvaluationFraction = 0.0;

    if (counts.accepted > 0) {
        attemptsPerAccepted = static_cast<double>(counts.selected) / static_cast<double>(counts.accepted);
        probabilityEvaluationsPerAccepted = static_cast<double>(counts.probabilities) / static_cast<double>(counts.accepted);
    }
    if (counts.selected > 0) {
        acceptedFraction = static_cast<double>(counts.accepted) / static_cast<double>(counts.selected);
        inactiveRejectedFraction = static_cast<double>(counts.inactive) / static_cast<double>(counts.selected);
        probabilityEvaluationFraction = static_cast<double>(counts.probabilities) / static_cast<double>(counts.selected);
    }

    if (writeHeader) {
        BenchmarkFile << "StepCount"
                      << ";CalcDataStep"
                      << ";RecordCount"
                      << ";BondNumberInternal"
                      << ";UnequalBondCount"
                      << (BenchmarkUsesFcc() ? ";InterfaceDensityFCC;ActiveFractionFCC" : ";InterfaceDensity;ActiveFraction")
                      << ";NJumpsRecord"
                      << ";NAcceptedRecord"
                      << ";InactiveRejectedCountRecord"
                      << ";ProbabilityEvaluationCountRecord"
                      << ";ActiveTableUpdatesRecord"
                      << ";AttemptsPerAccepted"
                      << ";ProbabilityEvaluationsPerAccepted"
                      << ";AcceptedFraction"
                      << ";InactiveRejectedFraction"
                      << ";ProbabilityEvaluationFraction"
                      << ";TimeMsCumulative"
                      << ";CommonMCSExact"
                      << ";EvolutionWallSecondsCumulative"
                      << ";TotalAtoms"
                      << ";CoordinationNumber"
                      << ";TotalUndirectedBonds";
        for (int s=0; s<NSpecies; s++) {
            BenchmarkFile << ";AtomNumber" << s;
        }
        if (scheduledObservations) BenchmarkFile << ";AdvanceWallSecondsCumulative";
        BenchmarkFile << std::endl;
    }

    BenchmarkFile << StepCount
                  << ";" << n
                  << ";" << record
                  << ";" << BondNumber
                  << ";" << unequalBondCount
                  << ";" << interfaceDensity
                  << ";" << activeFraction
                  << ";" << counts.selected
                  << ";" << counts.accepted
                  << ";" << counts.inactive
                  << ";" << counts.probabilities
                  << ";" << counts.updates
                  << ";" << attemptsPerAccepted
                  << ";" << probabilityEvaluationsPerAccepted
                  << ";" << acceptedFraction
                  << ";" << inactiveRejectedFraction
                  << ";" << probabilityEvaluationFraction
                  << ";" << cpuMs
                  << ";" << (static_cast<double>(StepCount) + MCStepAccount)
                  << ";" << EvolutionWallSecondsCumulative
                  << ";" << TotalAtoms
                  << ";" << coordinationNumber
                  << ";" << totalUndirectedBonds;

    for (int s=0; s<NSpecies; s++) {
        BenchmarkFile << ";" << AtomNumber[s];
    }
    if (scheduledObservations) BenchmarkFile << ";" << AdvanceWallSecondsCumulative;
    BenchmarkFile << std::endl;
    BenchmarkFile.close();
    if (!BenchmarkFile) throw std::runtime_error("Could not finish writing scalar observations");
}


void SystemClass::EvalClustDist(unsigned long long n) {

    int k, s, sn;

    // The traversal uses packed labels as its visited marks. Each species starts from
    // the same saved words, and the solver regains its original labels before output.
    std::vector<unsigned long long> gitBackup;
    gitBackup.reserve(static_cast<size_t>(cubx) * static_cast<size_t>(cuby) * static_cast<size_t>(cubz));
    for (int gx=0; gx<cubx; ++gx) {
        for (int gy=0; gy<cuby; ++gy) {
            for (int gz=0; gz<cubz; ++gz) {
                gitBackup.push_back(git[gx][gy][gz]);
            }
        }
    }

    for (s=0; s<NSpecies; s++) {
        if (s==0) {
            sn=NSpecies-1;
        } else {
            sn=s-1;
        }

        // Calculate Cluster Distribution
        ClusterHistogram histogram;
        CalcClustDist(s, sn, histogram);

        // Restore the exact pre-evaluation lattice in memory. Solver-specific
        // cached structures remain valid because the restored lattice is identical
        // to the pre-evaluation state.
        size_t gi = 0;
        for (int gx=0; gx<cubx; ++gx) {
            for (int gy=0; gy<cuby; ++gy) {
                for (int gz=0; gz<cubz; ++gz) {
                    git[gx][gy][gz] = gitBackup[gi++];
                }
            }
        }

        const auto suffix = "_S" + std::to_string(s) + ".csv";
        const auto directory = RunPath("evaluation");
        LegacyOutput clusters, clusteredSites, directedBonds;
        clusters.open(directory / ("clusters" + suffix), std::ios::app);
        clusteredSites.open(directory / ("surfaceatoms" + suffix), std::ios::app);
        directedBonds.open(directory / ("clusterbonds" + suffix), std::ios::app);
        strcpy(st2, GetBitfileName(n).c_str());
        clusters << st2;
        clusteredSites << st2;
        directedBonds << st2;
        for (k=0; k<ClusterHistogram::BinCount; k++) {
            clusters << ";" << histogram.components[k];
            clusteredSites << ";" << histogram.clusteredSites[k];
            directedBonds << ";" << histogram.directedBonds[k];
        }
        clusters << ";" << std::endl;
        clusteredSites << ";" << std::endl;
        directedBonds << ";" << std::endl;
        clusters.close();
        clusteredSites.close();
        directedBonds.close();
    }
}


void SystemClass::count_erase(unsigned long long aa, unsigned long long bb, unsigned long long cc, int s, int sn){
    if ((this->*GetSpecies)(aa, bb, cc)==s) {
        (this->*SetSpecies)(aa, bb, cc, sn);
        kk++;
        atx[kk]=aa;
        aty[kk]=bb;
        atz[kk]=cc;
    }
}


void SystemClass::top (unsigned long long x, unsigned long long y, unsigned long long z, int s, int sn) {

unsigned long long	x_minus = PeriodicPrevious(x, lx), y_minus = PeriodicPrevious(y, ly), z_minus = PeriodicPrevious(z, lz),
		x__plus = PeriodicNext(x, lx), y__plus = PeriodicNext(y, ly), z__plus = PeriodicNext(z, lz),
		x__zero =   x        , y__zero =   y        , z__zero =   z        ;

count_erase(x_minus,y__zero,z__plus,s,sn);count_erase(x__zero,y__plus,z__plus,s,sn);
count_erase(x__plus,y__zero,z__plus,s,sn);count_erase(x__zero,y_minus,z__plus,s,sn);
count_erase(x_minus,y__zero,z_minus,s,sn);count_erase(x__zero,y_minus,z_minus,s,sn);
count_erase(x__zero,y__plus,z_minus,s,sn);count_erase(x__plus,y__zero,z_minus,s,sn);
count_erase(x_minus,y_minus,z__zero,s,sn);count_erase(x_minus,y__plus,z__zero,s,sn);
count_erase(x__plus,y_minus,z__zero,s,sn);count_erase(x__plus,y__plus,z__zero,s,sn);

}


void SystemClass::WriteRasmol (std::string rfile) {

    logging("WriteRasmol: begin");

    std::vector<LegacyOutput> outputfile(NSpecies);
    LegacyOutput rasmolscript;
    std::vector<int> ReducedAtomNumber(NSpecies, 0);
    int i, s, f;
    const char* localdir = "Rasmol";

    // Public RasMol export writes all selected species at the checkpoint.
    const int r = 0;
    std::filesystem::create_directories(RunPath("evaluation") / localdir);

    logging("WriteRasmol: opening XYZ files");
    for (s=0; s<NSpecies; s++) {
        strcpy(st2, "evaluation/");
        strcat(st2, localdir);
        strcat(st2, "/");
        strcat(st2, rfile.c_str());
        strcat(st2, "_S");
        strcat(st2, Int2Str(s).c_str());
        strcat(st2, ".xyz");
        outputfile[s].open(RunPath(st2), std::ios::out);
    }

    logging("WriteRasmol: counting atoms");
    for (i=0; i<TotalAtoms; i++) {
        f=CheckFreedom (xpr[i], ypr[i], zpr[i]);
        if (f<(13-r) && f>=r) {
            const int species=(this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
            if (species < 0 || species >= NSpecies) {
                txtstream << "WriteRasmol: invalid species " << species
                          << " at atom " << i << " / " << TotalAtoms;
                logging(txtstream.str());
                continue;
            }
            ReducedAtomNumber[species]++;
        }
    }

    for (s=0; s<NSpecies; s++) {
        outputfile[s] << ReducedAtomNumber[s] << std::endl;
        outputfile[s] << std::endl;
    }

    logging("WriteRasmol: writing atoms");
    for (i=0; i<TotalAtoms; i++) {
        f=CheckFreedom (xpr[i], ypr[i], zpr[i]);
        if (f<(13-r) && f>=r) {
            s=(this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
            if (s < 0 || s >= NSpecies) {
                continue;
            }
            if (RasmolSpeciesPlot[s]==1) {
                outputfile[s] << SpeciesName[s] << "\t ";
                outputfile[s] << xpr[i] << "\t ";
                outputfile[s] << ypr[i] << "\t ";
                outputfile[s] << zpr[i] << "\t ";
                outputfile[s] << "0" << std::endl;
            }
        }
    }
    for (s=0; s<NSpecies; s++) {
        outputfile[s].close();
    }

    logging("WriteRasmol: writing script");
    strcpy(st2, "evaluation/");
    strcat(st2, localdir);
    strcat(st2, "/");
    strcat(st2, rfile.c_str());
    strcat(st2, ".rsm");
    rasmolscript.open(RunPath(st2), std::ios::out);

    rasmolscript << "background [255,255,255]" << std::endl;
    for (s=0; s<NSpecies; s++) {
        if (RasmolSpeciesPlot[s]==1) {
            rasmolscript << "load xyz " << rfile << "_S" << s << ".xyz" << std::endl;
            rasmolscript << "colour atoms " << SpeciesColor[s] << std::endl;
            rasmolscript << "spacefill 200" << std::endl;
            rasmolscript << "rotate z -90.00" << std::endl;
        }
    }
    rasmolscript << "rotate all" << std::endl;
    rasmolscript.close();

    logging("WriteRasmol: end");
}


void SystemClass::WriteOnefileRasmol (std::string rfile) {

    const int r = 1;

    LegacyOutput outputfile;
    LegacyOutput rasmolscript;
    int i, s, f, ReducedAtomNumber, NPlots;
    const char* st1 = "OnefileRasmol";
    std::filesystem::create_directories(RunPath("evaluation") / st1);

    strcpy(st2, "evaluation/");
    strcat(st2, st1);
    strcat(st2, "/");
    strcat(st2, rfile.c_str());
    strcat(st2, ".xyz");
    outputfile.open(RunPath(st2), std::ios::out);
    ReducedAtomNumber=0;
    NPlots=0;
    for (s=0; s<NSpecies; s++) {
        NPlots=NPlots+RasmolSpeciesPlot[s];
    }

    for (i=0;i<TotalAtoms;i++) {
        f=CheckFreedom (xpr[i], ypr[i], zpr[i]);
        s=(this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
        if (RasmolSpeciesPlot[s]==1) {
            if (f < (13-r) && f >= r) {
                        ReducedAtomNumber++;
            }
        }
    }
    outputfile << ReducedAtomNumber << std::endl;
    outputfile << std::endl;


    for (i=0;i<TotalAtoms;i++) {
        f=CheckFreedom (xpr[i], ypr[i], zpr[i]);
        if (f < (13-r) && f >= r) {
            s=(this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
            if (RasmolSpeciesPlot[s]==1) {
                    outputfile << SpeciesName[s] << "	 ";
                    outputfile << xpr[i] << "	 ";
                    outputfile << ypr[i] << "	 ";
                    outputfile << zpr[i] << "	 ";
                    if (NPlots==1) {
                        outputfile << 13-f;
                    } else {
                        outputfile << s;
                    }
                    outputfile << std::endl;
            }
        }
    }

    outputfile.close();

    strcpy(st2, "evaluation/");
    strcat(st2, st1);
    strcat(st2, "/");
    strcat(st2, rfile.c_str());
    strcat(st2, ".rsm");
    rasmolscript.open(RunPath(st2), std::ios::out);

    rasmolscript << "background [255,255,255]" << std::endl;
    strcpy(st2, "load xyz ");
    strcat(st2, rfile.c_str());
    strcat(st2, ".xyz");
    rasmolscript << st2 << std::endl;
    rasmolscript << "spacefill 200" << std::endl;
    rasmolscript << "rotate z -90.00" << std::endl;
    rasmolscript << "rotate all" << std::endl;
    rasmolscript.close();
}


void SystemClass::WriteBlenderSimple (std::string rfile) {

    const int r = 1;

    LegacyOutput outputfile;
    LegacyOutput rasmolscript;
    int i, s, f, ReducedAtomNumber, NPlots;
    const char* st1 = "BlenderSimple";
    std::filesystem::create_directories(RunPath("evaluation") / st1);

    strcpy(st2, "evaluation/");
    strcat(st2, st1);
    strcat(st2, "/");
    strcat(st2, rfile.c_str());
    strcat(st2, ".xyz");
    outputfile.open(RunPath(st2), std::ios::out);
    ReducedAtomNumber=0;
    NPlots=0;
    for (s=0; s<NSpecies; s++) {
        NPlots=NPlots+RasmolSpeciesPlot[s];
    }

    for (i=0;i<TotalAtoms;i++) {
        f=CheckFreedom (xpr[i], ypr[i], zpr[i]);
        s=(this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
        if (RasmolSpeciesPlot[s]==1) {
            if ((f<=(12-r))) {
                        ReducedAtomNumber++;
            }
        }
    }
    outputfile << ReducedAtomNumber << std::endl;
    outputfile << std::endl;


    for (i=0;i<TotalAtoms;i++) {
        f=CheckFreedom (xpr[i], ypr[i], zpr[i]);
        if ((f<=(12-r)) ) {
            s=(this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
            if (RasmolSpeciesPlot[s]==1) {

                    outputfile << "Si" << "	 ";
                    outputfile << xpr[i] << "	 ";
                    outputfile << ypr[i] << "	 ";
                    outputfile << zpr[i] << "	 ";
                    if (NPlots==1) {
                        outputfile << 12-f;
                    } else {
                        outputfile << s;
                    }
                    outputfile << std::endl;
            }
        }
    }

    outputfile.close();

    strcpy(st2, "evaluation/");
    strcat(st2, st1);
    strcat(st2, "/");
    strcat(st2, rfile.c_str());
    strcat(st2, ".rsm");
    rasmolscript.open(RunPath(st2), std::ios::out);

    rasmolscript << "background [255,255,255]" << std::endl;
    strcpy(st2, "load xyz ");
    strcat(st2, rfile.c_str());
    strcat(st2, ".xyz");
    rasmolscript << st2 << std::endl;
    rasmolscript << "spacefill 200" << std::endl;
    rasmolscript << "rotate z -90.00" << std::endl;
    rasmolscript << "rotate all" << std::endl;
    rasmolscript.close();
}


void SystemClass::WriteCSV (std::string rfile) {

    LegacyOutput outputfile;
    int i, s;
    const char* st1 = "CSV";
    std::filesystem::create_directories(RunPath("evaluation") / st1);

    strcpy(st2, "evaluation/");
    strcat(st2, st1);
    strcat(st2, "/");
    strcat(st2, rfile.c_str());
    strcat(st2, ".csv");
    outputfile.open(RunPath(st2), std::ios::out);

    for (i=0;i<TotalAtoms;i++) {
        s=(this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
        if (RasmolSpeciesPlot[s]==1) {
            outputfile << xpr[i] << ";";
            outputfile << ypr[i] << ";";
            outputfile << zpr[i] << ";";
            outputfile << s << ";";
            outputfile << std::endl;
        }
    }

    outputfile.close();
}


int SystemClass::CheckFreedom(int x, int y, int z) {
    int i, xn=0, yn=0, zn=0, j, s;

    j=0;
    s=(this->*GetSpecies)(x, y, z);

    for (i=0;i<12;i++) {

        switch(i){
        case  0: xn=(PeriodicNext(x, lx)); yn=  y; zn=(PeriodicNext(z, lz)); break;
        case  1: xn=  x; yn=(PeriodicPrevious(y, ly)); zn=(PeriodicNext(z, lz)); break;
        case  2: xn=(PeriodicPrevious(x, lx)); yn=  y; zn=(PeriodicNext(z, lz)); break;
        case  3: xn=  x; yn=(PeriodicNext(y, ly)); zn=(PeriodicNext(z, lz)); break;
        case  4: xn=(PeriodicNext(x, lx)); yn=(PeriodicNext(y, ly)); zn=  z; break;
        case  5: xn=(PeriodicPrevious(x, lx)); yn=(PeriodicNext(y, ly)); zn=  z; break;
        case  6: xn=  x; yn=(PeriodicNext(y, ly)); zn=(PeriodicPrevious(z, lz)); break;
        case  7: xn=(PeriodicNext(x, lx)); yn=  y; zn=(PeriodicPrevious(z, lz)); break;
        case  8: xn=(PeriodicPrevious(x, lx)); yn=  y; zn=(PeriodicPrevious(z, lz)); break;
        case  9: xn=  x; yn=(PeriodicPrevious(y, ly)); zn=(PeriodicPrevious(z, lz)); break;
        case 10: xn=(PeriodicNext(x, lx)); yn=(PeriodicPrevious(y, ly)); zn=  z; break;
        case 11: xn=(PeriodicPrevious(x, lx)); yn=(PeriodicPrevious(y, ly)); zn=  z; break;}
        if ((this->*GetSpecies)(xn, yn, zn)==s) {
            j++;
        }
    }
    return j;
}

// Species composition as a function of one configurable Cartesian coordinate.
// Bins use stored FCC half-grid indices; physical coordinates use lc/2.
void SystemClass::AxialCompositionProfile() {
    const std::string axis = NormalizeAxis(InputParam("AxialCompositionProfileAxis", "nanokmc.in"));
    const int length = AxisLength(axis, lx1, ly1, lz1);
    std::vector<long long> total(length, 0);
    std::vector<std::vector<long long>> counts(NSpecies, std::vector<long long>(length, 0));

    for (long i = 0; i < TotalAtoms; ++i) {
        const int q = AxisCoordinate(axis, xpr[i], ypr[i], zpr[i]);
        const int species = (this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
        if (q >= 0 && q < length && species >= 0 && species < NSpecies) {
            ++total[q];
            ++counts[species][q];
        }
    }

    std::filesystem::create_directories(RunPath("evaluation/AxialCompositionProfile"));
    const std::filesystem::path path = RunPath("evaluation") /
        "AxialCompositionProfile" / ("axis_" + axis + ".csv");
    const bool writeHeader = IsEmptyOrMissing(path);
    LegacyOutput out;
    out.open(path, std::ios::app);
    out << std::setprecision(17);
    if (writeHeader) {
        out << "checkpoint_mcs;axis;coordinate_index;coordinate;species;species_name;count;site_count;fraction\n";
    }
    for (int q = 0; q < length; ++q) {
        if (total[q] == 0) continue;
        for (int s = 0; s < NSpecies; ++s) {
            out << StepCount << ';' << axis << ';' << q << ';' << (0.5 * lc * q) << ';'
                << s << ';' << SpeciesName[s] << ';' << counts[s][q] << ';' << total[q] << ';'
                << (static_cast<double>(counts[s][q]) / static_cast<double>(total[q])) << '\n';
        }
    }
    out.close();
}

// Box-centred cylindrical composition map c_s(q,r).  This is a spatial
// composition profile, not a pair-correlation radial distribution function.
void SystemClass::CylindricalCompositionProfile() {
    const std::string axis = NormalizeAxis(InputParam("CylindricalCompositionProfileAxis", "nanokmc.in"));
    const int axialLength = AxisLength(axis, lx1, ly1, lz1);
    int lu = 0, lv = 0;
    PerpendicularLengths(axis, lx1, ly1, lz1, lu, lv);
    const double centerU = 0.5 * static_cast<double>(lu - 1);
    const double centerV = 0.5 * static_cast<double>(lv - 1);
    const int radialBins = std::max(1, static_cast<int>(std::floor(
        std::sqrt(centerU * centerU + centerV * centerV))) + 1);

    const std::size_t cells = static_cast<std::size_t>(axialLength) * radialBins;
    std::vector<long long> total(cells, 0);
    std::vector<std::vector<long long>> counts(NSpecies, std::vector<long long>(cells, 0));

    for (long i = 0; i < TotalAtoms; ++i) {
        const int axial = AxisCoordinate(axis, xpr[i], ypr[i], zpr[i]);
        int u = 0, v = 0;
        PerpendicularCoordinates(axis, xpr[i], ypr[i], zpr[i], u, v);
        const int radial = static_cast<int>(std::floor(std::sqrt(
            (u - centerU) * (u - centerU) + (v - centerV) * (v - centerV))));
        const int species = (this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
        if (axial < 0 || axial >= axialLength || radial < 0 || radial >= radialBins ||
            species < 0 || species >= NSpecies) continue;
        const std::size_t cell = static_cast<std::size_t>(axial) * radialBins + radial;
        ++total[cell];
        ++counts[species][cell];
    }

    std::filesystem::create_directories(RunPath("evaluation/CylindricalCompositionProfile"));
    const std::filesystem::path path = RunPath("evaluation") /
        "CylindricalCompositionProfile" / ("axis_" + axis + ".csv");
    const bool writeHeader = IsEmptyOrMissing(path);
    LegacyOutput out;
    out.open(path, std::ios::app);
    out << std::setprecision(17);
    if (writeHeader) {
        out << "checkpoint_mcs;axis;axial_index;axial_coordinate;radial_bin;radial_coordinate;species;species_name;count;site_count;fraction\n";
    }
    for (int axial = 0; axial < axialLength; ++axial) {
        for (int radial = 0; radial < radialBins; ++radial) {
            const std::size_t cell = static_cast<std::size_t>(axial) * radialBins + radial;
            if (total[cell] == 0) continue;
            for (int s = 0; s < NSpecies; ++s) {
                out << StepCount << ';' << axis << ';' << axial << ';' << (0.5 * lc * axial) << ';'
                    << radial << ';' << (0.5 * lc * (radial + 0.5)) << ';' << s << ';'
                    << SpeciesName[s] << ';' << counts[s][cell] << ';' << total[cell] << ';'
                    << (static_cast<double>(counts[s][cell]) / static_cast<double>(total[cell])) << '\n';
            }
        }
    }
    out.close();
}

// Box-centred spherical-shell composition profile.  Shells are defined by
// Euclidean distance in stored half-grid coordinates and reported in lc/2 units.
void SystemClass::SphericalCompositionProfile() {
    const double cx = 0.5 * static_cast<double>(lx1 - 1);
    const double cy = 0.5 * static_cast<double>(ly1 - 1);
    const double cz = 0.5 * static_cast<double>(lz1 - 1);
    const int radialBins = std::max(1, static_cast<int>(std::floor(
        std::sqrt(cx * cx + cy * cy + cz * cz))) + 1);

    std::vector<long long> total(radialBins, 0);
    std::vector<std::vector<long long>> counts(NSpecies, std::vector<long long>(radialBins, 0));

    for (long i = 0; i < TotalAtoms; ++i) {
        const double dx = xpr[i] - cx;
        const double dy = ypr[i] - cy;
        const double dz = zpr[i] - cz;
        const int radial = static_cast<int>(std::floor(std::sqrt(dx * dx + dy * dy + dz * dz)));
        const int species = (this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
        if (radial < 0 || radial >= radialBins || species < 0 || species >= NSpecies) continue;
        ++total[radial];
        ++counts[species][radial];
    }

    std::filesystem::create_directories(RunPath("evaluation/SphericalCompositionProfile"));
    const std::filesystem::path path = RunPath("evaluation") /
        "SphericalCompositionProfile" / "profile.csv";
    const bool writeHeader = IsEmptyOrMissing(path);
    LegacyOutput out;
    out.open(path, std::ios::app);
    out << std::setprecision(17);
    if (writeHeader) {
        out << "checkpoint_mcs;radial_bin;radial_coordinate;species;species_name;count;site_count;fraction\n";
    }
    for (int radial = 0; radial < radialBins; ++radial) {
        if (total[radial] == 0) continue;
        for (int s = 0; s < NSpecies; ++s) {
            out << StepCount << ';' << radial << ';' << (0.5 * lc * (radial + 0.5)) << ';'
                << s << ';' << SpeciesName[s] << ';' << counts[s][radial] << ';' << total[radial] << ';'
                << (static_cast<double>(counts[s][radial]) / static_cast<double>(total[radial])) << '\n';
        }
    }
    out.close();
}

// XZ composition projection obtained by integrating lattice occupancy over Y.
// Each XZ bin reports species counts and fractions over all valid Y sites.
void SystemClass::ProjectedCompositionXZ() {
    const std::size_t cells = static_cast<std::size_t>(lx1) * lz1;
    std::vector<long long> total(cells, 0);
    std::vector<std::vector<long long>> counts(NSpecies, std::vector<long long>(cells, 0));

    for (long i = 0; i < TotalAtoms; ++i) {
        const int x = xpr[i];
        const int z = zpr[i];
        const int species = (this->*GetSpecies)(xpr[i], ypr[i], zpr[i]);
        if (x < 0 || x >= lx1 || z < 0 || z >= lz1 || species < 0 || species >= NSpecies) continue;
        const std::size_t cell = static_cast<std::size_t>(x) * lz1 + z;
        ++total[cell];
        ++counts[species][cell];
    }

    std::filesystem::create_directories(RunPath("evaluation/ProjectedCompositionXZ"));
    const std::filesystem::path path = RunPath("evaluation") /
        "ProjectedCompositionXZ" / "projection.csv";
    const bool writeHeader = IsEmptyOrMissing(path);
    LegacyOutput out;
    out.open(path, std::ios::app);
    out << std::setprecision(17);
    if (writeHeader) {
        out << "checkpoint_mcs;x_index;x_coordinate;z_index;z_coordinate;species;species_name;count;site_count;fraction\n";
    }
    for (int x = 0; x < lx1; ++x) {
        for (int z = 0; z < lz1; ++z) {
            const std::size_t cell = static_cast<std::size_t>(x) * lz1 + z;
            if (total[cell] == 0) continue;
            for (int s = 0; s < NSpecies; ++s) {
                out << StepCount << ';' << x << ';' << (0.5 * lc * x) << ';'
                    << z << ';' << (0.5 * lc * z) << ';' << s << ';' << SpeciesName[s] << ';'
                    << counts[s][cell] << ';' << total[cell] << ';'
                    << (static_cast<double>(counts[s][cell]) / static_cast<double>(total[cell])) << '\n';
            }
        }
    }
    out.close();
}
