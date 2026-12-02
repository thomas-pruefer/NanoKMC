#pragma once

#include "RunDirectory.h"
#include "PhaseProfile.h"

#include <iostream>
#include <fstream>
#include <stdlib.h>
#include <math.h>
#include <sstream>
#include <time.h>
#include <stdio.h>
#include <string.h>
#include <cstring>
#include <chrono>
#include <iomanip>
#include <random>
#include <limits>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <typeinfo>
#include <vector>

class SystemClass : public RunDirectory {

    public:
        SystemClass();
        virtual ~SystemClass();
        void RunMC(long long* in);
        // The modern driver keeps one live system across all union targets.
        void SetScheduledObservations() { scheduledObservations = true; }
        void AdvanceTo(unsigned long long target);
#ifdef NANOKMC_COMPONENT_PROFILE
        void ValidateProfileTrial(nkprofile::Mode mode) const { CheckedProfileTrial(mode); }
        void ConfigureProfile(const std::string& mode, std::uint32_t seed);
        template<class Operation>
        void ProfileOutput(long long target, const char* name, Operation operation) {
            if (!profile_) { operation(); return; }
            const auto syncStart = EvolutionWallSecondsCumulative;
            const auto begin = nkprofile::Clock::now();
            operation();
            const auto elapsed = std::chrono::duration<double>(nkprofile::Clock::now()-begin).count();
            profile_->boundary(target,name,elapsed,EvolutionWallSecondsCumulative-syncStart);
        }
#endif
        struct WorkCounts {
            unsigned long long selected = 0;
            long long accepted = 0, probabilities = 0, inactive = 0, updates = 0;
        };
        WorkCounts Work() const;
        void ObserveScalars(unsigned long long target, const WorkCounts& previous, int record) const;
        void WriteFrame(std::ostream& output);
        void SaveRestart(unsigned long long target, int record);

        // A recorded schedule row can replace the solver and inherit its draw
        // position. Ordinary callers omit previousRow and start a fresh run.
        void Init(long long* SystemInit, int ColumnParam,
                  std::unique_ptr<SystemClass> previousRow = nullptr);
        virtual void Zip();
        long long* GetStepData();
        void RunEval(long long* in);
        unsigned long long BondNumber = 0;
        int lx1 = 0, ly1 = 0, lz1 = 0, lx, ly, lz, nx, ny, nz;
        // RunMC resets these at each legacy record. Scheduled observations subtract successive
        // snapshots. Partial-Filter initialization already makes probability evaluations.
        unsigned long long NJumps = 0;
        long long NAccepted = 0;
        long long BenchmarkProbabilityEvaluationCount = 0;
        long long BenchmarkInactiveRejectedCount = 0;
        long long BenchmarkActiveTableUpdateCount = 0;
        long TotalAtoms, *AtomNumber = nullptr;
        // Packed storage uses 1, 2 or 4 bits per site. Filtered solvers synchronize
        // this legacy view from their live fixed-site labels when a packed view is requested.
        unsigned long long ***git = nullptr;
        unsigned long long StepCount = 0;
        unsigned long long LongOne=1, LongTwo=2, LongThree=3, LongZero=0,
                           Long15=15, LongN=std::numeric_limits<unsigned long long>::max();
        long long *StepData = nullptr;
        void logging(std::string txt);

    protected:
        virtual void JumpAttempt() = 0;
        using ProfileTrial = void (*)(SystemClass&);
#ifdef NANOKMC_COMPONENT_PROFILE
        // A binding covers precisely its declared implementation. A subclass may
        // replace JumpAttempt, so inheriting its parent's binding is insufficient.
        template<class Owner> void RequireProfileTrialOwner() const {
            if (typeid(*this) != typeid(Owner))
                throw std::runtime_error("Profiling requires a matching trial binding for this concrete solver");
        }
        virtual ProfileTrial BindProfileTrial(nkprofile::Mode) const {
            throw std::runtime_error("Profiling requires a matching trial binding for this concrete solver");
        }
        ProfileTrial CheckedProfileTrial(nkprofile::Mode mode) const;
        virtual void AdvanceExactClockSummary(unsigned long long target, ProfileTrial) { AdvanceExactClock(target); }
        virtual void AdvanceExactClockDetailed(unsigned long long target, ProfileTrial) { AdvanceExactClock(target); }
        bool DerivesFccBinaryWork() const noexcept;
#endif
        template<nkprofile::Mode M>
        void Trial(ProfileTrial boundTrial) {
            if constexpr (M == nkprofile::Mode::Off) JumpAttempt();
            else boundTrial(*this);
        }
        template<nkprofile::Mode M> void AdvanceSegment(unsigned long long target, ProfileTrial boundTrial);
        virtual double MCSIncrementPerAttempt() const = 0;
        virtual bool RecomputeMCSIncrementEveryAttempt() const;
        virtual void ConfigureAttemptClock(const std::string& mode);
        virtual void AdvanceExactClock(unsigned long long) {}
        virtual void SaveAttemptCheckpoint() {}
        void InitializeRandom(std::uint64_t seed);
        template<nkprofile::Mode M = nkprofile::Mode::Off>
        std::uint64_t RandomIndex(std::uint64_t upperExclusive);
        template<nkprofile::Mode M = nkprofile::Mode::Off>
        double RandomUnit();
        template<nkprofile::Mode M = nkprofile::Mode::Off>
        bool RandomAccept(double probability);
        virtual void SysZip();
        std::string GetBitfileName(unsigned long n);
        void LoadBitfile(unsigned long checkpoint);
        virtual void InitSubSys();
        virtual void DetermineBonds() = 0;
        virtual void DistributeAtoms();
        int xyz2nn(int i);
        void SaveBitFile(unsigned long n);
        void InputSystem();
        void ConfigureDimensions();
        static int PeriodicNext(int coordinate, int last) {
            return coordinate == last ? 0 : coordinate + 1;
        }
        static int PeriodicPrevious(int coordinate, int last) {
            return coordinate == 0 ? last : coordinate - 1;
        }
        virtual void EvalStep();
        virtual void FinishEvolutionInterval() {}
        virtual void EvalSysStep(unsigned long long n);
        void EvalClustDist(unsigned long long n);
        bool scheduledObservations = false;
        // Seconds inside timed AdvanceSegment calls in this process. Starts afresh on restart.
        double AdvanceWallSecondsCumulative = 0.0;
        virtual void CopyOccupationFrame(std::vector<unsigned char>& frame) const;
        void SynchronizeLegacyView();
        void BenchmarkEvaluation(unsigned long long target, WorkCounts counts, int record, long long cpuMs) const;
        virtual unsigned long long CountUnequalBenchmarkBonds() const;
        virtual int BenchmarkDegree() const { return 12; }
        virtual bool BenchmarkUsesFcc() const { return true; }
        void count_erase(unsigned long long aa, unsigned long long bb, unsigned long long cc, int s, int sn);
        void top(unsigned long long x, unsigned long long y, unsigned long long z, int s, int sn);
        double Str2Double (const std::string &str);
        int Str2Int (const std::string &str);
        std::uint64_t Str2UInt64(const std::string &str);
        virtual double DistributionFunction(double x, double y, double z, int l) = 0;
        void WriteRasmol (std::string rfile);
        void WriteBlenderSimple (std::string rfile);
        void WriteOnefileRasmol (std::string rfile);
        void WriteCSV (std::string rfile);
        // Generic spatial-composition observables.  These routines operate on
        // the current lattice checkpoint and emit self-describing tidy CSVs.
        void AxialCompositionProfile();
        void CylindricalCompositionProfile();
        void SphericalCompositionProfile();
        void ProjectedCompositionXZ();
        void CountAtoms();
        void SetSpecies16S(int x, int y, int z, unsigned long long  s);
        void SetSpecies4S(int x, int y, int z, unsigned long long s);
        void SetSpecies2S(int x, int y, int z, unsigned long long s);
        struct ClusterHistogram {
            static constexpr int BinCount = 1000;
            std::uint64_t components[BinCount]{};
            std::uint64_t directedBonds[BinCount]{};
            std::uint64_t clusteredSites[BinCount]{};

            void AddComponent(int size, std::uint64_t bondCount, std::uint64_t siteCount) {
                const int sizeBin = (size - 1) / 10;
                const int bin = sizeBin < BinCount ? sizeBin : BinCount - 1;
                ++components[bin];
                directedBonds[bin] += bondCount;
                clusteredSites[bin] += siteCount;
            }
        };
        void CalcClustDist(int s, int sn, ClusterHistogram& histogram);
        std::string Int2Str (int n);
        int CheckFreedom (int x, int y, int z);
        virtual void CodeCalculation();
        void ExchangeSites(int x, int y, int z, int xn, int yn, int zn, int s, int sn);

        int cubx = 0, cuby = 0, cubz = 0;
        // CountAtoms and DistributeAtoms initialize coordinates in fixed-site order.
        // On a tracked ExchangeSites path, xpr/ypr/zpr subsequently give each particle's
        // current coordinates. Fixed-site frame output uses site order throughout.
        int *xpr = nullptr, *ypr = nullptr, *zpr = nullptr;
        // Each occupied tracking-grid entry in xyzpointer borrows an element of the owned npr array.
        bool trackParticleIdentity = true;
        unsigned long ****xyzpointer = nullptr, *npr = nullptr;
        virtual void ConfigureTracking(const std::string& mode);
        std::string boxCheckpointSignature, EvalParam, SysEvalParam, *SpeciesName = nullptr;
        double kT, lc, Ea;
        std::fstream Logfile;
        int kk;
        std::unique_ptr<int[]> atx, aty, atz;
        char st2[255];
        int RecordCount;
        // Fractional remainder of the common MCS clock. StepCount stores whole MCS.
        double MCStepAccount = 0.0;
        // Seconds of advancement, frame materialization and legacy-view synchronization.
        // Exact restart restores this total. ProfileOutput measures nested synchronization by difference.
        double EvolutionWallSecondsCumulative = 0.0;
        std::stringstream txtstream;
        double time1, tstart, dev;
        int NSpecies;
        void (SystemClass::*SetSpecies)(int, int, int, unsigned long long);
        int (SystemClass::*GetSpecies)(int, int, int) const;

        std::size_t pos=-1;
        std::string *SpeciesColor = nullptr;
        int *RasmolSpeciesPlot = nullptr;

        struct RunRandomStream {
            std::mt19937_64 engine;
            std::optional<std::uint64_t> seed;
        };
        RunRandomStream randomStream;
#ifdef NANOKMC_COMPONENT_PROFILE
        std::unique_ptr<nkprofile::Collector> profile_;
        nkprofile::Native ProfileNative() const {
            return {NJumps,static_cast<std::uint64_t>(NAccepted),
                    static_cast<std::uint64_t>(BenchmarkProbabilityEvaluationCount),
                    static_cast<std::uint64_t>(BenchmarkInactiveRejectedCount),
                    static_cast<std::uint64_t>(BenchmarkActiveTableUpdateCount)};
        }
#endif

        inline unsigned long long xyz2cubxyz2S(unsigned long long xyz) const {return (xyz>>LongTwo);}
        inline unsigned long long xyz2bi2S(unsigned long long x,unsigned long long y,unsigned long long z) const {return((x & 3)+4*(y & 3)+16*(z & 3));}
        inline unsigned long long xyz2cubxyz4S(unsigned long long xyz) const {return (xyz>>LongTwo);}
        inline unsigned long long xyz2bi4S(unsigned long long x,unsigned long long y,unsigned long long z) const {return((x & 3)-(((y ^ z) & LongOne))+4*(y & 3)+16*(z & 3));}

        inline unsigned long long xyz2cubyz16S(unsigned long long xyz) const {return (xyz>>LongTwo);}
        inline unsigned long long xyz2cubx16S(unsigned long long xyz) const {return (xyz>>LongOne);}
        inline unsigned long long xyz2bi16S(unsigned long long, unsigned long long y, unsigned long long z) const {return(4*(y & 3)+16*(z & 3));}
        inline int GetSpecies16S(int x, int y, int z) const {
            return (((Long15<<(xyz2bi16S(x, y, z))) & git[xyz2cubx16S(x)][xyz2cubyz16S(y)][xyz2cubyz16S(z)])>>(xyz2bi16S(x, y, z)));
        }

        inline int GetSpecies4S(int x, int y, int z) const {return ((LongThree<<(xyz2bi4S(x, y, z))) & git[xyz2cubxyz4S(x)][xyz2cubxyz4S(y)][xyz2cubxyz4S(z)])>>(xyz2bi4S(x, y, z));}
        inline int GetSpecies2S(int x, int y, int z) const {return ((LongOne<<(xyz2bi2S(x, y, z))) & git[xyz2cubxyz2S(x)][xyz2cubxyz2S(y)][xyz2cubxyz2S(z)])>>(xyz2bi2S(x, y, z));}
};
