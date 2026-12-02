#pragma once

#include "RunDirectory.h"

#include <string>
#include <fstream>

class CalcClass : public RunDirectory {

    public:
        CalcClass();
        ~CalcClass();
        CalcClass(const CalcClass&) = delete;
        CalcClass& operator=(const CalcClass&) = delete;

        void Init(bool preservePriorEvaluation = true);
        void ReadSchedule();
        void PrepareCheckpointInputs();
        void PreserveEvaluation() const;
        long long* GetStepData(int i);
        int Str2Int (const std::string &str);
        double Str2Double (const std::string &str);
        void AddCalcData(long long* SystemData, int i);
        void PrepareCalcData();
        void PublishCalcData();

        long long* Recorded = nullptr;
        std::string SystemID;
        long long **CalcData = nullptr;
        int RecordCount = 0, RecordNumber = 0, ColumnParam = 0;

    protected:
        int NSpecies;
        const double lc=0.4338;
};
