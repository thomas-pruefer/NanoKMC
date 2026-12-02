// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include "NanoKMCError.h"
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>

// Allocated only for accepted-exchange tracking. Output is chronological even
// when different trials round to the same floating-point clock coordinate.
class AcceptedExchangeLog {
public:
    explicit AcceptedExchangeLog(const std::filesystem::path& file) {
        if (std::filesystem::exists(file))
            throw NanoKMCError("Accepted-event destination already exists: " + file.string());
        out_.open(file, std::ios::out | std::ios::binary);
        out_ << "sequence,attempt,mcs,first_site,second_site,first_before,second_before,first_after,second_after\n"
             << std::setprecision(17);
        flush();
    }

    void accept(std::uint64_t attempt, double mcs, std::uint32_t first, std::uint32_t second,
                int firstBefore, int secondBefore) {
        buffer_[used_++] = {attempt, mcs, first, second, firstBefore, secondBefore};
        if (used_ == buffer_.size()) drain();
    }

    void flush() {
        drain();
        out_.flush();
        check();
    }

    void close() {
        drain();
        out_.close();
        check();
    }

private:
    struct Event {
        std::uint64_t attempt;
        double mcs;
        std::uint32_t first, second;
        int firstBefore, secondBefore;
    };

    void drain() {
        for (std::size_t i = 0; i < used_; ++i) {
            const auto& e = buffer_[i];
            out_ << ++sequence_ << ',';
            if (e.attempt) out_ << e.attempt;
            out_ << ',' << e.mcs << ',' << e.first << ',' << e.second << ','
                 << e.firstBefore << ',' << e.secondBefore << ',' << e.secondBefore << ',' << e.firstBefore << '\n';
        }
        check();
        used_ = 0;
    }

    void check() const {
        if (!out_) throw NanoKMCError("Failed to complete accepted-event output.");
    }

    std::ofstream out_;
    std::uint64_t sequence_ = 0;
    std::array<Event, 256> buffer_;
    std::size_t used_ = 0;
};
