// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <filesystem>
#include <fstream>
#include <stdexcept>

// Legacy observers check each requested file, including failures detected
// only when the final buffered writes are flushed by close().
class LegacyOutput : public std::ofstream {
public:
    void open(const std::filesystem::path& path, std::ios::openmode mode) {
        path_ = path;
        std::ofstream::open(path, mode);
        if (!*this) throw std::runtime_error("Could not open requested output: " + path_.string());
    }
    void close() {
        std::ofstream::close();
        if (!*this) throw std::runtime_error("Could not finish writing requested output: " + path_.string());
    }
private:
    std::filesystem::path path_;
};
