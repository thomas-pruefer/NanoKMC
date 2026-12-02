// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include "ExchangeTableValues.h"
#include "NanoKMCError.h"

#include <charconv>
#include <cmath>
#include <limits>
#include <string_view>

namespace legacy_number {

// InputParam also permits quoted values containing surrounding whitespace.
inline std::string_view trimmed(std::string_view text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == text.npos) return {};
    return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
}

inline int decimalInteger(std::string_view token, const std::string& original) {
    if (!token.empty() && token.front() == '+') {
        token.remove_prefix(1);
        if (token.empty() || token.front() == '-') throw NanoKMCError("Invalid integer: " + original);
    }
    if (token.empty()) throw NanoKMCError("Invalid integer: " + original);
    int value{};
    const auto end = token.data() + token.size();
    const auto parsed = std::from_chars(token.data(), end, value);
    if (parsed.ec != std::errc{} || parsed.ptr != end) throw NanoKMCError("Invalid integer: " + original);
    return value;
}

inline int integer(const std::string& original) {
    const auto token = trimmed(original);
    const auto mark = token.find('D');
    int value = decimalInteger(token.substr(0, mark), original);
    if (mark == token.npos) return value;
    int exponent = decimalInteger(token.substr(mark + 1), original);
    // A nonzero int can take at most ten steps before success or a range error.
    while (value && exponent > 0) {
        if (value > std::numeric_limits<int>::max() / 10 || value < std::numeric_limits<int>::min() / 10)
            throw NanoKMCError("Integer out of range: " + original);
        value *= 10;
        --exponent;
    }
    while (value && exponent < 0) {
        if (value % 10) throw NanoKMCError("Non-integral integer parameter: " + original);
        value /= 10;
        ++exponent;
    }
    return value;
}

inline double real(const std::string& original) {
    const std::string token(trimmed(original));
    try {
        const auto mark = token.find('D');
        if (mark == token.npos) return ExchangeTableValues::finiteNumber(token);
        // Validate the complete decimal and exponent before reproducing the
        // legacy D calculation. Use direct conversion at scale under/overflow.
        const double direct = ExchangeTableValues::runThermalEnergy(token);
        const double mantissa = ExchangeTableValues::finiteNumber(token.substr(0, mark));
        const int exponent = decimalInteger(std::string_view(token).substr(mark + 1), original);
        const double scale = std::pow(10.0, exponent);
        if (!std::isnormal(scale)) return direct;
        const double value = mantissa * scale;
        return std::isfinite(value) && (value != 0.0 || direct == 0.0) ? value : direct;
    } catch (const std::invalid_argument&) {
        throw NanoKMCError("Invalid number: " + original);
    }
}

} // namespace legacy_number
