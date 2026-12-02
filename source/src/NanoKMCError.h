// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <stdexcept>

// Fatal for the current run. CLI and session drivers report this after unwinding.
class NanoKMCError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};
