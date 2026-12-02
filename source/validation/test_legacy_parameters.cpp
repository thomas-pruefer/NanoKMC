// SPDX-FileCopyrightText: 2026 Thomas Prüfer
// SPDX-License-Identifier: BSD-3-Clause

#include "RunDirectory.h"

#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    RunDirectory reader;
    reader.SetRunDirectory(argv[1]);
    struct Case {
        const char* key;
        const char* expected;
        bool present;
    };
    const Case cases[] = {
        {"Seed", "13", true}, {"Missing", "-1", false}, {"Sentinel", "-1", true},
        {"Empty", "", true}, {"EmptyQuoted", "", true}, {"Quoted", " two words ", true},
        {"Tail", "no terminator", true}, {"DisallowedSpace", "-1", false},
        {"LiteralQuote", "\"a", true}, {"IntegerPrefix", "-1", false}
    };
    for (const auto& test : cases) {
        bool found = !test.present;
        const auto value = reader.InputParam(test.key, "legacy_parameters.in", &found);
        if (value != test.expected || found != test.present ||
            reader.InputParam(test.key, "legacy_parameters.in") != value) {
            std::cerr << "Unexpected legacy parameter result for " << test.key << '\n';
            return 1;
        }
    }
    bool found = true;
    if (reader.InputParam("Seed", "intentionally_absent.in", &found) != "-1" || found) return 1;
    std::cout << "Legacy input grammar and missing-key conventions passed\n";
}
