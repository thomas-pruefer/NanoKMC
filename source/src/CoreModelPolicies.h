#pragma once

#include "NanoKMCError.h"
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

[[noreturn]] inline void CoreModelInputError(const std::string& source, const std::string& message) {
    throw NanoKMCError(source + ": " + message);
}

inline bool NextModelRow(std::istream& input, std::istringstream& fields) {
    std::string line;
    while (std::getline(input, line)) {
        line = line.substr(0, line.find('#'));
        if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
        fields.clear();
        fields.str(line);
        return true;
    }
    return false;
}

// Empty means all unlike pairs may exchange. An explicit mask is symmetric
// because this policy describes a reversible undirected exchange channel.
inline std::vector<unsigned char> ReadExchangeMask(const std::string& filename, int species) {
    if (filename == "-1") return {};
    std::ifstream input(filename);
    if (!input) CoreModelInputError(filename, "cannot open exchange mask");
    std::vector<unsigned char> mask(static_cast<std::size_t>(species) * species);
    bool restricted = false;
    std::istringstream fields;
    for (int a = 0; a < species; ++a) {
        if (!NextModelRow(input, fields)) CoreModelInputError(filename, "missing mask row");
        for (int b = 0; b < species; ++b) {
            std::string token;
            if (!(fields >> token) || (token != "0" && token != "1"))
                CoreModelInputError(filename, "expected 0 or 1 for each mask entry");
            const int value = token == "1";
            if (a == b && value) CoreModelInputError(filename, "diagonal mask entries must be zero");
            if (a > b && mask[b * species + a] != value)
                CoreModelInputError(filename, "exchange mask must be symmetric");
            mask[a * species + b] = static_cast<unsigned char>(value);
            if (a != b && !value) restricted = true;
        }
        fields >> std::ws;
        if (!fields.eof()) CoreModelInputError(filename, "too many entries in mask row");
    }
    if (NextModelRow(input, fields) || input.bad()) CoreModelInputError(filename, "invalid mask length");
    return restricted ? mask : std::vector<unsigned char>{};
}
