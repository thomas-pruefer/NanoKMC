#include "../src/FccCountExchangeTable.h"

#include <filesystem>
#include <iostream>
#include <iterator>

namespace fs = std::filesystem;

void check(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

void checkExtremeEnergies() {
    for (int n = 3; n <= 5; ++n) {
        std::vector<double> energies(n * n, 0.);
        auto set = [&](int a, int b, double value) {
            energies[a*n+b] = energies[b*n+a] = value;
        };
        const double huge = std::ldexp(1.0, 70);
        set(0, 1, 1.);
        set(1, 1, 1.);
        set(1, n-1, huge);
        FccCountExchangeTable table;
        table.initialize(n, energies, 1.);
        const int key = table.weight(0) - table.weight(1);
        const auto uphill = metropolis::threshold(std::exp(-1.0));
        check(table.lookup(0, 1, key) == uphill, "absent high-energy species changed the cutoff");
        check(table.lookup(1, 0, -key) == uphill, "endpoint ordering changed the cutoff");
        check(table.lookup(0, 1, -key) == metropolis::always, "reverse swap did not accept");

        // For d=(1,-1,0,...), Delta = 2 E01 - E00 - E11.
        // Here the two enormous like-species terms cancel exactly, leaving 1.
        set(0, 0, huge);
        set(1, 1, -huge);
        set(0, 1, .5);
        table.initialize(n, energies, 1.);
        check(table.lookup(0, 1, key) == uphill, "loss of unit-scale energy during cancellation");
    }
}

void checkExample(const fs::path& input, const fs::path& scratch) {
    FccCountExchangeTable table;
    table.load(3, input.string());
    int reached = 0;
    for (int a = 0; a < 3; ++a) {
        for (int b = a+1; b < 3; ++b) {
            for (int d0 = -7; d0 <= 7; ++d0) {
                for (int d1 = -7; d1 <= 7; ++d1) {
                    const int d2 = -d0 - d1;
                    if (std::abs(d0) + std::abs(d1) + std::abs(d2) > 14) continue;
                    double p = 0.5;
                    if (a == 0 && b == 1) {
                        if (d2 > 0) p = 0.75;
                        if (d2 < 0) p = 0.25;
                    }
                    const auto cutoff = metropolis::threshold(p);
                    const int key = d0 * table.weight(0) + d1 * table.weight(1);
                    check(table.lookup(a, b, key) == cutoff, "wrong entry for example");
                    check(table.lookup(b, a, -key) == cutoff, "wrong reverse-endpoint entry for example");
                    ++reached;
                }
            }
        }
    }
    check(reached == 507, "wrong reachable count total");
    check(fs::create_directory(scratch), "scratch path must be new");
    std::ifstream original(input);
    const std::string complete((std::istreambuf_iterator<char>(original)), {});

    auto expectError = [&](const std::string& name, const std::string& contents, const std::string& expected) {
        const fs::path path = scratch / (name + ".dat");
        std::ofstream(path) << contents;
        try {
            table.load(3, path.string());
        } catch (const std::invalid_argument& error) {
            check(std::string(error.what()).find(expected) != std::string::npos, error.what());
            check(table.lookup(0, 1, -1) == metropolis::threshold(0.75), "failed reload altered valid table");
            return;
        }
        throw std::runtime_error("invalid table accepted: " + name);
    };
    expectError("missing", "0 1 0 0 0\n", "missing reachable");
    expectError("duplicate", complete + "\n0 2 3 -1 1\n", "duplicate");
    expectError("impossible", "0 2 -4 -5 1\n", "unreachable");
    expectError("orientation", "1 0 1 -1 0.5\n", "exchange pair");
    expectError("fractional_count", "0 1 0 1.5\n", "count difference");
    expectError("out_of_range", "0 1 0 0 1.2\n", "exchange probability in [0,1]");
    expectError("nan", "0 1 0 0 NaN\n", "finite numeric value");
    expectError("extra", "0 1 0 0 1 0\n", "unexpected fields");
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: test_fcc_count_exchange_table GENERATED_EXAMPLE NEW_CHECK_DIRECTORY\n";
        return 2;
    }
    try {
        checkExtremeEnergies();
        checkExample(argv[1], argv[2]);
        std::cout << "Passed 507 custom rows in both endpoint orders, 8 malformed input cases, "
                     "and 2 extreme-energy fixtures at each of S=3,4,5.\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
