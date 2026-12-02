// Optional cross-check against the accepted public source, built separately from NanoKMC.
#include "FccExchangeProbabilities.h"
#include <iostream>

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const auto table = FccExchangeProbabilities::read(argv[1]);
    for (int q = 0; q <= 18; ++q)
        for (int d = -7; d <= 7; ++d)
            std::cout << q << ',' << d << ',' << table(q, d) << '\n';
}
