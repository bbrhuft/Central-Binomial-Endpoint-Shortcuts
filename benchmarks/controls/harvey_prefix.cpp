// SPDX-License-Identifier: GPL-2.0-or-later
#include <NTL/BasicThreadPool.h>
#include <NTL/mat_ZZ_p.h>
#include <NTL/version.h>
#include "upstream/hypellfrob.h"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

using Clock = std::chrono::steady_clock;
using NTL::ZZ;
using NTL::ZZ_p;
using NTL::mat_ZZ_p;

double milliseconds(Clock::time_point start, Clock::time_point end) {
    return std::chrono::duration<double, std::milli>(end - start).count();
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--version") {
        std::cout << "NTL " << NTL_VERSION << '\n';
        return 0;
    }
    if (argc != 1) return 2;
    NTL::SetNumThreads(1);
    std::cout << "p,precision,cutoff,trial,sum,last_term,kernel_ms,query_ms\n"
              << std::setprecision(12);
    try {
        ZZ p, cutoff, numerator, denominator;
        long precision, trials;
        while (std::cin >> p >> precision >> cutoff >> numerator >> denominator >> trials) {
            if (p < 3 || !NTL::ProbPrime(p, 20) || precision < 1 || precision > 7
                || cutoff < 0 || cutoff >= p || denominator <= 0
                || NTL::GCD(p, denominator) != 1 || trials < 1)
                throw std::runtime_error("expected an odd prime, precision 1–7, cutoff < p, and a unit weight denominator");

            ZZ modulus;
            NTL::power(modulus, p, precision);
            for (long trial = 0; trial < trials; ++trial) {
                const auto start = Clock::now();
                ZZ_p::init(modulus);
                mat_ZZ_p constant, slope, product;
                constant.SetDims(2, 2);
                slope.SetDims(2, 2);

                // For z=u/v, the row (a,S) advances by M(k)/(v*k).
                // M(k) has first row (u*(4*k-2),u*(4*k-2)) and second row (0,v*k).
                constant[0][0] = constant[0][1] = NTL::conv<ZZ_p>(-2 * numerator);
                slope[0][0] = slope[0][1] = NTL::conv<ZZ_p>(4 * numerator);
                slope[1][1] = NTL::conv<ZZ_p>(denominator);
                const std::vector<ZZ> interval{ZZ(0), cutoff};
                const auto kernel_start = Clock::now();
                if (cutoff == 0) NTL::ident(product, 2);
                else hypellfrob::hypellfrob_interval_products_wrapper(product, constant, slope, interval);
                const ZZ_p inverse = inv(product[1][1]);
                const ZZ last = rep(product[0][0] * inverse);
                const ZZ sum = rep(1 + product[0][1] * inverse);
                const auto end = Clock::now();
                std::cout << p << ',' << precision << ',' << cutoff << ',' << trial << ','
                          << sum << ',' << last << ',' << milliseconds(kernel_start, end) << ','
                          << milliseconds(start, end) << '\n';
            }
        }
        if (!std::cin.eof()) throw std::runtime_error("invalid query");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
