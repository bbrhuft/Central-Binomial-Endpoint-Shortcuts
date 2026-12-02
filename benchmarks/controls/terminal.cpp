// SPDX-License-Identifier: GPL-2.0-or-later
#include <NTL/BasicThreadPool.h>
#include <NTL/mat_ZZ_p.h>
#include "hypellfrob.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace NTL;
using Clock = std::chrono::steady_clock;

struct Pair { ZZ sum, last; };

static Pair evaluate(long p, long family, bool use_interval, const ZZ& modulus) {
    ZZ_p::init(modulus);
    const long m=p-1, divisor=family==2 ? 8 : 4;
    ZZ_p unit=power(inv(conv<ZZ_p>(divisor)),m);
    if (use_interval) {
        // Compute (p+1)...(2p-1)/(p-1)! with two scalar intervals.
        mat_ZZ_p constant, slope, products;
        constant.SetDims(1,1);
        slope.SetDims(1,1);
        slope[0][0]=1;
        const std::vector<ZZ> intervals{ZZ(0),ZZ(m),ZZ(p),ZZ(2*p-1)};
        hypellfrob::hypellfrob_interval_products_wrapper(products,constant,slope,intervals);
        unit*=products[0][1]/products[0][0];
    }
    ZZ_p multiplier(1);
    if (family==1) {
        const ZZ_p k=conv<ZZ_p>(m);
        multiplier+=k*(17+3*k)/conv<ZZ_p>(15);
    }
    return {p*rep(unit*multiplier),p*rep(unit/conv<ZZ_p>(2*p-1))};
}

int main() {
    try {
        SetNumThreads(1);
        std::cout<<"p,family,method,trial,ms,sum,last_term\n"<<std::setprecision(12);
        long p, family;
        while (std::cin>>p>>family) {
            if (p<=5 || p>=(1L<<48) || family<0 || family>2 || !ProbPrime(ZZ(p),20))
                throw std::runtime_error("invalid input for benchmark");
            const ZZ modulus=power(ZZ(p),3);
            for (int trial=0; trial<8; ++trial) {
                for (int offset=0; offset<2; ++offset) {
                    const bool interval=(trial+offset)%2;
                    const auto begin=Clock::now();
                    const auto values=evaluate(p,family,interval,modulus);
                    const auto elapsed=std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
                    std::cout<<p<<','<<family<<','<<(interval?"harvey-terminal":"ntl-formula")
                             <<','<<trial<<','<<elapsed<<','<<values.sum<<','<<values.last<<'\n';
                }
            }
        }
        if (!std::cin.eof()) throw std::runtime_error("invalid query");
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
