// SPDX-License-Identifier: GPL-2.0-or-later
#include <NTL/BasicThreadPool.h>
#include <NTL/mat_ZZ_p.h>
#include "hypellfrob.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace NTL;
using Clock=std::chrono::steady_clock;

struct Pair { ZZ sum, last; };

static ZZ_p factorial_unit(long p,long m) {
    mat_ZZ_p constant,slope,products;
    constant.SetDims(1,1);
    slope.SetDims(1,1);
    slope[0][0]=1;
    std::vector<ZZ> intervals{ZZ(0),ZZ(m)};
    if (m<p-1) {
        intervals.emplace_back(m);
        intervals.emplace_back(p-1);
    }
    intervals.emplace_back(p);
    intervals.emplace_back(2*m);
    hypellfrob::hypellfrob_interval_products_wrapper(products,constant,slope,intervals);
    // (2m)!/(p (m!)²), with the factor p omitted from the numerator.
    ZZ_p unit=power(inv(ZZ_p(4)),m)/products[0][0];
    for (long j=1; j<products.NumCols(); ++j) unit*=products[0][j];
    return unit;
}

static ZZ_p short_unit(long p,long m) {
    const long h=(p-1)/2, full=p-1;
    ZZ_p numerator,denominator;
    if (m-h-1<full-m) {
        numerator=power(ZZ_p(4),h);
        if (h%2) numerator=-numerator;
        denominator=p+1;
        for (long k=h+2; k<=m; ++k) {
            numerator*=2*k-1;
            denominator*=2*k;
        }
    } else {
        numerator=power(inv(ZZ_p(4)),full);
        denominator=2*p-1;
        for (long k=m+1; k<=full; ++k) {
            numerator*=2*k;
            denominator*=2*k-1;
        }
    }
    return numerator/denominator;
}

static Pair query(long p,long m,const ZZ& p3,const ZZ& p5,bool shortcut) {
    ZZ_p::init(p3);
    const ZZ_p unit=shortcut?short_unit(p,m):factorial_unit(p,m);
    const ZZ_p term=power(unit,5), sum=power(ZZ_p(2*m+1),5)*term;
    return {p5*rep(sum),p5*rep(term)};
}

int main() {
    try {
        SetNumThreads(1);
        std::cout<<"p,m,method,trial,ms,sum,last_term\n"<<std::setprecision(12);
        long p,m,trials;
        while (std::cin>>p>>m>>trials) {
            if (p<11 || p>=(1L<<48) || !ProbPrime(ZZ(p),20) ||
                !(m==p-1 || m==p-4 || m==(p-1)/2+3) || trials<1)
                throw std::runtime_error("invalid prime, cutoff or trial count");
            const ZZ p3=power(ZZ(p),3), p5=p3*p*p;
            for (long trial=0; trial<trials; ++trial) {
                for (int offset=0; offset<2; ++offset) {
                    const bool shortcut=(trial+offset)%2;
                    const auto start=Clock::now();
                    const auto result=query(p,m,p3,p5,shortcut);
                    const auto elapsed=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
                    std::cout<<p<<','<<m<<','<<(shortcut?"ntl-shortcut":"harvey-factorial")<<','
                             <<trial<<','<<elapsed<<','<<result.sum<<','<<result.last<<'\n';
                }
            }
        }
        return !std::cin.eof();
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
