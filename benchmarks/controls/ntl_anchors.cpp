#include <NTL/ZZ_p.h>
#include <chrono>
#include <iomanip>
#include <iostream>

using namespace NTL;

static ZZ_p lucas(long n) {
    ZZ_p u(0), next(1);
    for (long bit = NumBits(n); bit-- > 0;) {
        const ZZ_p even = u * (2*next - 6*u);
        const ZZ_p odd = sqr(next) - sqr(u);
        if ((n>>bit)&1) {
            u=odd;
            next=6*odd-even;
        } else {
            u=even;
            next=odd;
        }
    }
    return u;
}

int main() {
    using Clock = std::chrono::steady_clock;
    std::cout << "p,cutoff,trial,sum,last_term,query_ms\n" << std::setprecision(12);
    long p, m;
    while (std::cin >> p >> m) {
        const long h=(p-1)/2, end=p-1;
        const long anchor=(m>h && end-m<m-h) ? end : h;
        if (p<3 || p >= (1L<<48) || m<0 || m>end || !ProbPrime(ZZ(p)))
            return 1;
        const ZZ modulus=ZZ(p)*p;
        const long chi=(p%8==1 || p%8==7) ? 1 : -1;
        for (int trial=0; trial<8; ++trial) {
            const auto start=Clock::now();
            ZZ_p::init(modulus);
            ZZ_p sum, term;
            if (anchor==h) {
                sum=chi;
                term=power(ZZ_p(2),h);
                if (h%2) term=-term;
            } else {
                sum=chi+lucas(p-chi);
                term=-p;
            }
            for (long j=anchor+1;j<=m;++j) {
                term=term*(4*j-2)/ZZ_p(8*j);
                sum+=term;
            }
            for (long j=anchor;j>m;--j) {
                sum-=term;
                term=term*(8*j)/ZZ_p(4*j-2);
            }
            const auto elapsed=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
            std::cout<<p<<','<<m<<','<<trial<<','<<rep(sum)<<','<<rep(term)<<','<<elapsed<<'\n';
        }
    }
}
