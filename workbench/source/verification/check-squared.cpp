#include <gmpxx.h>
#include <chrono>
#include <iostream>
#include <vector>

int main() {
    using U = unsigned long;
    const mpz_class p(1000000007UL), modulus = p*p*p;
    constexpr U m=10000000, width=4096;
    auto start=std::chrono::steady_clock::now();
    std::vector<mpz_class> prefix(width+1), inverse(width);
    mpz_class u=1, sum=1, back, factor;
    for(U first=1;first<=m;first+=width){
        const U length=std::min(width,m-first+1);
        prefix[0]=1;
        for(U j=0;j<length;j++){
            const U k=first+j;
            prefix[j+1]=prefix[j]*(2*k)%modulus;
        }
        if(!mpz_invert(back.get_mpz_t(),prefix[length].get_mpz_t(),modulus.get_mpz_t()))return 1;
        for(U j=length;j-->0;){
            inverse[j]=back*prefix[j]%modulus;
            back=back*(2*(first+j))%modulus;
        }
        for(U j=0;j<length;j++){
            factor=(2*(first+j)-1)*inverse[j]%modulus;
            u=u*factor*factor%modulus;
            sum+=u;
            if(sum>=modulus)sum-=modulus;
        }
    }
    const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout << "GMP direct: " << sum << " " << u << " " << elapsed << " s\n";
    return (sum.get_str()=="110102643732679237890046731" && u.get_str()=="361060315807793753535656105")?0:1;
}
