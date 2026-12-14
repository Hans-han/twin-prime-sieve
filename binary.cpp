// Composite-only two-bin experiment, with exact integer thresholds.
// Compile with c++ -std=c++17 -O3 binary.cpp -o /tmp/binary
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <vector>

using U = std::uint32_t;
using Wide = std::uint64_t;

// ceil(2^(exponent / degree)). The two input powers never exceed 2^210.
U threshold(int exponent, int degree) {
    for (U n=2; ; ++n) {
        std::array<U, 10> limbs{};
        limbs[0]=1;
        for (int i=0; i<degree; ++i) {
            Wide carry=0;
            for (U &v : limbs) {
                Wide prod=Wide(v)*n+carry;
                v=U(prod);
                carry=prod>>32;
            }
        }
        for(int j=int(limbs.size())-1; j>exponent/32; --j)
            if(limbs[j]) return n;
        if(limbs[exponent/32]>>(exponent%32)) return n;
    }
}

struct Flags {
    std::vector<Wide> bits;
    explicit Flags(U limit):bits((limit>>7)+1) {}
    bool get(U n) const { return (bits[n>>7] >> ((n>>1)&63))&1; }
    void set(U n) { bits[n>>7] |= Wide(1)<<((n>>1)&63); }
};

int main() {
    const U limit=U(1)<<30;
    Flags composite(limit);
    composite.set(1);
    for (U p=3; p*p<=limit; p+=2)
        if(!composite.get(p))
            for(U n=p*p; n<=limit; n+=2*p) composite.set(n);
    std::puts("mode,s,x,lo,hi,control_total,control_high,hit_total,hit_high,control_probability,hit_probability");
    const int scales[] = {16,20,24,28,30};
    // ceil(exp(log(x)/(log log x)^2)), independently checked in Python.
    const U moving[] = {7,8,9,10,10};
    for(int m : {0,1}) for(int i=0;i<5;++i) {
        int s=scales[i];
        const U x=U(1)<<s, lo=m ? moving[i] : threshold(7*s,100), hi=m ? lo*lo : threshold(s,8);
        // lo >= 3 on all reported scales. Even composites are excluded.
        Wide control=0, high=0, hit=0, hit_high=0;
        constexpr U width=1u<<18;
        for(U start=1; start<x; start+=width){
            U stop=std::min(x,start+width);
            std::vector<unsigned char> state((stop-start+1)/2,2);
            for(U p=3; p<hi; p+=2) if(!composite.get(p)){
                U n=((start+p-1)/p)*p;
                if(!(n&1)) n+=p;
                for(;n<stop;n+=2*p) {
                    auto &slot=state[(n-start)/2];
                    if(p<lo) slot=0;
                    else if(slot) slot=1;
                }
            }
            for(U n=std::max(start,9u); n<stop; n+=2) {
                const auto flag=state[(n-start)/2];
                if(!flag || !composite.get(n)) continue;
                ++control;
                high+=flag==2;
                if(!composite.get(n-2)) {
                    ++hit;
                    hit_high+=flag==2;
                }
            }
        }
        std::printf("%s,%d,%u,%u,%u,%llu,%llu,%llu,%llu,%.12f,%.12f\n",m?"moving":"fixed",s,x,lo,hi,
            (unsigned long long)control,(unsigned long long)high,
            (unsigned long long)hit,(unsigned long long)hit_high,
            double(high)/control,double(hit_high)/hit);
    }
}
