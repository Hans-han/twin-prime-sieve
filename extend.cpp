// Segmented sieve for 6k-1,6k+1. C++17, using unsigned 128-bit arithmetic.
// Example: ./extend 34 36 4 expansion
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using U = std::uint64_t;
using I = std::uint32_t;
using Byte = std::uint8_t;

constexpr I W = 65536;
constexpr I LIMIT = 4096;
struct Totals {
    // Bits 0..3 count left hits and bits 4..7 count right hits.
    std::array<U,256> joint{};
    std::array<std::array<U,3>,LIMIT> removed{};
    void add(const Totals& b) {
        for (I i=0; i<256; ++i) joint[i]+=b.joint[i];
        for (I i=0; i<LIMIT; ++i)
            for (I j=0; j<3; ++j) removed[i][j]+=b.removed[i][j];
    }
};

struct Strike {
    I p, off_l, off_r;
    U first;
};

std::vector<I> primes(U x) {
    I m=0;
    while (U(m+1)*(m+1)<=x) ++m;
    std::vector<Byte> skip(m+1);
    std::vector<I> ps;
    for (I p=2; p<=m; ++p) {
        if (skip[p]) continue;
        if (p>=5) ps.push_back(p);
        for (U j=U(p)*p; j<=m; j+=p) skip[j]=1;
    }
    return ps;
}

void range(U lo, U end, const std::vector<I>& ps, Totals& result) {
    if (lo>=end) return;
    std::vector<Strike> strikes;
    for (I p:ps) {
        // u is such that 6*u = 1 mod p. Activate at ceil((p^2-1)/6).
        const I u=(p%6==5 ? p+1 : 5*p+1)/6;
        const U first=(U(p)*p-1)/6;
        if (first>=end) break;
        const U base=lo+((std::max(first,lo)-lo)/W)*W;
        const U start=std::max(first,base);
        const I rest=start%p, shift=start-base;
        strikes.push_back({p,shift+(u+p-rest)%p,shift+(2*p-u-rest)%p,first});
    }
    I active=0;
    std::vector<Byte> h(W);
    std::vector<std::uint16_t> least(W);
    for (;lo<end;lo+=W) {
        const I n=std::min<U>(W,end-lo);
        std::fill_n(h.data(),n,0);
        std::fill_n(least.data(),n,0);
        while (active<strikes.size() && strikes[active].first<lo+n) ++active;
        // Process small factors in reverse order. Last write gives the least.
        for (I j=active;j>0;--j) {
            auto& q=strikes[j-1];
            I p=q.p, a=q.off_l, b=q.off_r;
            if (p<LIMIT) {
                for (;a<n;a+=p) { ++h[a]; least[a]=p; }
                for (;b<n;b+=p) { h[b]+=16; least[b]=p; }
            } else {
                for (;a<n;a+=p) ++h[a];
                for (;b<n;b+=p) h[b]+=16;
            }
            q.off_l=a-n; q.off_r=b-n;
        }
        for (I j=0;j<n;++j) {
            Byte v=h[j];
            ++result.joint[v];
            auto& row=result.removed[least[j]];
            ++row[0]; row[1]+=(v&15)==0; row[2]+=(v<16);
        }
    }
}

void block(int s,int jobs,std::ostream& counts,std::ostream& sweep) {
    U N=U(1)<<s, x=6*N+1;
    auto ps=primes(x);
    std::vector<Totals> parts(jobs);
    std::vector<std::thread> workers;
    for (int j=0;j<jobs;++j) {
        const U a=N/2+1+(N/2)*j/jobs, b=N/2+1+(N/2)*(j+1)/jobs;
        workers.emplace_back(range,a,b,std::cref(ps),std::ref(parts[j]));
    }
    Totals total;
    for (auto& t:workers) t.join();
    for (auto& part:parts) total.add(part);
    std::array<U,3> keep{}, verify{};
    U twins=total.joint[0];
    for (I a=0;a<16;++a) for (I b=0;b<16;++b) {
        U n=total.joint[a+16*b];
        if (!n) continue;
        counts<<s<<','<<a<<','<<b<<','<<n<<'\n';
        keep[0]+=n;
        if (!a) keep[1]+=n;
        if (!b) keep[2]+=n;
    }
    for (auto& row:total.removed)
        for (I i=0;i<3;++i) verify[i]+=row[i];
    if (keep!=verify || keep[0]!=N/2) throw std::runtime_error("bad totals");
    auto report=[&](I p) {
        auto g=std::int64_t(keep[1]+keep[2])-std::int64_t(keep[0]);
        if (g>std::int64_t(twins)) throw std::runtime_error("inconsistent bound");
        sweep<<s<<','<<p<<','<<keep[0]<<','<<keep[1]<<','<<keep[2]<<','<<g<<','<<twins<<'\n';
    };
    report(0);
    for (I p:ps) {
        if (p>=LIMIT) throw std::runtime_error("increase LIMIT");
        for (I i=0;i<3;++i) keep[i]-=total.removed[p][i];
        report(p);
        if (__uint128_t(p)*p*p*p*p*p*p > __uint128_t(x)*x && keep[1]+keep[2]>keep[0]) break;
    }
    counts.flush(); sweep.flush();
    std::cerr<<"s="<<s<<"  k="<<N<<"  end="<<x<<"  pairs="<<twins<<'\n';
}

int main(int argc,char **argv) {
    int v[3]{};
    if (argc!=5) return 2;
    for (int i=0;i<3;++i) {
        std::string a=argv[i+1];
        auto c=std::from_chars(a.data(),a.data()+a.size(),v[i]);
        if (c.ec!=std::errc{} || c.ptr!=a.data()+a.size()) return 2;
    }
    // Each side has <16 distinct factors >=5 up to this limit.
    if (v[0]<8 || v[0]>v[1] || v[1]>38 || v[2]<1 || v[2]>16) return 2;
    std::ofstream counts,sweep;
    counts.exceptions(std::ios::failbit|std::ios::badbit);
    sweep.exceptions(std::ios::failbit|std::ios::badbit);
    counts.open(std::string(argv[4])+"_counts.csv");
    sweep.open(std::string(argv[4])+"_sweep.csv");
    counts<<"s,left,right,count\n";
    sweep<<"s,sieved_through,remaining,left_prime,right_prime,signed_bound,twins\n";
    for (int s=v[0];s<=v[1];++s) block(s,v[2],counts,sweep);
    counts.close(); sweep.close();
}
