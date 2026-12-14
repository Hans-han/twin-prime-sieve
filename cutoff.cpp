// Independent sweep of prime cutoffs for 2^(s-1) < k <= 2^s.
// This implementation tests divisibility through the common sqrt(6N+1).
// All candidate numbers exceed that bound. A first divisor is always
// eligible at its own square cutoff. Counting further hits is unnecessary.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using u32 = std::uint32_t;
using Count = std::array<u64, 3>;

static void slab(int s) {
    const u64 N = u64(1) << s, x = 6*N+1;
    u32 lim = 0;
    while (u64(lim+1)*(lim+1) <= x) ++lim;
    std::vector<bool> composite(lim+1);
    std::vector<u32> primes;
    for (u32 p=2; p<=lim; ++p) {
        if (composite[p]) continue;
        for (u64 t=u64(p)*p; t<=lim; t+=p) composite[t] = true;
        if (p>=5) primes.push_back(p);
    }
    std::vector<Count> gone(lim+1);
    const u32 width = 1u << 16;
    std::vector<u32> l(width), r(width);
    for (u64 lo=N/2+1; lo<=N; lo+=width) {
        u32 len = std::min<u64>(N-lo+1, width);
        std::fill_n(l.begin(), len, 0);
        std::fill_n(r.begin(), len, 0);
        for (u32 p : primes) {
            u32 inv = ((p%6 == 1 ? 5u : 1u)*p + 1)/6;
            u32 m = lo%p;
            for (u32 i=(inv+p-m)%p; i<len; i+=p)
                if (!l[i]) l[i] = p;
            for (u32 i=(2*p-inv-m)%p; i<len; i+=p)
                if (!r[i]) r[i] = p;
        }
        for (u32 i=0; i<len; ++i) {
            u32 p = l[i] && r[i] ? std::min(l[i],r[i]) : (l[i] | r[i]);
            auto& d = gone[p];
            ++d[0]; d[1] += !l[i]; d[2] += !r[i];
        }
    }
    Count h{};
    for (const auto& d : gone)
        for (u32 i=0; i<3; ++i) h[i]+=d[i];
    if (h[0] != N/2 || gone[0][0] != gone[0][1] || gone[0][0] != gone[0][2])
        throw std::runtime_error("bad totals");
    auto report = [&](u32 p) {
        const auto bound = std::int64_t(h[1]+h[2])-std::int64_t(h[0]);
        std::cout << s << ',' << p << ',' << h[0] << ',' << h[1] << ',' << h[2]
                  << ',' << bound << ',' << gone[0][0] << '\n';
    };
    report(0);
    for (u32 p : primes) {
        for (u32 i=0; i<3; ++i) h[i]-=gone[p][i];
        report(p);
        // The first prime above x^(2/7) is included for comparison.
        if (__uint128_t(p)*p*p*p*p*p*p > __uint128_t(x)*x
            && h[1]+h[2] > h[0]) break;
    }
    std::cout.flush();
}

int main(int argc,char** argv) {
    int start = argc>1 ? std::stoi(argv[1]) : 28;
    int end = argc>2 ? std::stoi(argv[2]) : start;
    if (start < 8 || start>end || end>36 || argc>3) return 2;
    std::cout << "s,sieved_through,remaining,left_prime,right_prime,signed_bound,twins\n";
    for (int s=start; s<=end; ++s) slab(s);
}
