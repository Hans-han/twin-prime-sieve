// Composite-only twin-prime diagnostic for two different sampling rules.
// c++ -O3 -std=c++17 sample.cpp -o sample && ./sample > samples.csv
// ./sample 28 limits the run to x <= 2^28. Only the K column uses floating point.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;
constexpr long double C2 = 0.66016181584686957393L;
constexpr int scales[] = {16, 20, 24, 28, 30};
struct Rule { int a, b, last; };  // a,b in thousandths; last is an explicit layer cut.
constexpr Rule rules[] = {{118,221,4}, {120,257,3}};
struct Counts { u64 votes = 0, hits = 0; };

// Test p^1000 >= 2^e without rounding a threshold near an integer.
// p <= 256, so at most 8001 bits are needed.
static bool enough(u32 p, int e) {
    std::array<u32,251> a{};
    a[0] = 1;
    int n = 1;
    for (int j = 0; j < 1000; ++j) {
        u64 carry = 0;
        for (int i = 0; i < n; ++i) {
            u64 z = u64(a[i])*p + carry;
            a[i] = u32(z);
            carry = z >> 32;
        }
        if (carry) a[n++] = u32(carry);
    }
    return n-1 > e/32 || (n-1 == e/32 && (a[n-1] >> (e%32)) != 0);
}

static u32 threshold(int s, int per_mille) {
    u32 left = 1, right = 256;
    while (left < right) {
        u32 mid = (left+right)/2;
        if (enough(mid, s*per_mille)) right = mid;
        else left = mid+1;
    }
    return left;
}

// One bit per odd integer. Only possible final factors need to be listed.
struct Sieve {
    std::vector<u64> composite;
    std::vector<u32> primes;

    bool odd_prime(u32 n) const {
        return ((composite[n>>7] >> ((n>>1)&63)) & 1) == 0;
    }
    Sieve(u32 x, u32 max_factor) : composite((x>>7)+1) {
        composite[0] |= 1;  // one is not prime
        for (u32 p=3; p*p<=x; p+=2) if (odd_prime(p)) {
            for (u32 n=p*p; n<=x; n+=2*p)
                composite[n>>7] |= u64(1) << ((n>>1)&63);
        }
        for (u32 p=3; p<=max_factor; p+=2)
            if (odd_prime(p)) primes.push_back(p);
    }
};

static void run(const Sieve& sieve, int s, Rule rule) {
    const auto& v = sieve.primes;
    const u32 x = u32(1)<<s;
    const u32 lo = threshold(s, rule.a), hi = threshold(s, rule.b);
    const auto start = std::lower_bound(v.begin(), v.end(), lo);
    const auto large = std::lower_bound(v.begin(), v.end(), hi);
    std::array<Counts,5> layer{};

    // The ordered factorization p <= q <= ... is unique, including repeats.
    // On a positive-weight composite p >= lo and q >= hi are necessary and
    // sufficient within the requested layers. Only p can be marked.
    for (auto i=start; i!=v.end() && *i<=x/(*i); ++i) {
        const u32 p = *i, w = (p<hi ? 1 : 2);
        const auto j0 = std::max(i,large);
        auto append_last = [&](u32 prefix, auto first, int k) {
            const auto end = std::upper_bound(first, v.end(), x/prefix);
            layer[k].votes += w*u64(end-first);
            u64 hit_count = 0;
            for (auto t=first; t!=end; ++t)
                hit_count += sieve.odd_prime(prefix*(*t)-2);
            layer[k].hits += w*hit_count;
        };
        append_last(p,j0,2);
        const u32 max_qr = x/p;
        for (auto j=j0; j!=v.end() && *j<=max_qr/(*j); ++j) {
            const u32 pq = p*(*j);
            append_last(pq,j,3);
            if (rule.last == 3) continue;
            const u32 max_rt = x/pq;
            for (auto r=j; r!=v.end() && *r<=max_rt/(*r); ++r)
                append_last(pq*(*r),r,4);
        }
    }

    auto print = [&](const char* name, Counts c) {
        std::printf("%d,%u,0.%03d,0.%03d,%d,%u,%u,%s,%llu,%llu,",
            s,x,rule.a,rule.b,rule.last,lo,hi,name,
            static_cast<unsigned long long>(c.votes),
            static_cast<unsigned long long>(c.hits));
        if (c.votes) std::printf("%.12Lf",std::log((long double)x)*c.hits/(2*C2*c.votes));
        std::putchar('\n');
    };
    Counts total;
    for (int k=2; k<=rule.last; ++k) {
        print(k==2 ? "2" : k==3 ? "3" : "4",layer[k]);
        total.votes += layer[k].votes;
        total.hits += layer[k].hits;
    }
    print("all",total);
}

int main(int argc, char** argv) {
    int max_s = argc==1 ? 30 : std::atoi(argv[1]);
    if (argc>2 || std::find(std::begin(scales),std::end(scales),max_s)==std::end(scales)) {
        std::fprintf(stderr,"usage: %s [16|20|24|28|30]\n",argv[0]);
        return 2;
    }
    u32 max_factor = 0;
    for (int s:scales) if (s<=max_s)
        for (Rule rule:rules)
            max_factor = std::max(max_factor, (u32(1)<<s)/threshold(s,rule.a));
    Sieve sieve(u32(1)<<max_s,max_factor);
    std::puts("s,x,a,b,max_factors,lo,hi,layer,votes,shifted_prime_votes,K");
    for (int s:scales) if (s<=max_s)
        for (Rule rule:rules) run(sieve,s,rule);
}
