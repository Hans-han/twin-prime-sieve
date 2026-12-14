// c++ -std=c++17 -O3 twin_coverage.cpp -o /tmp/twin-coverage
// /tmp/twin-coverage 33 thresholds.csv > twin_coverage.csv
//
// For even s up to 28 and every s thereafter, count k in (2^(s-1), 2^s] by
// distinct prime divisors p >= 5 with p^2 <= 6*k+1 on each side.
// The cross-check marks ordinary integer composites independently of the
// modular roots. Both sieves work in blocks. No floating point is used.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
using u8 = std::uint8_t;
using u32 = std::uint32_t;
using u64 = std::uint64_t;

constexpr u32 block_size = 1u << 16;
// Each side has at most 9 relevant prime factors since the product of the
// first 10 primes >= 5 exceeds 6*2^33+1. Check the index at runtime too.
using Histogram = std::array<std::array<u64, 10>, 10>;

struct Root {
    u32 p, inverse;
    u64 threshold;
};

std::vector<Root> make_roots(u64 nmax) {
    u32 bound = 1;
    while (u64(bound + 1) * (bound + 1) <= nmax) ++bound;
    std::vector<u8> composite(bound + 1);
    std::vector<Root> roots;
    for (u32 p = 2; p <= bound; ++p) {
        if (composite[p]) continue;
        for (u64 j = u64(p)*p; j <= bound; j += p) composite[j] = 1;
        if (p < 5) continue;
        // The two residue classes for k are inverse and -inverse mod p.
        // Since p^2 = 1 mod 6, the square cutoff is exact.
        u32 inverse = ((p % 6 == 5 ? 1u : 5u) * p + 1) / 6;
        roots.push_back({p, inverse, (u64(p)*p - 1) / 6});
    }
    return roots;
}

void mark(std::vector<u8>& counts, u64 lo, u64 hi, u64 start, u32 residue, u32 p, std::vector<u32>& least) {
    const u64 first = start + (residue + p - start % p) % p;
    for (u64 k = first; k <= hi; k += p) {
        ++counts[k - lo];
        if (!least[k-lo]) least[k-lo] = p;
    }
}

// Mark multiples of every odd integer d from d^2 onward, including
// redundant composite d. This routine uses no prime list or modular roots.
void check_odd_range(std::vector<u8>& composite, u64 first, u64 last) {
    composite.assign((last - first) / 2 + 1, 0);
    for (u32 d = 3; u64(d)*d <= last; d += 2) {
        u64 n = std::max(u64(d)*d, ((first + d - 1) / d) * d);
        if (!(n & 1)) n += d;
        for (; n <= last; n += 2*d) composite[(n - first)/2] = 1;
    }
}

Histogram measure(int s, const std::vector<Root>& roots, std::ostream* curve) {
    const u64 upper = u64(1) << s;
    std::vector<u8> left, right, composite;
    Histogram hist{};
    std::vector<u32> least;
    using Triple = std::array<u64, 3>;
    std::vector<Triple> removed(roots.back().p+1);
    Triple keep{};
    u64 twins = 0;
    for (u64 lo = upper/2 + 1; lo <= upper; lo += block_size) {
        const u64 hi = std::min(upper, lo + block_size - 1);
        const u32 len = hi - lo + 1;
        least.assign(len, 0);
        left.assign(len, 0);
        right.assign(len, 0);
        for (const Root& r : roots) {
            if (r.threshold > hi) break;
            const u64 start = std::max(lo, r.threshold);
            mark(left, lo, hi, start, r.inverse, r.p, least);
            mark(right, lo, hi, start, r.p - r.inverse, r.p, least);
        }
        check_odd_range(composite, 6*lo-1, 6*hi+1);
        for (u32 j = 0; j < len; ++j) {
            const bool prime_l = !composite[3*j];
            const bool prime_r = !composite[3*j+1];
            twins += prime_l && prime_r;
            if ((least[j] == 0) != (prime_l && prime_r))
                throw std::runtime_error("least obstruction mismatch");
            const Triple point{1, prime_l, prime_r};
            for (int t = 0; t < 3; ++t) {
                keep[t] += point[t];
                removed[least[j]][t] += point[t];
            }
            if (prime_l != (left[j] == 0) || prime_r != (right[j] == 0))
                throw std::runtime_error("primality mismatch at k=" + std::to_string(lo+j));
            ++hist.at(left[j]).at(right[j]);
        }
    }
    u64 total = 0;
    for (const auto& row : hist) for (u64 n : row) total += n;
    if (total != upper/2 || hist[0][0] != twins)
        throw std::runtime_error("total or independent twin count mismatch");
    if (curve) {
        // With no cross moments the exact unrestricted marginal lower
        // bound is max(0, #left_prime + #right_prime - #retained).
        auto print = [&](u32 p) {
            *curve << s << ',' << p << ',' << keep[0] << ',' << keep[1] << ','
                   << keep[2] << ',' << static_cast<std::int64_t>(keep[1]+keep[2])
                                            - static_cast<std::int64_t>(keep[0]) << '\n';
        };
        print(0);
        for (auto root : roots) {
            if (root.threshold > upper) break;
            for (int t = 0; t < 3; ++t) keep[t] -= removed[root.p][t];
            print(root.p);
            if (keep[1]+keep[2] > keep[0]) break;
        }
    }
    return hist;
}
} // namespace

int main(int argc, char** argv) {
    int max_s = 26;
    if (argc > 1) {
        const std::string_view arg(argv[1]);
        const auto parsed = std::from_chars(arg.begin(), arg.end(), max_s);
        if (argc > 3 || parsed.ec != std::errc{} || parsed.ptr != arg.end()
            || max_s < 8 || max_s > 33 || (max_s < 28 && max_s % 2)) {
            std::cerr << "usage: twin-coverage [max s, even 8-28 or 29-33] [thresholds.csv]\n";
            return 2;
        }
    }
    std::ofstream curve;
    if (argc == 3) {
        curve.exceptions(std::ofstream::failbit | std::ofstream::badbit);
        curve.open(argv[2]);
        curve << "s,sieved_through,remaining,left_prime,right_prime,signed_bound\n";
    }
    const auto roots = make_roots(6*(u64(1) << max_s) + 1);
    std::cout << "s,left,right,count\n";
    for (int s = 8; s <= max_s; s += (s < 28 ? 2 : 1)) {
        const Histogram h = measure(s, roots, argc == 3 ? &curve : nullptr);
        for (u32 i = 0; i < h.size(); ++i)
            for (u32 j = 0; j < h[i].size(); ++j)
                if (h[i][j])
                    std::cout << s << ',' << i << ',' << j << ',' << h[i][j] << '\n';
    }
    if (argc == 3) curve.close();
}
