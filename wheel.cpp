// Independent wheel-of-30 verification. Build with C++17 and -O3 -pthread.
// ./check [max_s=36] > check.csv
// All k from 1 up to floor((bound-1)/6) are included. Each endpoint must
// be <= bound. The exceptions (3,5) and (5,7) are handled explicitly.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using u8 = std::uint8_t;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using Bytes = std::vector<u8>;
constexpr u32 res[8]={7,11,13,17,19,23,29,31};
constexpr u32 width=1u<<19;
struct Total {
    u64 left=0, right=0, pairs=0;
    void add(Total b) {left+=b.left;right+=b.right;pairs+=b.pairs;}
};

static std::vector<u32> primes;
static std::array<Bytes, 6> pre;

static u8 mask(u32 r) {
    for (int i=0;i<8;++i) if (res[i]%30==r) return u8(~(1<<i));
    throw std::runtime_error("wheel residue");
}

// Mark products p*(30*j+a) with a one of 8 wheel residues, avoiding
// modular inverses. The stored byte t covers 30*t+7 through 30*t+31.
static void strike(u8* data,u64 first,u32 len,u32 p) {
    u32 s=(p-first%p)%p;
    for (u32 a:res) {
        u32 n=p*a;
        u32 offset=(n-7)/30;
        u8 b=mask(n%30);
        u32 start=offset+s;
        if(start>=p) start-=p;
        if(start>=p) start-=p;
        for(u32 j=start;j<len;j+=p) data[j]&=b;
    }
}

static void init(u64 bound) {
    u32 lim=200;
    while(u64(lim)*lim<bound) ++lim;
    Bytes isp(lim+1,1);
    for (u32 p=2;p<=lim;++p) if(isp[p]) {
        for(u64 n=u64(p)*p;n<=lim;n+=p) isp[n]=0;
        if(p>5) primes.push_back(p);
    }
    u32 pos=0;
    for(auto &v:pre) {
        u32 end=pos+(pos==0?4:3), sz=1;
        for(u32 i=pos;i<end;++i) sz*=primes[i];
        v.assign(sz+width,255);
        for(;pos<end;++pos) strike(v.data(),0,sz+width,primes[pos]);
    }
    primes.erase(primes.begin(),primes.begin()+pos);
}

static void accumulate(const Bytes& data,u32 len,Total& total) {
    u64 a=0,b=0,c=0;
    for(u32 i=0;i<len;++i) {
        u32 w=data[i];
        a+=__builtin_popcount(w&0x6a);
        b+=__builtin_popcount(w&0x95);
        c+=__builtin_popcount(w&(w>>1)&0x4a);
    }
    total.add({a,b,c});
}

static Total wheel(u64 from,u64 to) {
    Total t;
    Bytes buf(width);
    while(from<to) {
        u32 len=std::min<u64>(width,to-from);
        const u8 *a[6];
        for(int i=0;i<6;++i) a[i]=pre[i].data()+from%(pre[i].size()-width);
        for(u32 j=0;j<len;++j)
            buf[j]=a[0][j]&a[1][j]&a[2][j]&a[3][j]&a[4][j]&a[5][j];
        u64 hi=30*(from+len)+1;
        for(u32 p:primes) {
            if(u64(p)*p>hi) break;
            strike(buf.data(),from,len,p);
        }
        accumulate(buf,len,t);
        from+=len;
    }
    return t;
}

static bool prime(u64 n) {
    for(u64 d=2;d*d<=n;++d) if(n%d==0) return false;
    return n>1;
}

static Total short_range(u64 k0, u64 k1) {
    Total t;
    for(u64 k=k0;k<=k1;++k) {
        bool left=prime(6*k-1),right=prime(6*k+1);
        t.add({left,right,left&&right});
    }
    return t;
}

int main(int argc,char**argv) {
    const int s=argc>1?std::stoi(argv[1]):36;
    if (argc>2||s<4||s>38) return 2;
    u64 bound=6*(u64(1)<<s)+1;
    init(bound);
    std::vector<u64> checkpoints;
    for (int j=4;j<=s;++j) checkpoints.push_back(6*(u64(1)<<j)+1);
    for (u64 x=100;x<=bound;x*=10) checkpoints.push_back(x);
    std::sort(checkpoints.begin(),checkpoints.end());
    std::cout<<"bound,k_max,left_prime,right_prime,pairs_6k,total_pairs\n";
    // Direct count through k=1000 includes (5,7). Subsequent full bytes
    // correspond to k=5*t+1,...,5*t+5. Begin a wheel segment only when
    // its smallest candidate exceeds every prime used in this segment.
    // For t>=200 the inequality (30*t+5)^2 > 30*(t+width)+1 suffices.
    // Compare the quotient rather than squaring a 64-bit candidate.
    u64 done=0;
    Total counted;
    for(u64 x:checkpoints) {
        u64 k=(x-1)/6;
        u64 next=k/5;
        u64 here=done/5;
        u64 low = 30*here+5, high = 30*std::min(here+width,next)+1;
        if (done<1000 || low<=high/low) {
            counted.add(short_range(done+1,next*5));
        } else {
            u64 mid=(here+next)/2;
            Total half;
            std::thread worker([&]{half=wheel(here,mid);});
            counted.add(wheel(mid,next));
            worker.join();
            counted.add(half);
        }
        done=next*5;
        Total out=counted;
        out.add(short_range(done+1,k));
        std::cout<<x<<','<<k<<','<<out.left<<','<<out.right<<','<<out.pairs<<','<<out.pairs+1<<std::endl;
    }
}
