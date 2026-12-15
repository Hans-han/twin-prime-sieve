/* Quadratic forms for arbitrary ordered endpoint-band multipliers.
   Compile with strict binary64 evaluation. Reproduction: see bands37.py. */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace std;

static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53,
              "need IEEE binary64");
#ifdef __FAST_MATH__
#error Unsafe FP flags
#endif

// Every operation on centers uses one rounding. Additional slack covers
// the (positive) radius arithmetic and subnormal underflows.
struct Ball {
    double x=0, r=0;
    Ball() = default;
    explicit Ball(int i): x(i) {}
    Ball(double a, double b):x(a),r(b){}
};
inline Ball operator+(Ball a, Ball b) {
    double c=a.x+b.x;
    return {c, (a.r+b.r+0x1p-51*abs(c)+1e-300)*(1+0x1p-46)};
}
inline Ball operator*(Ball a, Ball b) {
    double c=a.x*b.x;
    return {c, (a.r*(abs(b.x)+b.r)+abs(a.x)*b.r+0x1p-51*abs(c)+1e-300)*(1+0x1p-46)};
}
inline void operator+=(Ball& a,Ball b){ a=a+b; }
Ball fraction_ball(int a, int b) {
    double c=double(a)/b;
    return {c, abs(c)*0x1p-51};
}
Ball read_ball(){
    double x,r;
    if(!(cin>>x>>r) || !isfinite(x)||!isfinite(r)||r<0)
        throw runtime_error("bad input");
    return {x,r};
}
void print_ball(Ball v){
    if(!isfinite(v.x)||!isfinite(v.r)||v.r<0) throw runtime_error("invalid enclosure");
    cout<<hexfloat<<v.x<<" "<<v.r<<"\n";
}

using Vec=vector<Ball>;
using Mat=vector<Vec>;
constexpr int K=9;
int n, bands;
vector<int> cut;
Mat p(K),theta(K),v(K);
Vec mu,price[2],cost[3];
Vec mul(const Vec& a, const Vec& b){
    Vec out(n);
    for(int i=0;i<n;i++) out[i]=a[i]*b[i];
    return out;
}
void add_conv(Vec& out,const Vec& a,const Vec& b,int l,int r){
    for(int j=l;j<r;j++){
        Ball c=a[j];
        for(int i=0;i<n-j;i++) out[i+j]+=c*b[i];
    }
}
Vec conv(const Vec&a,const Vec&b) {
    Vec out(n); add_conv(out,a,b,0,n); return out;
}
Mat erase(const Mat&t,int retained,int l,int r) {
    Mat z(K,Vec(n)); Vec extra(n);
    for(int k=0;k<K;k++){
        for(int j=l;j<r;j++)
            for(int i=0;i<n-j;i++){
                z[k][i]+=v[0][j]*t[k][i+j];
                extra[i]+=v[k][j]*t[k][i+j];
            }
    }
    for(int i=0;i<n;i++) z[0][i]+=extra[i]*fraction_ball(1,retained);
    return z;
}

// Zeroth, first and second moments of the marked product on each total layer.
// The formulas are polynomial even for cells with p_0 = 0.
struct Moments{
    Vec z; Mat u; vector<Mat> g;
    Moments():z(n),u(K,Vec(n)),g(K,Mat(K,Vec(n))){}
};
Mat first;
vector<Mat> second;
Moments interior(int m){
    Vec power(n); power[0]=Ball(1);
    for(int i=0;i<m-2;i++) power=conv(power,first[0]);
    Vec prev=conv(power,first[0]);
    Moments w;
    w.z=conv(prev,first[0]);
    for(int i=0;i<K;i++){
        Vec t=conv(power,first[i]);
        w.u[i]=conv(prev,first[i]);
        for(Ball &b:w.u[i]) b=b*Ball(m);
        for(int j=0;j<=i;j++){
            Vec a=conv(prev,second[i][j]), b=conv(t,first[j]);
            for(int y=0;y<n;y++) w.g[i][j][y]=(a[y]+b[y]*Ball(m-1))*Ball(m);
        }
    }
    return w;
}
Vec second_step(const Moments &in,int i,int j,int l,int r){
    Vec z(n);
    add_conv(z,first[0],in.g[i][j],l,r);
    add_conv(z,first[j],in.u[i],l,r);
    add_conv(z,first[i],in.u[j],l,r);
    add_conv(z,second[i][j],in.z,l,r);
    return z;
}
Moments append_band(const Moments& in,int l,int r){
    Moments w;
    add_conv(w.z,first[0],in.z,l,r);
    for(int i=0;i<K;i++){
        add_conv(w.u[i],first[0],in.u[i],l,r);
        add_conv(w.u[i],first[i],in.z,l,r);
        for(int j=0;j<=i;j++) w.g[i][j]=second_step(in,i,j,l,r);
    }
    return w;
}

Ball diagonal(const Moments& in,int l,int r,const Mat& t,const Vec& price){
    Vec out(n);
    for(int i=0;i<K;i++) for(int j=0;j<=i;j++){
        Vec g=second_step(in,i,j,l,r);
        for(int y=0;y<n;y++) out[y]+=g[y]*t[i][y]*t[j][y]*Ball(i==j?1:2);
    }
    Ball sum;
    for(int y=0;y<n;y++) sum+=out[y]*price[y];
    return sum;
}

// Print the Gram entries for every component of the price array, one
// lower triangle per component. Stream order is (trial i, trial j, component).
void gram(const Moments& in,const vector<Mat>& t,const Vec *f,int count){
    for(size_t i=0;i<t.size();i++){
        Mat h(K,Vec(n));
        for(int a=0;a<K;a++) for(int b=0;b<K;b++){
            const Vec& g=in.g[max(a,b)][min(a,b)];
            for(int y=0;y<n;y++) h[a][y]+=g[y]*t[i][b][y];
        }
        for(size_t j=0;j<=i;j++){
            Ball sum[3];
            for(int y=0;y<n;y++){
                Ball z;
                for(int a=0;a<K;a++) z+=h[a][y]*t[j][a][y];
                for(int c=0;c<count;c++) sum[c]+=z*f[c][y];
            }
            for(int c=0;c<count;c++) print_ball(sum[c]);
        }
    }
}
Vec read_vec(){
    Vec z(n); for(auto& a:z)a=read_ball(); return z;
}
int main(){
    if(!(cin>>n>>bands)||n<1||n>1422||bands<1||bands>24) return 2;
    cut.resize(bands+1);
    for(int& i:cut)cin>>i;
    if(cut.front()!=0||cut.back()!=n||!is_sorted(cut.begin(),cut.end()))return 2;
    for(auto& a:p) a=read_vec();
    for(auto& a:theta) a=read_vec();
    mu=read_vec(); price[0]=read_vec(); price[1]=read_vec();
    for(auto& a:cost)a=read_vec();
    first.resize(K); second.resize(K,Mat(K));
    for(int i=0;i<K;i++){
        v[i]=mul(p[i],mu); first[i]=mul(v[i],p[0]);
        for(int j=0;j<=i;j++) second[i][j]=mul(v[i],p[j]);
    }
    auto inner=interior(35);
    auto smaller=interior(34);
    auto one=erase(theta,36,0,n);
    vector<Mat> single, pair;
    for(int a=0;a<bands;a++){
        single.push_back(erase(theta,36,cut[a],cut[a+1]));
        for(int b=0;b<=a;b++)
            pair.push_back(erase(single[a],35,cut[b],cut[b+1]));
    }
    Vec id(n,Ball(1));
    for(int a=0;a<bands;a++){
        auto full=append_band(inner,cut[a],cut[a+1]);
        auto erased=append_band(smaller,cut[a],cut[a+1]);
        for(int b=0;b<=a;b++){
            print_ball(diagonal(full,cut[b],cut[b+1],theta,id));
            print_ball(diagonal(erased,cut[b],cut[b+1],one,price[0]));
        }
        gram(full,single,price,2);
    }
    gram(inner,pair,cost,3);
}
