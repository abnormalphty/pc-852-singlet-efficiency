// Exact Bell-local optimization for the supplied 31 axes. Build with C++17.
// The Python driver checks group closure, symmetry, input sizes, and a
// uniform signed 64-bit bound before passing integers on standard input.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
using Z = std::int64_t;
constexpr int n=31, g=60, left=15;
using Word=std::array<int,n>;
using Vec=std::array<Z,n>;
using Table=std::array<Vec,n>;
using Row=std::array<Z,g>;
using std::vector;
using std::max;
using std::abs;
std::array<Word,g> group;
Vec u{}, splitU{}, penalty{}, aliceU{};
Table M{},D{};
vector<Vec> seeds;
void check(bool x) { if (!x) throw std::runtime_error("integer enumeration failed"); }
template<class T> void read(T &v) { for (auto &x:v) std::cin >> x; }
int power3(int k) { int r=1; while(k--) r*=3; return r; }
template<class A> A act(const Word &p, const A &a) {
    A v{};
    for (int i=0;i<n;i++) v[i]=p[i]>0?a[p[i]-1]:-a[-p[i]-1];
    return v;
}
struct Rep {
    Word a{};
    Z bound=0;
    int lo=0, hi=0;
};
vector<Rep> reps(int first, int last) {
    int len=last-first, mid=first+len/2;
    int total=power3(len), half=total/2;
    vector<unsigned char> seen(half+1);
    vector<Rep> R;
    for (int id=0;id<=half;id++) {
        if(seen[id]) continue;
        Rep r;
        int z=id+half;
        for(int j=first;j<last;j++,z/=3) r.a[j]=(z%3)-1;
        r.lo=(id+half)%power3(mid-first);
        r.hi=(id+half)/power3(mid-first);
        int orbit=0;
        for(const auto &p:group) {
            auto t=act(p,r.a);
            int w=0;
            for(int j=last-1;j>=first;--j) w=3*w+t[j];
            w=abs(w);
            check(w>=id && w<=half);
            if(!seen[w]) {seen[w]=1;orbit++;}
        }
        check(orbit>0);
        R.push_back(r);
    }
    check(std::find(seen.begin(),seen.end(),0)==seen.end());
    return R;
}
struct Fields {
    Vec s{}, d{};
    Z base=0;
    Z value() const {
        Z v=base;
        for(int j=0;j<n;j++) v+=max(Z(0),abs(s[j])+d[j]);
        return v;
    }
};
Fields fields(const Word &a,bool first) {
    Fields out;
    for(int j=0;j<n;j++)out.d[j]=first?splitU[j]:u[j]-splitU[j];
    for(int i=0;i<n;i++)if (a[i]) {
        out.base+=aliceU[i];
        for(int j=0;j<n;j++) {
            out.s[j]+=a[i]*M[i][j];
            out.d[j]+=D[i][j];
        }
    }
    return out;
}
void descending(vector<Rep> &R) {
    std::sort(R.begin(),R.end(),[](const Rep& a,const Rep& b){return a.bound>b.bound;});
}
void square_check(vector<Rep> &A,vector<Rep> &B,Z floor,const char *title) {
    for(auto &a:A)a.bound=fields(a.a,true).value();
    for(auto &b:B)b.bound=fields(b.a,false).value();
    descending(A);descending(B);
    vector<vector<Fields>> cache;
    for(const auto &b:B) {
        if(b.bound+A.front().bound<floor)break;
        cache.emplace_back();
        for(const auto &p:group)cache.back().push_back(fields(act(p,b.a),false));
    }
    Z best=0,pairs=0,count=0;
    for(const auto &a:A) {
        if(a.bound+B.front().bound<floor)break;
        auto x=fields(a.a,true);
        for(size_t k=0;k<cache.size() && a.bound+B[k].bound>=floor;k++) {
            ++pairs;
            for(const auto &y:cache[k]) {
                Z v=x.base+y.base, w=v;
                for(int j=0;j<n;j++) {
                    Z d=x.d[j]+y.d[j];
                    v+=max(Z(0),abs(x.s[j]+y.s[j])+d);
                    w+=max(Z(0),abs(x.s[j]-y.s[j])+d);
                }
                best=max(best,max(v,w));
                count+=(v==floor)+(w==floor);
            }
        }
    }
    check(best>=floor);
    std::cout<<title<<" "<<best<<" pairs "<<pairs<<" at_floor "<<count<<"\n";
}
// Lookup tables of signed dot products on two half-blocks. Row index is
// ordinary base three, digits 0,1,2 interpreted as -1,0,+1.
vector<Row> lookup(const std::array<Vec,g> &cols,int first,int last) {
    vector<Row> out(power3(last-first));
    for(int j=first,step=1;j<last;j++,step*=3) {
        for(int i=0;i<step;i++) {
            for(int r=0;r<g;r++) {
                Z v=out[i][r], c=cols[r][j];
                out[i+step][r]=v; out[i+2*step][r]=v+c; out[i][r]=v-c;
            }
        }
    }
    return out;
}
using Orbit=std::array<Vec,g>;
void one_bounds(vector<Rep> &R,const vector<Orbit> &cols,int first,int last) {
    int mid=first+(last-first)/2;
    for(auto &r:R) {
        r.bound=0;
        for(int i=first;i<last;i++) if(r.a[i])r.bound+=penalty[i];
    }
    for(const auto &term:cols) {
        auto l=lookup(term,first,mid),h=lookup(term,mid,last);
        for(auto &r:R) {
            const auto &x=l[r.lo], &y=h[r.hi];
            Z f=0;
            for(int j=0;j<g;j++) f+=abs(x[j]+y[j]);
            r.bound+=f;
        }
    }
    descending(R);
}
vector<Z> values(const Word &a,const vector<Orbit> &cols) {
    vector<Z> out(cols.size()*g);
    for(size_t t=0;t<cols.size();t++)
        for(int j=0;j<g;j++) {
            Z v=0;
            for(int i=0;i<n;i++)v+=a[i]*cols[t][j][i];
            out[t*g+j]=v;
        }
    return out;
}
void one_check(vector<Rep> &A,vector<Rep> &B,Z floor) {
    vector<Orbit> cols(seeds.size());
    for(size_t k=0;k<seeds.size();k++)for(int j=0;j<g;j++)
        cols[k][j]=act(group[j],seeds[k]);
    one_bounds(A,cols,0,left);
    one_bounds(B,cols,left,n);
    // Dot product with p a equals that with a and p^T times the column.
    int index[g][g];
    for(int r=0;r<g;r++){
        Word inv{};
        for(int i=0;i<n;i++){
            int p=group[r][i]; inv[abs(p)-1]=(p>0?1:-1)*(i+1);
        }
        for(int j=0;j<g;j++) {
            Word newp=act(inv,group[j]);
            int k=int(std::find(group.begin(),group.end(),newp)-group.begin());
            check(k<g); index[r][j]=k;
        }
    }
    vector<vector<Z>> cache;
    for(auto &b:B) {
        if(b.bound+A.front().bound<floor)break;
        cache.push_back(values(b.a,cols));
    }
    Z best=floor,pairs=0,improvements=0;
    Word witness{};
    for(auto &a:A) {
        if(a.bound+B.front().bound<floor)break;
        auto z=values(a.a,cols);
        vector<vector<Z>> X(g,vector<Z>(z.size()));
        for(int r=0;r<g;r++) for(size_t t=0;t<cols.size();t++)
            for(int j=0;j<g;j++)X[r][t*g+j]=z[t*g+index[r][j]];
        for(size_t k=0;k<cache.size() && a.bound+B[k].bound>=floor;k++){
            ++pairs;
            const Z bound=a.bound+B[k].bound;
            if(bound<=best)continue;
            auto &y=cache[k];
            for(int r=0;r<g;r++)for(int s:{1,-1}) {
                auto &x=X[r];
                // Each discarded amount is nonnegative by the triangle inequality.
                Z v=bound;
                for(size_t j=0;j<z.size() && v>best;j+=g) {
                    Z loss=0;
                    for(size_t l=j;l<j+g;l++)
                        loss+=abs(x[l])+abs(y[l])-abs(x[l]+s*y[l]);
                    v-=loss;
                }
                if(v>best) {
                    best=v; ++improvements;
                    witness=act(group[r],a.a);
                    for(int j=left;j<n;j++)witness[j]=s*B[k].a[j];
                }
            }
        }
    }
    check(improvements>0);
    std::cout<<"one "<<best<<" pairs "<<pairs<<" witness ";
    for(int c:witness)std::cout<<(c==0?'0':(c>0?'+':'-'));
    std::cout<<"\n";
}
#include "extended.hpp"
int main() {
    for(auto &p:group)read(p);
    Z eq,one;
    std::cin>>eq;
    for(auto &r:M)read(r);
    for(auto &r:D)read(r);
    read(u);read(splitU);
    int count;
    std::cin>>one>>count;
    check(count>0);
    read(penalty);
    seeds.resize(count);
    for(auto &v:seeds)read(v);
    extended::input();
    check(std::cin.good());
    auto A=reps(0,left),B=reps(left,n);
    std::cout<<"orbits "<<A.size()<<" "<<B.size()<<"\n";
    aliceU=u;
    square_check(A,B,eq,"equal");
    one_check(A,B,one);
    extended::run(A,B);
    // The second square problem uses no joint-click or Bob penalties.
    std::cin>>eq;
    for(auto &r:M)read(r);
    read(aliceU);
    check(std::cin.good());
    D={};u={};splitU={};
    square_check(A,B,eq,"perfect_square");
    extended::cols.clear();
    extended::input();
    check(std::cin.good());
    extended::run(A,B,"compact");
}
