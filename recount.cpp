// A second exhaustive check of the 31-axis inequalities.
// Separate implementation. Explicit positive/negative Bob payoff columns,
// no balanced ternary, no dot-product lookup tables, no group products,
// no initial incumbent assumed. Only the input geometry is shared.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>
#include <string>
using std::array;
using std::vector;
using Z=std::int64_t;
void must(bool a) {if(!a) throw std::logic_error("independent recount failed");}
Z get() {Z x;must(bool(std::cin >> x));return x;}
struct Word {
    array<int,31> a{};
    Z score=0;
};
using Move=array<int,31>;
vector<Move> moves;

// Digit 0 = silent, 1 = positive, 2 = negative, in order from the left.
vector<Word> orbit(const Word &s,int b,int e) {
    vector<Word> out;
    for(auto &p:moves)for(int r:{-1,1}) {
        Word x;
        for(int i=b;i<e;i++)x.a[i]=r*(p[i]<0?-1:1)*s.a[std::abs(p[i])-1];
        out.push_back(x);
    }
    std::sort(out.begin(),out.end(),[](auto &x,auto &y){return x.a<y.a;});
    out.erase(std::unique(out.begin(),out.end(),[](auto &x,auto &y){return x.a==y.a;}),out.end());
    return out;
}
vector<Word> partition(int b,int e) {
    int total=1;
    for(int i=b;i<e;i++)total*=3;
    vector<bool> seen(total);
    vector<Word> vs;
    int covered=0;
    for(int u=0;u<total;u++)if(!seen[u]) {
        Word x;
        int z=u;
        for(int i=e-1;i>=b;i--,z/=3)x.a[i]=(z%3==2?-1:z%3);
        for(const auto &w:orbit(x,b,e)) {
            int k=0;
            for(int i=b;i<e;i++)k=k*3+(w.a[i]<0?2:w.a[i]);
            must(0<=k && k<total && !seen[k]);
            seen[k]=true;covered++;
        }
        must(seen[u]);vs.push_back(x);
    }
    must(covered==total);
    std::cout << "Covered " << covered << " words on " << e-b << " axes with "
              << vs.size() << " disjoint classes.\n" << std::flush;
    return vs;
}

constexpr int W=32;
// An entry stores the payoff at Bob's + sign and at Bob's - sign.
// The payoff at zero is identically zero. Both signs include Bob's marginal.
template<typename J> struct Pair {
    array<J,2*W> val{};
    void add(const Pair &r) {
        for(int i=0;i<2*W;i++)val[i]+=r.val[i];
    }
    Z optimum() const {
        Z t=0;
        for(int i=0;i<W;i++)t+=std::max({J(0),val[i],val[i+W]});
        return t;
    }
};
template<typename J> struct Packet {
    Pair<J> initial[2];
    Pair<J> row[31][2];
    Pair<J> calculate(const Word &s,int side) const {
        auto x=initial[side];
        for(int j=(side?15:0);j<(side?31:15);j++)if(s.a[j])
            x.add(row[j][s.a[j]<0]);
        return x;
    }
};
template<typename J> struct State {
    vector<Pair<J>> f;
    vector<Z> suffix;
    explicit State(const vector<Packet<J>> &P,const Word &s,int side) {
        f.resize(P.size());suffix.resize(P.size()+1);
        for(int k=int(P.size())-1;k>=0;--k) {
            f[k]=P[k].calculate(s,side);
            suffix[k]=suffix[k+1]+f[k].optimum();
        }
    }
};
template<typename J> void recount(vector<Word> &L,vector<Word> &R,const char *title) {
    Z expected=get();
    int count=int(get());
    array<Z,31> p;
    for(auto &x:p)x=get();
    vector<Packet<J>> P((count+W-1)/W);
    for(int i=0;i<count;i++) {
        int j=i%W;
        auto &B=P[i/W];
        for(int s=0;s<2;s++) {
            Z q=get();B.initial[s].val[j]=B.initial[s].val[j+W]=J(q);
        }
        for(auto &r:B.row) {
            J a=J(get()),b=J(get());
            r[0].val[j]=r[1].val[j+W]=a;
            r[0].val[j+W]=r[1].val[j]=b;
        }
    }
    auto base=[&](const Word &s) {
        Z t=0;for(int j=0;j<31;j++)if(s.a[j])t+=p[j];return t;
    };
    auto scores=[&](vector<Word> &U,int side) {
        for(auto &s:U)s.score=base(s);
        for(const auto &part:P)for(auto &s:U)s.score+=part.calculate(s,side).optimum();
        std::sort(U.begin(),U.end(),[](auto &a,auto &b){return a.score>b.score;});
    };
    scores(L,0);scores(R,1);
    size_t n=0,m=0;
    while(n<L.size() && L[n].score+R[0].score>=expected)n++;
    while(m<R.size() && R[m].score+L[0].score>=expected)m++;
    must(n && m);
    std::cout<<title<<" on "<<count<<" labels. Candidate prefixes "<<n<<", "<<m<<".\n"<<std::flush;
    Z best=0,visited=0,matched=0;
    // Keep one side canonical. Restore every distinct word on the other.
    // For each prefix, optimize real combined payoffs for that prefix and
    // allow two independent Bob answers on every remaining label.
    bool flip=n<m;
    auto &U=flip?L:R;
    auto &V=flip?R:L;
    size_t u=flip?n:m,v=flip?m:n;
    size_t step=std::max<size_t>(1,128000000/(P.size()*(sizeof(Pair<J>)+sizeof(Z))));
    for(size_t h=0;h<u;h+=step) {
        size_t end=std::min(h+step,u);
        vector<State<J>> S;
        for(size_t i=h;i<end;i++)S.emplace_back(P,U[i],flip?0:1);
        for(size_t j=0;j<v && U[h].score+V[j].score>=expected;j++) {
            for(const auto &w:orbit(V[j],flip?15:0,flip?31:15)) {
                State<J> Y(P,w,flip?1:0);
                must(base(w)+Y.suffix[0]==V[j].score);
                for(size_t i=h;i<end && U[i].score+V[j].score>=expected;i++) {
                    visited++;
                    const auto &X=S[i-h];
                    Z t=U[i].score-X.suffix[0]+V[j].score-Y.suffix[0];
                    for(size_t k=0;k<P.size();k++) {
                        auto a=X.f[k];a.add(Y.f[k]);t+=a.optimum();
                        if(t+X.suffix[k+1]+Y.suffix[k+1]<expected)break;
                        if(k+1==P.size()) {
                            best=std::max(best,t);
                            if(t==expected)matched++;
                        }
                    }
                }
            }
        }
    }
    std::cout<<"Checked "<<visited<<" expanded pairs, "<<matched
             <<" at the bound. Maximum "<<best<<".\n"<<std::flush;
    must(best==expected && matched>0);
}
int main() {
    moves.resize(60);
    for(auto &m:moves)for(auto &v:m)v=int(get());
    auto a=partition(0,15),b=partition(15,31);
    recount<Z>(a,b,"Square");
    recount<Z>(a,b,"One perfect");
    recount<std::int32_t>(a,b,"Extended");
    recount<Z>(a,b,"One perfect square");
    recount<std::int32_t>(a,b,"Compact");
    std::cout<<"RECOUNT PASSED\n";
}
