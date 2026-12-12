// Additional equal-efficiency inequality. Bob has one label for each
// (seed, group element) and can return any of 0,+1,-1.
// This header is included once by enumerate.cpp and reuses its word orbits.
namespace extended {
using J=std::int32_t;
struct Seed { Vec v,d; Z q,o; };
using Slice=std::array<J,g>;
struct Field { Slice spin{}, click{}; };
struct Regret { Slice zero{},plus{},minus{}; };
struct Column {
    std::array<Field,n> data;
    J q1=0,q2=0;
    explicit Column(const Seed &s) {
        for(int j=0;j<g;j++)for(int i=0;i<n;i++) {
            int k=group[j][i];
            data[i].spin[j]=J(k>0?s.v[k-1]:-s.v[-k-1]);
            data[i].click[j]=J(s.d[abs(k)-1]);
        }
        q1=J(s.o);
        q2=J(s.q-s.o);
    }
};
Vec penalty{};
vector<Column> cols;
Z start=0;
void input() {
    int count;
    std::cin>>start>>count;
    check(count>0);
    read(penalty);
    for(int i=0;i<count;i++) {
        Seed s;
        read(s.v);read(s.d);
        std::cin>>s.q>>s.o;
        cols.emplace_back(s);
    }
}
// Balanced ternary digit -1,0,+1 corresponds to slot 0,1,2.
vector<Field> table(const Column &c,int begin,int end) {
    vector<Field> f(power3(end-begin));
    for(int i=begin,step=1;i<end;i++,step*=3) {
        for(int k=0;k<step;k++) {
            f[k+step]=f[k];
            for(int j=0;j<g;j++) {
                J x=f[k].spin[j], a=c.data[i].spin[j];
                f[k+2*step].spin[j]=x+a;
                f[k].spin[j]=x-a;
                J y=f[k].click[j]+c.data[i].click[j];
                f[k+2*step].click[j]=y;
                f[k].click[j]=y;
            }
        }
    }
    return f;
}
void block_bounds(vector<Rep> &R,int begin,int end) {
    int mid=begin+(end-begin)/2;
    for(auto &r:R) {
        r.bound=0;
        for(int i=begin;i<end;i++)if(r.a[i]) r.bound+=penalty[i];
    }
    for(const auto &c:cols) {
        auto lo=table(c,begin,mid),hi=table(c,mid,end);
        J q=begin==0?c.q1:c.q2;
        for(auto &r:R) {
            const auto &a=lo[r.lo],&b=hi[r.hi];
            Z v=0;
            for(int j=0;j<g;j++) {
                J s=a.spin[j]+b.spin[j];
                J d=a.click[j]+b.click[j]+q;
                v+=max(J(0),abs(s)+d);
            }
            r.bound+=v;
        }
    }
    descending(R);
}
// Regret at a given outcome means the block optimum minus its score there.
vector<Regret> regrets(const Word &a,int begin,int end) {
    vector<Regret> out;
    out.reserve(cols.size());
    for(const auto &c:cols) {
        Field h;
        h.click.fill(begin==0?c.q1:c.q2);
        for(int i=begin;i<end;i++)if(a[i])
            for(int j=0;j<g;j++) {
                h.spin[j]+=a[i]*c.data[i].spin[j];
                h.click[j]+=c.data[i].click[j];
            }
        Regret r;
        for(int j=0;j<g;j++) {
            J s=h.spin[j],d=h.click[j],v=max(J(0),abs(s)+d);
            r.zero[j]=v;
            r.plus[j]=v-(d+s);
            r.minus[j]=v-(d-s);
        }
        out.push_back(r);
    }
    return out;
}
void run(vector<Rep> &A,vector<Rep> &B,const char *title="extended") {
    block_bounds(A,0,left);
    block_bounds(B,left,n);
    // If a pair can improve 'start', both blocks must be in these prefixes.
    size_t na=0,nb=0;
    while(na<A.size() && A[na].bound+B.front().bound>start)++na;
    while(nb<B.size() && B[nb].bound+A.front().bound>start)++nb;
    check(na>0 && nb>0);
    Z best=start,pairs=0;
    Word witness{};
    // Batch the cache to keep peak memory bounded even on constrained hosts.
    const size_t chunk=max(size_t(1),size_t(150000000)/(cols.size()*sizeof(Regret)));
    for(size_t base=0;base<nb;base+=chunk) {
        size_t end=std::min(base+chunk,nb);
        vector<vector<Regret>> cache;
        for(size_t k=base;k<end;k++)cache.push_back(regrets(B[k].a,left,n));
        for(size_t i=0;i<na && A[i].bound+B[base].bound>start;i++) {
            const auto &a=A[i];
            vector<vector<Regret>> x;
            x.reserve(g);
            for(const auto &h:group)x.push_back(regrets(act(h,a.a),0,left));
            for(size_t k=base;k<end && a.bound+B[k].bound>start;k++) {
                const auto &y=cache[k-base];
                ++pairs;
                Z bound=a.bound+B[k].bound;
                if(bound<=best)continue;
                for(int t=0;t<g;t++)for(int sign:{1,-1}) {
                    Z val=bound;
                    for(size_t h=0;h<cols.size() && val>best;h++) {
                        const auto &r=x[t][h], &s=y[h];
                        const Slice &p=sign==1?s.plus:s.minus;
                        const Slice &m=sign==1?s.minus:s.plus;
                        Z loss=0;
                        for(int j=0;j<g;j++) {
                            J z0=r.zero[j]+s.zero[j];
                            J zp=r.plus[j]+p[j],zm=r.minus[j]+m[j];
                            loss+=std::min(z0,std::min(zp,zm));
                        }
                        val-=loss;
                    }
                    if(val>best) {
                        best=val;
                        witness=act(group[t],a.a);
                        for(int j=left;j<n;j++)witness[j]=sign*B[k].a[j];
                    }
                }
            }
        }
    }
    check(best>start);
    std::cout<<title<<" "<<best<<" pairs "<<pairs<<" witness ";
    for(int c:witness)std::cout<<(c==0?'0':(c>0?'+':'-'));
    std::cout<<"\n";
}
}
