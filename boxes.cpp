// Conservative bivariate Bernstein test. Inputs have absolute value <= 2^108.
// All averages rounded toward minus infinity. Use an unsigned low limb and
// a signed high limb in base 2^56. No fixed-width right shifts on negatives.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
#include <stdexcept>
using Z=std::int64_t;
constexpr Z base=Z(1)<<56;
struct Num {
    Z h,l;
    // Represents h*base+l with 0 <= l < base.
    static Num avg(Num a,Num b) {
        Z lo=a.l+b.l;
        Z hi=a.h+b.h+(lo/base);
        Z rem=(hi%2+2)%2;
        return {(hi-rem)/2, (lo%base)/2+rem*(base/2)};
    }
};
using Vec=std::vector<Num>;
using Mat=std::vector<Vec>;
void ensure(bool v) {if(!v)throw std::runtime_error("Bernstein input or proof failed");}
void split(Vec a,Vec &p,Vec &q) {
    int n=int(a.size())-1;
    for(int j=0;j<=n;j++) {
        p[j]=a[0];q[n-j]=a[n-j];
        for(int k=0;k<n-j;k++)a[k]=Num::avg(a[k],a[k+1]);
    }
}
Mat trans(const Mat &a) {
    Mat b(a[0].size(),Vec(a.size()));
    for(size_t i=0;i<a.size();i++)
        for(size_t j=0;j<a[i].size();j++)b[j][i]=a[i][j];
    return b;
}
// Split selection alone uses a coarse variation. It cannot accept a box.
Z variation(const Mat &a) {
    Z z=0;
    for(const Vec &v:a)for(size_t j=1;j<v.size();j++) {
        Z diff=v[j].h-v[j-1].h;
        // Preserve small differences when the top limbs are both 0 or -1.
        if(std::abs(diff)>50) return Z(1)<<61;
        Z small=diff*(base/1024)+(v[j].l-v[j-1].l)/1024;
        z=std::max(z,std::abs(small));
    }
    // Keep this heuristic within signed range at all allowed widths.
    return (z/1024)*Z(a[0].size()-1);
}
Z leaves=0,dx=0,dy=0;
void certify(const Mat &a,Z x,Z y) {
    bool ok=true;
    for(auto &row:a)for(auto &v:row)if(v.h<0)ok=false;
    if(ok) {
        ++leaves; dx=std::max(dx,x);dy=std::max(dy,y);return;
    }
    ensure(a.front().front().h>=0 && a.front().back().h>=0 &&
           a.back().front().h>=0 && a.back().back().h>=0 && x+y<90);
    Mat t=trans(a);
    Z vx=variation(a),vy=variation(t);
    bool along_x=a.size()==1 || (x<=2*y+7 && (y>2*x+7 || (vx==vy?x<=y:vx>vy)));
    const Mat &s=along_x?a:t;
    Mat p(s.size(),Vec(s[0].size())),q=p;
    for(size_t j=0;j<s.size();j++)split(s[j],p[j],q[j]);
    if(along_x) {certify(p,x+1,y);certify(q,x+1,y);}
    else {certify(trans(p),x,y+1);certify(trans(q),x,y+1);}
}
int main() {
    int h,w;
    std::cin>>h>>w;
    ensure(h>0 && h<=256 && w>0 && w<=1024);
    Mat a(h,Vec(w));
    for(auto &r:a)for(auto &v:r) {
        std::cin>>v.h>>v.l;
        ensure(std::cin.good() && v.h>=-(Z(1)<<52) && v.h<=(Z(1)<<52) && v.l>=0 && v.l<base);
    }
    certify(a,0,0);
    std::cout<<leaves<<" "<<dx<<" "<<dy<<"\n";
}
