// Branch certificate for the bilayer Hessian. Only the real constants in
// tables.dat need transcendental evaluation. All other tests use binary64
// basic operations followed by outward enlargement by one representable.
#include <array>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <unordered_map>
#include <vector>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
#ifdef __FAST_MATH__
#error fast math unsupported
#endif
void check(bool test){if(!test){cerr<<"invalid arithmetic or file\n";abort();}}
inline double up(double a){check(isfinite(a));return nextafter(a,numeric_limits<double>::infinity());}
inline double dn(double a){check(isfinite(a));return nextafter(a,-numeric_limits<double>::infinity());}
struct I{
 double l,h;
 I(double x=0):l(x),h(x){}
 I(double a,double b):l(a),h(b){check(a<=b);}
};
ostream& operator<<(ostream& o,I x){return o<<"["<<x.l<<","<<x.h<<"]";}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){
 double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,t=a.h*b.h;
 return {dn(min({x,y,z,t})),up(max({x,y,z,t}))};
}
I operator/(I a,I b){
 check(b.l>0);return a*I(dn(1/b.h),up(1/b.l));
}
I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
I pos(I x){return {max(0.,x.l),max(0.,x.h)};}
struct Ind{
 int a,b;
 int width()const{return b-a;}
};
constexpr int Q=4096,Z=12551,N=128,R=2048;
constexpr double scale=68719476736.;
struct Wgt {I w,A,D,P,J;};
Wgt weights[R+1][N+1];
struct Shape {
 I p,A,B,F,J;
};
Shape combine(Shape a,Shape b){
 return {hull(a.p,b.p),hull(a.A,b.A),hull(a.B,b.B),hull(a.F,b.F),hull(a.J,b.J)};
}
struct Result{
 I s,p,g,AE,BE,A0,A2,B0,B2,U,V,r2;
 bool atzero;
 double upper;
};
struct Side{
 I speeds[Z+1];
 double low[Z+1],high[Z+1];
 Shape tree[14][Z+1];
 unordered_map<uint64_t,Result> memo;
 void read(ifstream& f){
    auto next=[&](){
     long long a,b;f>>a>>b;check(f.good() && abs(a)<(1LL<<52) && abs(b)<(1LL<<52));
     return I(double(a)/scale,double(b)/scale);
    };
    for(int j=0;j<=Z;j++){
        speeds[j]=next(); low[j]=speeds[j].l;high[j]=speeds[j].h;
        check(j==0 || high[j-1]<low[j]);
        tree[0][j]={next(),next(),next(),next(),next()};
    }
    for(int p=1;p<14;p++)for(int j=0;j+(1<<p)<=Z+1;j++)
        tree[p][j]=combine(tree[p-1][j],tree[p-1][j+(1<<(p-1))]);
 }
 I S(Ind x)const{return {low[x.a],high[x.b]};}
 Shape range(int a,int b)const{
    check(0<=a && a<=b && b<=Z);
    int p=31-__builtin_clz(unsigned(b-a+1));
    return combine(tree[p][a],tree[p][b+1-(1<<p)]);
 }
 Shape shape(I s)const{
    int a=clamp(int(upper_bound(high,high+Z+1,s.l)-high)-1,0,Z);
    int b=clamp(int(upper_bound(low,low+Z+1,s.h)-low)-1,0,Z);
    return range(a,b);
 }
 // Enclose an integral given coefficient ranges on consecutive bins
 // and cumulative weight intervals at the right endpoints.
 struct Acc{
    I prev,F;
    double l=0,h=0;
    void add(I a,I G){
        // lower and upper coefficient step functions treated separately
        l=dn(l+((I(prev.l)-a.l)*F).l);
        h=up(h+((I(prev.h)-a.h)*F).h);
        prev=a;F=G;
    }
    I result()const{return I(dn(l+(F*prev.l).l),up(h+(F*prev.h).h));}
 };
 Result calc(Ind x,Ind r,int stride){
    I s=S(x);
    Shape sp=range(x.a,x.b);
    Acc A0,A2,B0,B2,U,V;
    auto &lo=weights[r.a],&hi=weights[r.b];
    double largest=0;
    for(int k=stride;k<=N;k+=stride){
        double l=double(k-stride)/N,h=double(k)/N;
        I tt(l*l,h*h);
        I w(lo[k-stride].w.l,hi[k].w.h);
        Shape a=shape(s*w);
        largest=max(largest,a.A.h);
        I P(hi[k].P.l,lo[k].P.h);
        I J(hi[k].J.l,lo[k].J.h);
        A0.add(a.A,r.a==0 ? hi[k].A : hull(lo[k].A,hi[k].A));
        A2.add(a.A,I(hi[k].D.l,lo[k].D.h));
        B0.add(a.B,P);
        B2.add(a.B*tt,P);
        U.add(a.F*(I(1)-tt),P);
        V.add(a.J,J);
    }
    // For r including zero, only a lower A0 is used. The product r^2*A0
    // is bounded separately by r times the maximum coefficient.
    I r0(double(r.a)/R,double(r.b)/R);
    return {s,sp.p,s*sp.p,sp.A,sp.B,pos(A0.result()),pos(A2.result()),
            pos(B0.result()),pos(B2.result()),U.result(),pos(V.result()),pos(r0*r0),
            !r.a,(r0*largest).h};
 }
 Result get(Ind x,Ind r,int stride){
    uint64_t key=(uint64_t(x.a)<<46)|(uint64_t(x.b)<<32)|(uint64_t(r.a)<<20)|(uint64_t(r.b)<<8)|uint64_t(stride);
    auto i=memo.find(key);if(i!=memo.end())return i->second;
    return memo.emplace(key,calc(x,r,stride)).first->second;
 }
};
Side side[2];
struct Box{ Ind x,y,r,s; };
struct Counter{
 uint64_t cut=0,price=0,pass=0,fail=0,split=0;
 int depth=0;
} count0;
void report(){
 cerr<<"cut "<<count0.cut<<" price "<<count0.price<<" Hessian "<<count0.pass<<" unresolved "<<count0.fail<<" splits "<<count0.split<<" depth "<<count0.depth<<" cached "<<side[0].memo.size()<<" + "<<side[1].memo.size()<<"\n";
}
int test(const Box& box,int stride,bool verbose=false){
    Result z[]={side[0].get(box.x,box.r,stride),side[1].get(box.y,box.s,stride)};
    if(z[0].g.l+z[1].g.l<=0)return 0;
    I nu[2],E[2];I numerator,denominator;
    for(int j=0;j<2;j++){
        auto& a=z[j];
        auto g=z[1-j].g;
        nu[j]=I(max(0.,(I(g.l)/(I(g.l)+a.g.h)).l),min(1.,(I(g.h)/(I(g.h)+a.g.l)).h));
        // Weighted t^2 mean. The bound by 1/3 uses b decreasing.
        if(a.B0.l<=0)return 0;
        I m=a.B2/a.B0;
        m={max(0.,m.l),min(m.h,(I(1)/3).h)};
        E[j]=nu[j]*a.p*(a.A2-I(m.l)*a.A0.l);
        numerator=numerator+E[j];
        denominator=denominator+nu[j]*(I(1)-m);
        if(verbose)cerr<<"nu "<<nu[j]<<" p "<<a.p<<" A0 "<<a.A0<<" A2 "<<a.A2<<" m "<<m<<" B0 "<<a.B0<<" U "<<a.U<<" V "<<a.V<<"\n";
    }
    I den=I(max(denominator.l,(I(2)/3).l),max(denominator.h,(I(2)/3).l));
    double c=max(0.,(numerator/den).h);
    I price,d[2];
    bool strict=true;
    for(int j=0;j<2;j++){
        auto& a=z[j];
        d[j]=(I(a.A0.l)-I(c)/a.p)/a.B0;
        if(d[j].l<=0 || a.s.l<=0)strict=false;
        price=price+pos(d[j])*a.r2*a.s*a.s;
    }
    if(verbose)cerr<<"c "<<c<<" d "<<d[0]<<" "<<d[1]<<" price "<<price<<"\n";
    if(price.l>(I(29)/100).h)return 1;
    if(!strict)return 0;
    I hessian;
    for(int j=0;j<2;j++){
        auto& a=z[j];
        I r2A=a.atzero ? I(a.upper):a.r2*a.A0;
        I first=a.AE-I(c)/a.p-r2A*a.BE/a.B0;
        // Stronger endpoint bound: E - r^2 d B - c/p
        // = E-r^2 A0 B/B0 - c/p * (1-r^2 B/B0).
        first=first+I(c)/a.p*a.r2*a.BE/a.B0;
        I Kh=a.U+d[j]*a.V;
        if(verbose)cerr<<"first "<<first<<" Kh "<<Kh<<"\n";
        if(first.l<=0 || Kh.l<=0 || a.r2.h>=1)return 0;
        hessian=hessian+(I(2)*c*nu[j]*a.r2)/(a.p*(I(1)-a.r2)*Kh);
    }
    if(verbose)cerr<<"Hess "<<hessian<<"\n";
    if(hessian.h<1)return 2;
    return 0;
}
I V2(int j,Ind x,Ind r){
 I s=side[j].S(x),z=I(double(r.a)/R,double(r.b)/R);
 return pos(s*s*(I(1)-z*z));
}
void visit(Box b,int depth=0){
    count0.depth=max(count0.depth,depth);
    int lo=b.x.a+b.y.a,hi=b.x.b+b.y.b;
    if(lo*1000>3064*Q || hi*1000<1386*Q){++count0.cut;return;}
    I a=V2(0,b.x,b.r),c=V2(1,b.y,b.s);
    if(a.h<c.l||c.h<a.l){++count0.cut;return;}
    int stride=depth>=15?1:depth>=10?4:8;
    if(depth>4){
        int t=test(b,stride);
        if(t==1){++count0.price;return;}
        if(t==2){++count0.pass;return;}
    }
    array<Ind*,4> list={&b.x,&b.y,&b.r,&b.s};
    int choice=-1,score=0;
    for(int i=0;i<4;i++){
        int q=list[i]->width();
        if(q>1 && q*(i<2?1:5)>score){score=q*(i<2?1:5);choice=i;}
    }
    if(choice<0){
        ++count0.fail;
        if(count0.fail<=3){
            cerr<<"failure ";
            for(auto p:list)cerr<<p->a<<"-"<<p->b<<" ";cerr<<"\n";
            test(b,1,true);
        }
        if(count0.fail==10){report();exit(1);}
        return;
    }
    ++count0.split;
    auto ptr=list[choice];int end=ptr->b,mid=(ptr->a+end)/2;
    ptr->b=mid;visit(b,depth+1);
    ptr->a=mid;ptr->b=end;visit(b,depth+1);
}
int main(){
 ifstream f("tables.dat");
 long long q,z,t,r,unit;f>>q>>z>>t>>r>>unit;
 check(q==Q && z==Z && t==N && r==R && unit==scale);
 side[0].read(f);side[1].read(f);
 auto next=[&](){
     long long a,b;f>>a>>b;check(f.good() && abs(a)<(1LL<<52) && abs(b)<(1LL<<52));
     return I(double(a)/scale,double(b)/scale);
 };
 for(auto& row:weights)for(auto& p:row)p={next(),next(),next(),next(),next()};
 visit({{0,Z},{0,Z},{0,R},{0,R}});
 report();check(!count0.fail);cout<<"PASS\n";
}
