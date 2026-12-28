// Uniform Taylor bounds on the continuum initial constraints, including the axis.
#include "../vortex_enclosure/arithmetic.hpp"
#include <iostream>
#include <iomanip>
#include <vector>
#include <cfenv>

using namespace std;
constexpr int degree=240;
using Coeff=array<I,degree+1>;
I wide(double x) {return {down(x),up(x)};}
const I pi=wide(3.141592653589793);
I read_number() {
    double a;
    require(bool(cin>>a) && abs(a)<10,"bad input");
    return wide(a);
}

Coeff read_series(bool odd=false, bool fix=false, I target=0) {
    Coeff a{};
    for(int k=odd?1:(fix?2:0);k<=degree;k+=2) a[k]=read_number();
    if(fix) {
        a[0]=target;
        for(int k=2;k<=degree;k+=2) a[0]=a[0]-a[k];
    }
    return a;
}

// sin and cos at multiples of pi/(2m), reduced to [0,pi/2].
struct Table {
    vector<I> s,c;
    int m;
    explicit Table(int cells):m(cells) {
        for(int j=0;j<=m;++j) {
            I t=pi*j/(2*m), z=-t*t, a=1,b=1;
            for(int i=13;i>=1;--i) {
                a=1+z*a/((2*i)*(2*i+1));
                b=1+z*b/((2*i)*(2*i-1));
            }
            s.push_back(t*a+pm(1e-21));
            c.push_back(b+pm(1e-21));
        }
    }
    pair<I,I> lookup(int n) const {
        int k=n%(4*m);
        if(k>=2*m) {
            auto [a,b]=lookup(k-2*m);
            return {-a,-b};
        }
        if(k>m) return {s[2*m-k],-c[2*m-k]};
        return {s[k],c[k]};
    }
};
struct Basis {
    array<Time,degree+1> s,c;
    Basis(const Table& table,int j) {
        for(int k=0;k<=degree;++k) {
            auto [a,b]=table.lookup(k*j);
            I h=pi*k/(2*table.m), d=1;
            for(int i=0;i<order;++i) {
                s[k][i]=a*d;
                c[k][i]=b*d;
                I t=a;
                a=b;
                b=-t;
                d=d*h/(i+1);
            }
            s[k][order]=c[k][order]=pm(d.h);
        }
    }
    Time sum(const Coeff& z,bool sine=false) const {
        Time r;
        for(int k=0;k<=degree;++k) if(z[k].mag())
            for(int i=0;i<=order;++i)
                r[i]=r[i]+z[k]*(sine?s[k]:c[k])[i];
        return r;
    }
};
Coeff deriv(Coeff a,I omega) {
    for(int k=0;k<=degree;++k) if(a[k].mag()) a[k]=-a[k]*omega*k;
    return a;
}
// cot(theta) sin(2j theta), or cot(theta) [cos(2j theta)-1].
Coeff cot_product(const Coeff& a,bool sine) {
    Coeff z{};
    I tail;
    for(int k=degree;k>0;k-=2) {
        z[k]=(sine?1:-1)*(a[k]+2*tail);
        tail=tail+a[k];
    }
    if(sine) z[0]=tail;
    return z;
}
Time square(const Time& a) {return a*a;}
I span(const Time& a) {return range(a,I(0,1));}
Time cosine(const Time& x) {
    require(span(x).mag()<4,"cosine domain");
    Time z=-square(.125*x), v=1;
    for(int i=10;i>0;--i) v=1+Time(I(1)/(2*i*(2*i-1)))*z*v;
    v[0]=v[0]+pm(1e-26);
    for(int i=0;i<3;++i) v=2*square(v)-1;
    return v;
}

int main(int argc,char** argv) {
    require(argc==2 && fegetround()==FE_TONEAREST,"rounding mode");
    int cells=stoi(argv[1]);
    require(cells>=512 && cells<=16384,"grid");
    Table table(cells);
    I end=read_number(), omega=pi/(2*end), dl=end/cells;
    int phase;
    require(bool(cin>>phase) && (phase==0 || phase==1),"phase");
    Coeff l=read_series(), w=read_series(false,true), r=read_series(), c=read_series(true),
          g=read_series(), fs=read_series(false,true), fw=read_series(), fr=read_series(),
          fc=read_series(true), fz=read_series(true), fg=read_series(), q=read_series(), b=read_series();
    Coeff lf{}, sf{};
    for(int k=0;k<=degree;k+=2) {
        lf[k]=fw[k]+3*fr[k];
        sf[k]=fs[k]-fw[k];  // cot_product() uses only the nonconstant modes
    }
    fs[0]=fs[0]+fw[0];
    for(int k=2;k<=degree;k+=2) fs[0]=fs[0]+fw[k];
    Time O(omega), F(wide(2.976083726075489)), beta(wide(.005335967691207192)),
         alpha(wide(2480888.1301937094)), vev(wide(.000045346663813985004)),
         lambda(wide(.022779176649979804)), massInv(I(1)/wide(7.094728915022598));
    I length, volume, meanA, meanE, absA, residual;
    Time reference(I(phase?37545:36830)/1000000000);
    double peakR=0;
    double peakA=0, peakOne=0;
    double hi[12]={};
    for(int j=0;j<cells;++j) {
        Basis t(table,j);
        auto value=[&](const Coeff& a){return t.sum(a);};
        auto dx=[&](const Coeff& a){return t.sum(deriv(a,omega),true);};
        auto dd=[&](const Coeff& a){return -value(deriv(deriv(a,omega),omega));};
        auto cot=[&](const Coeff& a){return O*value(cot_product(deriv(a,omega),true));};
        Time S=t.s[1], C=t.c[1], L=value(l), W=value(w), R=value(r), G=value(g);
        Time N=exponential(L), A=dx(l), D=dx(w), H=dx(r), Z=exponential(-6*R);
        Time B=beta*exponential(-3*R-L), mag=square(B);
        Time flux=Time(I(28)/100000)*Z;
        Time pot=lambda+alpha*square(square(S*G)-vev);
        Time U=exponential(W)*Time(I(1)/omega), circle=U*S;
        Time background=square(N)*(-dd(w)-square(D)+square(O)-3*dd(r)-6*square(H)
            -3*D*H-2*cot(w)-3*cot(r)+(3-.75*F*(1+cosine(2*value(c))))*exponential(-2*R)
            -pot-.5*(flux+mag+F*square(dx(c))+square(O*G*exponential(-W))
                      +square(S*dx(g)+O*C*G)));
        Time error=square(N)*(-2*pot+2*flux+mag-4*(dd(l)+square(A)+cot(l)+A*(D+3*H)));
        Time st=value(fs), wt=value(fw), rt=value(fr), ct=value(fc), electric=circle*value(fz);
        Time mom=N*(-dx(lf)+A*value(lf)+O*t.sum(cot_product(sf,false),true)
            +D*(st-wt)+3*H*(st-rt)-F*dx(c)*ct-B*electric-(S*dx(g)+O*C*G)*circle*value(fg));
        Time kinetic=st*value(lf)+3*rt*(wt+rt)-.5*(F*square(ct)+square(electric)+square(circle*value(fg)));
        Time packet=.09375*(phase?square(value(q))+Z*massInv*square(value(b)):
              square(N)*(square(dx(q))+(2.25+Time(I(56)/100000)*Z)*square(value(q))));
        Time jac=exponential(W+3*R-L)*Time(I(1)/omega);
        I weight=span(S*jac)*dl;
        I k=span(kinetic);
        I source=span(background+reference*kinetic-packet);
        I partial=residual+I(0,1)*weight*source;
        residual=residual+weight*source;
        volume=volume+weight;
        length=length+dl*span(exponential(-L));
        meanA=meanA+k*weight;
        meanE=meanE+span(packet)*weight;
        absA=absA+k.mag()*weight;
        // The first cell uses sin(theta')/sin(theta) <= 1 on the prefix.
        I denom=span(jac*square(N));
        if(j==0) {
            I u=dl*span(jac)/denom;
            peakR=(u*source).mag();
            peakOne=u.h;
            peakA=(u*k.mag()).h;
        } else {
            denom=denom*table.s[j];
            peakR=max(peakR,(partial/denom).mag());
            peakOne=max(peakOne,(volume/denom).h);
            peakA=max(peakA,(absA/denom).h);
        }
        I vals[]={span(N),span(exponential(-L)),span(N*A),span(square(N)*pot),
                  span(square(N)*flux),span(square(N)*mag),span(background),span(error),
                  span(mom),span(packet),span(st),span(4*(st+value(lf)))};
        for(int i=0;i<12;++i) hi[i]=max(hi[i],vals[i].mag());
        require(span(electric).mag()<1 && span(N*B*electric).mag()<2,"electric coefficients");
    }
    cout<<setprecision(17)<<length.h<<" "<<peakOne<<" "<<peakA<<" "
        <<(meanA/volume).l<<" "<<(meanA/volume).h<<" "
        <<(meanE/volume).l<<" "<<(meanE/volume).h;
    cout<<" "<<(residual/volume).mag()<<" "<<peakR;
    for(double a:hi) cout<<" "<<a;
    cout<<"\n";
}
