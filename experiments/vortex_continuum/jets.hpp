#pragma once
#include "../vortex_launch/fourier.hpp"

// Proper-distance Taylor series on |ell - left| <= d. Keep an l1
// bound on *all* coefficients above K, not just the value on a real cell.
#ifdef VORTEX_TRAJECTORY
constexpr int K=32;
#else
constexpr int K=16;
#endif
I sq(I a) {return a*a;}
I mag(I a) {return I(a.mag());}
struct Jet {
    array<I,K+1> p{};
    I tail;
    Jet(I a=0) {p[0]=a;}
    Jet(double a):Jet(I(a)) {}
    I sum(int first=0) const {
        I s=tail;
        for(int i=first;i<=K;i++) s=s+mag(p[i]);
        return s;
    }
};
Jet operator+(Jet a,const Jet& b) {
    for(int i=0;i<=K;i++) a.p[i]=a.p[i]+b.p[i];
    a.tail=a.tail+b.tail;
    return a;
}
Jet operator-(Jet a) {
    for(auto& x:a.p) x=-x;
    return a;
}
Jet operator-(Jet a,const Jet& b) {return a+(-b);}
Jet operator*(const Jet& a,const Jet& b) {
    Jet c;
    I extra=b.tail;
    c.tail=a.tail*b.sum();
    for(int i=0;i<=K;i++) {
        for(int j=0;j<=K-i;j++) c.p[i+j]=c.p[i+j]+a.p[i]*b.p[j];
        c.tail=c.tail+mag(a.p[i])*extra;
        extra=extra+mag(b.p[K-i]);
    }
    return c;
}
Jet sq(const Jet& a) {return a*a;}

// y'=p'y, or (sin p,cos p)'=p'(cos p,-sin p), first for
// polynomial p. Bound omitted coefficients with the same recurrence.
pair<Jet,Jet> compose(const Jet& a,bool trig=false) {
    Jet y,z;
    if(trig) {
        I x=a.p[0]/8, r=-sq(x), s=1,c=1;
        require(x.mag()<.5,"angle");
        for(int j=12;j>0;j--) {
            s=1+r*s/(2*j*(2*j+1));
            c=1+r*c/(2*j*(2*j-1));
        }
        s=s*x+pm(1e-25);
        c=c+pm(1e-25);
        for(int j=0;j<3;j++) {
            I sc=2*s*c;
            c=2*c*c-1;
            s=sc;
        }
        y.p[0]=s;
        z.p[0]=c;
    } else y.p[0]=exponential(a.p[0]);
    I top,omitted,weight;
    for(int i=1;i<=K;i++) {
        for(int j=1;j<=i;j++) {
            I f=j*a.p[j];
            y.p[i]=y.p[i]+f*(trig?z:y).p[i-j];
            if(trig) z.p[i]=z.p[i]-f*y.p[i-j];
        }
        y.p[i]=y.p[i]/i;
        z.p[i]=z.p[i]/i;
    }
    for(int j=1;j<=K;j++) {
        top=top+max(y.p[K+1-j].mag(),z.p[K+1-j].mag());
        I m=j*mag(a.p[j]);
        omitted=omitted+m*top;
        weight=weight+m;
    }
    I tail=omitted/(K+1-weight);
    // For trig, each input perturbation order uses either sine or cosine.
    I size=max(y.sum().h,z.sum().h);
    y.tail=z.tail=tail+(size+tail)*(exponential(a.tail)-1);
    return {y,z};
}
Jet expj(const Jet& a) {return compose(a).first;}

struct FourierJets {
    array<array<I,K+2>,degree+1> co,si;
    FourierJets(const Table& t,int cell,I d,I omega) {
        for(int k=0;k<=degree;k++) {
            auto [s,c]=t.lookup(k*cell);
            I f=1,u=k*omega*d;
            for(int j=0;j<=K;j++) {
                si[k][j]=s*f;
                co[k][j]=c*f;
                I tmp=s;
                s=c;
                c=-tmp;
                f=f*u/(j+1);
            }
            si[k][K+1]=co[k][K+1]=f/(1-u/(K+2));
        }
    }
    Jet get(const Coeff& a,bool sine=false) const {
        Jet v;
        for(int k=0;k<=degree;k++) if(a[k].mag()) {
            const auto& b=(sine?si:co)[k];
            for(int j=0;j<=K;j++) v.p[j]=v.p[j]+a[k]*b[j];
            v.tail=v.tail+mag(a[k])*b[K+1];
        }
        return v;
    }
};
