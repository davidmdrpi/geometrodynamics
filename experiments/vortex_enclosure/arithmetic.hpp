#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>

#ifdef __FAST_MATH__
#error "Fast math invalidates the bounds"
#endif
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
using std::abs;
using std::max;
using std::min;

inline void require(bool ok, const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}

// Exact binary64 endpoints. Widen every elementary result (also at underflow).
inline double up(double a) {
    require(abs(a)<1e100,"endpoint overflow");
    return a+(abs(a)*0x1p-51+1e-290);
}
inline double down(double a) { return -up(-a); }

struct I {
    double l, h;
    I(double a=0): l(a), h(a) {}
    I(double a, double b): l(a), h(b) {}
    double mid() const { return (l+h)*.5; }
    double mag() const { return max(abs(l),abs(h)); }
    bool valid() const { return l <= h && l > -1e100 && h < 1e100; }
};
inline I pm(double x) { return {-x,x}; }
inline I operator-(I x) { return {-x.h,-x.l}; }
inline I operator+(I x,I y) { return {down(x.l+y.l), up(x.h+y.h)}; }
inline I operator-(I x,I y) { return x+(-y); }
inline I operator*(I x,I y) {
    double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {down(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
}
inline I operator/(I x,I y) {
    require(y.l>0,"positive denominator required");
    return x*I(down(1/y.h),up(1/y.l));
}
inline I exponential(I x) {
    require(x.valid() && x.mag() <= 128,"exponential range");
    I z=x*(1./1024), p=1;
    for(int i=14;i>0;--i) p=1+z*p/i;
    p=p+pm(1e-24); // 2 (1/8)^15 / 15! < 1e-24
    for(int i=0;i<10;++i) p=p*p;
    return p;
}
inline double exponential(double x) { return std::exp(x); }

// First slot encloses the predictor. Second encloses exact minus predictor.
struct Diff {
    I a,d;
    Diff(double x=0): a(x) {}
    Diff(I x): a(x) {}
    Diff(I x,I e): a(x),d(e) {}
};
inline Diff operator+(Diff x,Diff y) {return {x.a+y.a,x.d+y.d};}
inline Diff operator-(Diff x) {return {-x.a,-x.d};}
inline Diff operator-(Diff x,Diff y) {return x+(-y);}
inline Diff operator*(Diff x,Diff y) {return {x.a*y.a,x.d*(y.a+y.d)+x.a*y.d};}
inline Diff exponential(Diff x) {
    return {exponential(x.a), exponential(x.a+I(0,1)*x.d)*x.d};
}

// Polynomial on 0<=u<=1. For interval coefficients the last slot is
// an interval remainder times u^order. Predictor arithmetic is untrusted.
constexpr int order=8;
template<class C> struct Poly {
    std::array<C,order+1> c{};
    Poly(double v=0) {c[0]=v;}
    explicit Poly(I v) requires std::is_same_v<C,I> {c[0]=v;}
    C& operator[](int n) {return c[n];}
    const C& operator[](int n) const {return c[n];}
    friend Poly operator+(const Poly& a,const Poly& b) {
        Poly r;
        for(int i=0;i<=order;++i) r[i]=a[i]+b[i];
        return r;
    }
    friend Poly operator-(const Poly& a) {
        Poly r;
        for(int i=0;i<=order;++i) r[i]=-a[i];
        return r;
    }
    friend Poly operator-(const Poly& a,const Poly& b) {return a+(-b);}
    friend Poly operator*(const Poly& a,const Poly& b) {
        Poly r;
        for(int i=0;i<=order;++i)
            for(int j=0;j<=order-i;++j) r[i+j]=r[i+j]+a[i]*b[j];
        if constexpr(std::is_same_v<C,I>) {
            I tail, partial;
            for(int i=1;i<=order;++i) {
                partial=partial+b[order+1-i].mag();
                tail=tail+I(a[i].mag())*partial;
            }
            r[order]=r[order]+pm(tail.h);
        }
        return r;
    }
    friend Poly exponential(const Poly& x) {
        Poly r;
        r[0]=exponential(x[0]);
        for(int i=1;i<=order;++i) {
            for(int j=1;j<=i;++j) r[i]=r[i]+j*x[j]*r[i-j];
            r[i]=r[i]/i;
        }
        if constexpr(std::is_same_v<C,I>) {
            // For each fixed u, freeze x[order]. Bound the remainder of
            // exp(x) by the residual of r' = x' r from degree order on.
            I size, residual, partial;
            for(int j=1;j<=order;++j) {
                size=size+x[j].mag();
                partial=partial+r[order+1-j].mag();
                residual=residual+I(j)*x[j].mag()*partial;
            }
            require(size.h<.5,"shorter time polynomial needed");
            r[order]=r[order]+pm((2*residual/(order+1)).h);
        }
        return r;
    }
};
using Time=Poly<I>;
inline I range(const Time& p,I u) {
    I a=p[order];
    for(int j=order-1;j>=0;--j) a=p[j]+u*a;
    return a;
}
