#pragma once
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
