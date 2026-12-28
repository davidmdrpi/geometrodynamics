#pragma once
#include "arithmetic.hpp"

constexpr int N=4;
template<class C> struct Rad {
    std::array<C,N+1> c{};
    C& operator[](int i) {return c[i];}
    const C& operator[](int i) const {return c[i];}
    friend Rad operator+(const Rad& a,const Rad& b) {
        Rad r;
        for(int i=0;i<=N;++i) r[i]=a[i]+b[i];
        return r;
    }
    friend Rad operator-(const Rad& a,const Rad& b) {
        Rad r;
        for(int i=0;i<=N;++i) r[i]=a[i]-b[i];
        return r;
    }
    friend Rad operator-(const Rad& a) { return Rad{}-a; }
    friend Rad operator*(const C& a,const Rad& b) {
        Rad r;
        for(int i=0;i<=N;++i) r[i]=a*b[i];
        return r;
    }
    friend Rad operator*(const Rad& a,const Rad& b) {
        Rad r;
        for(int i=0;i<=N;++i)
            for(int j=0;j<=N-i;++j) r[i+j]=r[i+j]+a[i]*b[j];
        return r;
    }
    Rad shift() const {
        Rad r;
        for(int i=1;i<=N;++i) r[i]=c[i-1];
        return r;
    }
    Rad derivative() const {
        Rad r;
        for(int i=1;i<=N;++i) r[i-1]=(2*i)*c[i];
        return r;
    }
};
template<class C> using State=std::array<Rad<C>,16>;
template<class C> C point(I x) {
    if constexpr(std::is_same_v<C,Poly<double>>) return C(x.mid());
    else return C(x);
}
template<class C> C inv(int i) {return point<C>(I(1)/i);}
template<class C> Rad<C> spatial_exp(const Rad<C>& a, C constant) {
    Rad<C> r;
    r[0]=constant;
    for(int n=1;n<=N;++n) {
        for(int j=1;j<=n;++j) r[n]=r[n]+j*a[j]*r[n-j];
        r[n]=inv<C>(n)*r[n];
    }
    return r;
}

struct Params {
    I N0,R0,T0,F,h,m2,lambda,alpha,vev2;
};
constexpr double K=.1875;

// s,w,r use logarithmic increments at zero. Pi positions at n>0 and
// all Pi velocities have the extra division by T. In the velocity slot
// for r keep w'+r' on axis, w'+3r' at nonzero orders.
template<class C> void rhs(const State<C>& x,const Params& p, State<C>& f,State<C>& damping) {
    using R=Rad<C>;
    const auto& [s,w,r,c,A,G,phi,pi,st,wt,b,ct,At,Gt,pt,bt]=x;
    R rt=b-wt,L=b;
    for(int i=1;i<=N;++i) rt[i]=inv<C>(3)*rt[i];
    L[0]=wt[0]+3*rt[0];
    C D=-L[0], F=point<C>(p.F), hc=point<C>(p.h), mass=point<C>(p.m2);
    C rho=point<C>(I(16)/1000), irho=62.5;
    C T=point<C>(p.T0)*exponential(w[0]+3*r[0]);
    C eps=irho*T, tt=T*T;
    I scale=p.T0/(p.R0*p.R0*p.R0);
    C tr=point<C>(scale*scale)*exponential(2*w[0]);
    R lapse=spatial_exp(2*s,tt*point<C>(p.N0*p.N0)*exponential(2*w[0]));
    R curvature=spatial_exp(2*(s-r),tt*point<C>(p.N0*p.N0/(p.R0*p.R0))*exponential(2*(w[0]-r[0])));
    R pot=spatial_exp(2*s-6*r,point<C>(scale*scale*p.N0*p.N0)*exponential(4*w[0]));
    R gauge=spatial_exp(-2*w,T*point<C>(1/(p.N0*p.N0))*exponential(-2*w[0]));
    R wind=spatial_exp(2*(s-w),C(1)), drop;
    for(int i=0;i<N;++i) drop[i]=wind[i+1];
    for(int j=1;j<=N;++j)
        drop[N]=drop[N]+inv<C>(N+1)*(2*j)*(s[j]-w[j])*wind[N+1-j];

    // The sine and cosine at zero are bounded external inputs. No phase
    // approximation or library trigonometry enters the validated calculation.
    R co,si;
    co[0]=si[0]=point<C>(pm(1));
    for(int i=1;i<=N;++i)
        for(int j=1;j<=i;++j) {
            C a=inv<C>(i)*(2*j)*c[j];
            co[i]=co[i]-a*si[i-j];
            si[i]=si[i]+a*co[i-j];
        }
    R one;
    one[0]=1;
    R dw=w.derivative(),dr=r.derivative(),dc=c.derivative(),dA=A.derivative();
    R dG=G.derivative(),dp=phi.derivative(),db=pi.derivative();
    R vol=dw+3*dr,mag=2*A+dA.shift(),gx=G+dG.shift();
    auto dot=[&](const R& a,const R& b) {return eps*(a*b).shift();};
    R imb=T*pi-hc*phi;
    imb[0]=pi[0]-hc*phi[0];
    R wall=pot*(point<C>(I(28)/100000)*one+K*(imb*imb));
    R vector=K*point<C>(1/p.m2)*spatial_exp(-6*r,tr)*(bt*bt-dot(db,db));
    R field=gauge*(T*(mag*mag)-rho*(At*At).shift());
    R vortex=rho*T*(G*G).shift()-point<C>(p.vev2)*one;
    R vacuum=lapse*(point<C>(p.lambda)*one+point<C>(p.alpha)*(vortex*vortex));
    R scalar=(K*2.25)*lapse*(phi*phi);
    R winding=tt*wind*(G*G);
    R W=eps*(dw+vol)+dot(dw,vol)+.5*vacuum+.75*field+winding+.25*scalar+.75*vector;
    R H=eps*dr+dot(dr,vol)+.5*vacuum-.25*field+.5*F*curvature*(one-co)-2*curvature+.25*scalar-.25*vector;
    R S=.5*(vacuum+.5*field+F*dot(dc,dc)-W-3*H+2*eps*dw+dot(dw,dw)
            +3*dot(dr,dr)+tt*(gx*gx)-rho*T*(Gt*Gt).shift()+.5*scalar+K*dot(dp,dp))
            +3*rt*(wt+rt)-.5*F*(ct*ct)-(.5*K)*(pt*pt)-wall+.25*vector;
    // Add the bare second derivatives before combining the volume equations.
    auto second=[&](R a) {
        for(int i=0;i<=N;++i) a[i]=eps*(2*i+1)*a[i];
        return a;
    };
    W=W+second(dw);
    H=H+second(dr);
    R B=W+H;
    L[0]=0;
    f[8]=S+second(s.derivative());
    f[9]=W-.5*wall-L*wt;
    f[10]=W+3*H+wall-L*L;
    f[10][0]=B[0];
    f[11]=eps*dc+dot(dc,vol)-1.5*curvature*si+second(dc)-L*ct;
    R shear=wt-3*rt;
    shear[0]=0;
    f[12]=eps*(3*dA+(3*dr-dw)*mag)+second(dA)+shear*At;
    f[13]=eps*(3*dG+vol*gx-drop*G)-4*point<C>(p.alpha)*lapse*vortex*G+second(dG)-L*Gt;
    f[14]=eps*dp+dot(vol,dp)-2.25*lapse*phi+hc*pot*imb+second(dp)-L*pt;
    f[15]=eps*db+dot(dw-3*dr,db)-mass*T*spatial_exp(2*s,point<C>(p.N0*p.N0)*exponential(2*w[0]))*imb
          +second(db)-shear*bt;
    f[8][0]=f[9][0];
    for(int i=0;i<8;++i) {
        f[i]=(i==2 ? rt : x[i+8]);
        for(int n=0;n<=N;++n) {
            damping[i][n]=(n-int(i==7 && n>0))*D;
            damping[8+i][n]=n*D;
        }
    }
    f[7][0]=T*bt[0];
    for(int n=0;n<=N;++n) {
        if(n) {
            damping[8][n]=(n+1)*D;
            damping[10][n]=(n-1)*D;
        }
        damping[12][n]=n*D-2*wt[0];
        damping[15][n]=n*D+wt[0]-3*rt[0];
    }
}
