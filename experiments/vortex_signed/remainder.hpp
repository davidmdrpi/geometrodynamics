#pragma once
#include "../vortex_strip/strip.hpp"

// Magnitudes of the physical fields and their first derivatives.
struct Amplitudes {
    I s,w,r,c,diff,j,em,pz,pr,pc,pj,phi,pi0,pp,pb;
};
void nonlinear(const Coefficients& b,const Amplitudes& x,Fields& tail) {
    auto& [s,w,r,c,diff,j,em,pz,pr,pc,pj,phi,pi0,pp,pb]=x;
    auto& a=b.a;
    I k=a.fx[3],imbalance=pi0+h*phi;
    I lapse=a.wind*exponential(2*s),inv=a.inv*exponential(6*r);
    I H=a.flux*rem(2*s+6*r);
    I magnetic=a.magnetic*rem(2*w)+growth(2*w)*2*a.mag0*em+exponential(2*w)*sq(em);
    I dg2=j*(2*a.g+j);
    I V=a.pot*rem(2*s)+a.wind*alpha*(2*(sq(a.g)+vev)*sq(j)+sq(dg2)
                 +growth(2*s)*dg2*(2*(sq(a.g)+vev)+dg2));
    I dU=4*alpha*a.wind*(rem(2*s)*a.g*(sq(a.g)+vev)
                +(growth(2*s)*j)*(3*sq(a.g)+vev)+exponential(2*s)*sq(j)*(3*a.g+j));
    I wind=sq(b.polar)*(rem(2*diff)*sq(a.g)+growth(2*diff)*dg2+sq(j));
    I trig=exponential(2*k*b.radius);
    I ang=a.curv*(rem(2*(s+r))*(F0*trig+2)
                  +F0*trig*(growth(2*(s+r))*growth(2*c)+rem(2*c))/2);
    I chi=1.5*a.curv*trig*rem(2*(s+r+c));
    I n_inv=a.flux/(I(28)/100000);
    I M=2.25*lapse*sq(phi),L=n_inv*exponential(2*s+6*r)*sq(imbalance),B=inv*sq(pb)/m2;

    tail[0]=6*sq(pr)+V+(H+magnetic+wind)/2+1.5*ang
        +.5*(F0*sq(pc)+sq(pj)+kappa*(M+L+B+sq(pp)));
    tail[1]=sq(pz)+2*V+H+3*ang+wind+kappa*(M+L);
    tail[2]=pr*pz+(V+H)/2+magnetic/4+ang+kappa*(M/4+L/2+B/4);
    tail[3]=pc*pz+chi;
    tail[4]=(6*pr+pz)*em;
    tail[5]=pz*pj+sq(b.polar)*(rem(2*diff)*a.g+growth(2*diff)*j)+dU;
    tail[6]=pz*pp+2.25*a.wind*growth(2*s)*phi+h*n_inv*growth(2*s+6*r)*imbalance;
    tail[7]=(pz+6*pr)*pb+m2*a.wind*growth(2*s)*imbalance;
}

// Terms left after the signed first variation in lines.hpp.
void residuals(const Coefficients& b,const State& z,I time,Fields& tail,Fields& force) {
    auto& a=b.a;
    auto& f=b.slow;
    auto& y=z.y;
    auto& p=z.p;
    I t=speed0*time;
    I dz=p[1]+b.u*y[1],dj=p[5]+b.u*y[5];
    I ds=y[0]+3*y[2],dr=y[2],dw=y[1]+3*y[2];
    I s=ds+t*a.f[5],w=dw+t*a.f[6],r=dr+t*a.f[7],c=y[3]+t*a.f[8];
    I j=y[5]+t*f.j1,em=p[4]+speed0*f.e1+t*f.m1;
    I diff=y[0]+y[1]+t*(a.f[5]+a.f[6]);
    I pz=dz+speed0*(a.f[6]+3*a.f[7])+t*(a.fx[6]+3*a.fx[7]);
    I pr=p[2]+speed0*a.f[7]+t*a.fx[7],pc=p[3]+speed0*a.f[8]+t*a.fx[8];
    I pj=dj+speed0*f.j1+t*f.jx;
    I factor=b.phase?time:I(1);
    I phi=y[6]+factor*a.f[11],pi0=y[7]+factor*a.f[12];
    I pp=p[6]+factor*a.fx[11]+b.phase*a.f[11],pb=p[7]+factor*a.fx[12]+b.phase*a.f[12];
    nonlinear(b,{s,w,r,c,diff,j,em,pz,pr,pc,pj,phi,pi0,pp,pb},tail);
    for(int i=0;i<6;i++) {
        force[i]=t*f.residual[i];
        if(i<4) {
            force[i]=force[i]+a.acc[i]+(i<2?3*a.acc[2]:I(0));
        }
    }
    force[5]=force[5]+(wide(1.75)+b.radius)*a.acc[5];
    force[6]=factor*(f.residual[6]+h*f.packet0);
    force[7]=factor*(f.residual[7]+m2*h*f.packet1);
}
