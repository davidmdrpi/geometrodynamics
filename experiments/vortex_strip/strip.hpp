#pragma once
#include "slow.hpp"
#include <functional>

// Ordered as Q=s+3r, Z=w+3r, r, chi, Maxwell, physical g, phi, Pi.
// Maxwell uses e +/- m in place of the two null derivatives.
struct State {
    Fields y{},p{},memory{};
};

struct Coefficients {
    Free a;
    I iw,u,polar,radius;
    bool weighted,affine;
    int phase;
    Slow slow;
    Coefficients(const array<Coeff,13>& rows,I end,I rho) {
        radius=rho;
        constexpr int cells=512;
        Table table(cells);
        I omega=pi/(2*end),step=end/cells,d=step+rho*1.015625;
        for(int j=0;j<cells;j++) a.cell(table,j,d,omega,step,rho,rows,std::ref(slow));
        // Qx before finish() bounds ||W_xx||.
        I ww=a.Qx,www=a.Qxx;
        a.finish();
        // On the real cell W >= sin(theta_left) exp(w_min)/omega.
        // Off the axis the imaginary part also gives a lower bound via
        // W(x+iy) = W(x) + iy W'(x) + O(y^2).
        for(int j=0;j<cells;j++) {
            FourierJets t(table,j,d,omega);
            Jet l=t.get(rows[0]),w=t.get(rows[1]);
            I real=table.s[j]*exponential(w.p[0]-step*wide(1.84)*a.fx[1])/omega;

            I coord=wide(1.84)*(j+1)*step;
            I imag=rho*(I(1)/wide(1.84)-www*(sq(coord)/2+sq(rho)/6));
            I den=max(imag.l,(real-.5*sq(rho)*ww).l);
            require(den.l>0,"polar denominator");
            iw=max(iw.h,(I(1)/den).h);
            polar=max(polar.h,(expj(l).sum()/den).h);
        }
        u=iw*a.wx;
    }
};

I growth(I x) {return exponential(x)-1;}

// Sizes of the first-order characteristic sources on either line.
Fields source(const Coefficients& b,const State& z) {
    auto& a=b.a;
    const auto& [Q,Z,r,c,unused,j,phi,pi0]=z.y;
    const auto& [pq,tz,pr,pc,em,tj,pp,pb]=z.p;
    I pz=tz+(b.weighted?b.u*Z:I(0)),pj=tj+(b.weighted?b.u*j:I(0));
    I h0=a.fx[2],k=a.fx[3],D=(b.weighted?I(0):b.u)+3*h0;
    I s=Q+3*r,w=Z+3*r;
    I lapse=a.wind*exponential(2*s),inv=a.inv*exponential(6*r);
    I H=a.flux*growth(2*s+6*r);
    I magnetic=a.magnetic*growth(2*w)+exponential(2*w)*(2*a.mag0*em+sq(em));
    I dg2=j*(2*a.g+j);
    I V=a.pot*growth(2*s)+lapse*alpha*dg2*(2*(sq(a.g)+vev)+dg2);
    I dU=4*alpha*(a.wind*growth(2*s)*a.g*(sq(a.g)+vev)
                    +lapse*j*(3*sq(a.g)+vev+3*a.g*j+sq(j)));
    I delta=growth(2*(Q+Z)),wind=sq(b.polar)*(delta*sq(a.g)+(1+delta)*dg2);
    I trig=exponential(2*a.fx[3]*b.radius);
    I ang=a.curv*(growth(2*(s+r))*(F0*trig+2)
                   +exponential(2*(s+r))*F0*trig*growth(2*c)/2);
    I chi=1.5*a.curv*trig*growth(2*(s+r+c));
    I imbalance=pi0+h*phi;
    I M=2.25*lapse*sq(phi),L=lapse*inv*sq(imbalance),B=inv*sq(pb)/m2;
    I r0=a.acc[2];
    I q=a.acc[0]+3*r0+12*h0*pr+6*sq(pr)+V+(H+magnetic+wind)/2+1.5*ang
         +.5*(F0*pc*(2*k+pc)+pj*(2*a.gx+pj)+kappa*(M+L+B+sq(pp)));
    I vol=a.acc[1]+3*r0+(b.weighted?6*h0*tz+a.radial_volume*Z:2*D*pz)+sq(pz)+2*V+H+3*ang+wind+kappa*(M+L);
    I R=r0+D*pr+pr*pz+h0*tz+(b.weighted?a.hu*Z:I(0))+(V+H)/2+magnetic/4+ang+kappa*(M/4+L/2+B/4);
    I C=a.acc[3]+D*pc+(k+pc)*pz+chi;
    I E=D*em+(6*pr+pz)*(a.mag0+em);
    I G=(wide(1.75)+b.radius)*a.acc[5]+(b.weighted?3*h0*tj+a.radial_vortex*j:D*pj+sq(b.polar)*j)
         +pz*(a.gx+pj)+sq(b.polar)*delta*(a.g+j)+dU;
    I P=D*pp+pz*pp+lapse*(2.25*phi+h*inv*imbalance);
    I J=D*pb+(pz+6*pr)*pb+m2*lapse*imbalance;
    return {q,vol,R,C,E,G,P,J};
}

I rem(I x) {return .5*sq(x)*exponential(x);}
const I speed0=wide(.0062);

// Subtract the full static first variation on the affine predictor.
// Bounds on quadratic and higher terms always use the full solution.
Fields moving_source(const Coefficients& b,const State& z,I time) {
    auto& a=b.a;
    auto& f=b.slow;
    auto& y=z.y;
    auto& p=z.p;
    I t=speed0*time,h0=a.fx[2],k=a.fx[3],D=3*h0;
    I dz=p[1]+b.u*y[1],dj=p[5]+b.u*y[5];
    I ds=y[0]+3*y[2],dr=y[2],dw=y[1]+3*y[2];
    I s=ds+t*a.f[5],w=dw+t*a.f[6],r=dr+t*a.f[7],c=y[3]+t*a.f[8];
    I j=y[5]+t*f.j1,em=p[4]+speed0*f.e1+t*f.m1;
    I diff=y[0]+y[1]+t*(a.f[5]+a.f[6]);
    I pz=dz+speed0*(a.f[6]+3*a.f[7])+t*(a.fx[6]+3*a.fx[7]);
    I pr=p[2]+speed0*a.f[7]+t*a.fx[7],pc=p[3]+speed0*a.f[8]+t*a.fx[8];
    I pj=dj+speed0*f.j1+t*f.jx;
    I lapse=a.wind*exponential(2*s),inv=a.inv*exponential(6*r);
    I H=a.flux*rem(2*s+6*r);
    I magnetic=a.magnetic*rem(2*w)+growth(2*w)*2*a.mag0*em+exponential(2*w)*sq(em);
    I dg2=j*(2*a.g+j);
    I V=a.pot*rem(2*s)+a.wind*alpha*(2*(sq(a.g)+vev)*sq(j)+sq(dg2)
                 +growth(2*s)*dg2*(2*(sq(a.g)+vev)+dg2));
    I dU=4*alpha*a.wind*((2*ds+rem(2*s))*a.g*(sq(a.g)+vev)
                +(y[5]+growth(2*s)*j)*(3*sq(a.g)+vev)+exponential(2*s)*sq(j)*(3*a.g+j));
    I wind=sq(b.polar)*(rem(2*diff)*sq(a.g)+growth(2*diff)*dg2+sq(j)+2*a.g*y[5]);
    I trig=exponential(2*k*b.radius);
    I ang=a.curv*(rem(2*(s+r))*(F0*trig+2)
                  +F0*trig*(growth(2*(s+r))*growth(2*c)+rem(2*c))/2);
    I chi=1.5*a.curv*trig*rem(2*(s+r+c));
    I factor=b.phase?time:I(1);
    I phi=y[6]+factor*a.f[11],pi0=y[7]+factor*a.f[12],imbalance=pi0+h*phi;
    I pp=p[6]+factor*a.fx[11]+b.phase*a.f[11],pb=p[7]+factor*a.fx[12]+b.phase*a.f[12];
    I n_inv=a.flux/(I(28)/100000);
    I M=2.25*lapse*sq(phi),L=n_inv*exponential(2*s+6*r)*sq(imbalance),B=inv*sq(pb)/m2;
    Fields out{};
    for(int i=0;i<6;i++) {
        out[i]=t*f.residual[i];
        if(i<4) {
            out[i]=out[i]+a.acc[i]+(i<2?3*a.acc[2]:I(0));
            for(int k1=0;k1<6;k1++)
                out[i]=out[i]+f.reaction[i][k1]*(k1==4?p[4]:y[k1]);
        }
    }
    out[0]=out[0]+12*h0*p[2]+6*sq(pr)+V+(H+magnetic+wind)/2+1.5*ang
        +F0*(k*p[3]+.5*sq(pc))+a.gx*dj+.5*(sq(pj)+kappa*(M+L+B+sq(pp)));
    out[1]=out[1]+6*h0*p[1]+a.radial_volume*y[1]+sq(pz)+2*V+H+3*ang+wind+kappa*(M+L);
    out[2]=out[2]+D*p[2]+pr*pz+h0*p[1]+a.hu*y[1]+(V+H)/2+magnetic/4+ang+kappa*(M/4+L/2+B/4);
    out[3]=out[3]+D*p[3]+k*dz+pc*pz+chi;
    out[4]=out[4]+D*p[4]+(6*p[2]+dz)*a.mag0+(6*pr+pz)*em;
    out[5]=out[5]+(wide(1.75)+b.radius)*a.acc[5]+D*p[5]+a.radial_vortex*y[5]+dz*a.gx+pz*pj
        +sq(b.polar)*((2*(y[0]+y[1])+rem(2*diff))*a.g+growth(2*diff)*j)+dU;
    I free_mix=y[7]+h*y[6];
    out[6]=factor*(f.residual[6]+h*f.packet0)+D*p[6]+pz*pp
        +2.25*a.wind*(y[6]+growth(2*s)*phi)
        +h*n_inv*(free_mix+growth(2*s+6*r)*imbalance);
    out[7]=factor*(f.residual[7]+m2*h*f.packet1)+D*p[7]+(pz+6*pr)*pb
        +m2*a.wind*(free_mix+growth(2*s)*imbalance);
    return out;
}
