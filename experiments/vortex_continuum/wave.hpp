#pragma once
#include "launch.hpp"

// Absolute norms of reference and change. Products include the cross term.
struct Pair {
    I base,change;
    Pair(I a=0,I b=0):base(a),change(b) {}
    I sum() const {return base+change;}
};
Pair operator+(Pair x,Pair y) {return {x.base+y.base,x.change+y.change};}
Pair operator*(Pair x,Pair y) {
    return {x.base*y.base,x.sum()*y.change+x.change*y.base};
}
Pair square(Pair a) {return a*a;}
I growth(I a) {return exponential(a)-1;}

// Bound every mixed derivative of the eight accelerations, measured
// at time zero. H is a candidate bound, checked with strict slack.
Fields image(const Free& a,const Data& d,I r,I c,const Fields& H) {
    Fields delta,T,dx,dy;
    array<Pair,8> X,Y;
    I t=r/c,x=wide(1.75)+r;
    for(int i=0;i<8;i++) {
        delta[i]=t*d.v[i]+.5*sq(t)*H[i];
        dx[i]=t*d.dv[i]+t*H[i]/c;
        dy[i]=d.dv[i]/c+H[i]/sq(c);
        X[i]={d.dx[i],dx[i]+(i<3?d.psix:I(0))};
        Y[i]={d.dxx[i],dy[i]+(i<3?d.pp:I(0))};
        T[i]=d.v[i]+t*H[i];
    }
    I ds=2*(d.psi+delta[0]),dr=6*(d.psi+delta[2]);
    I lapse=a.wind*exponential(ds),inv=a.inv*exponential(dr);
    I curv=a.curv*exponential(2*(delta[0]+delta[2]));
    I flux=a.flux*growth(ds+dr);
    Pair volume=X[1]+Pair(3)*X[2],polar=Y[1]+Pair(3)*Y[2];
    I time=T[1]+3*T[2];
    I gauge=exponential(d.psi+delta[1]);
    Pair mag0(a.mag0,a.mag0*growth(d.psi+delta[1])+gauge*d.ang*(2*delta[4]+x*dx[4]));
    I field=square(mag0).change+sq(gauge*(wide(.0064)*a.circle*a.f[9]+d.ang*x*t*H[4]));
    Pair gg(a.g,x*delta[5]),G(a.G,delta[5]),gx(a.gx,delta[5]+x*dx[5]);
    Pair vortex=square(gg)+Pair(vev);
    I vacuum=a.pot*growth(ds)+lapse*alpha*square(vortex).change;
    I e0=a.wind*sq(d.ang),de=2*(delta[0]+delta[1]);
    I winding=e0*(sq(a.G)*growth(de)+exponential(de)*square(G).change);
    I phi=d.rad+delta[6],imbalance=delta[7]+h*phi;
    I mass=2.25*lapse*sq(phi),imb=lapse*inv*sq(imbalance);
    I vector=inv*(sq(X[7].sum())+sq(T[7]))/m2;
    I W=Y[1].change+polar.change+(X[1]*volume).change+T[1]*time+(vacuum+flux)/2
        +.75*field+winding+kappa*(mass/4+imb/2+.75*vector);
    I R=Y[2].change+(X[2]*volume).change+T[2]*time+(vacuum+flux)/2+field/4
        +a.curv*(F0*exponential(2*r*d.dx[3])*growth(2*(delta[0]+delta[2]+delta[3]))
                +2*growth(2*(delta[0]+delta[2])))+kappa*(mass/4+imb/2+vector/4);
    I S=(vacuum+flux+field/2+F0*(square(X[3]).change+sq(T[3]))+W+3*R+2*Y[1].change
        +square(X[1]).change+3*square(X[2]).change+sq(T[1])+3*sq(T[2])+square(gx).change+sq(x*T[5])
        +kappa*(mass/2+imb+vector/2+sq(X[6].sum())+sq(T[6])))/2;
    I C=Y[3].change+(X[3]*volume).change+T[3]*time
        +1.5*a.curv*exponential(2*r*d.dx[3])*growth(2*(delta[0]+delta[2]+delta[3]));
    I Z=3*Y[4].change+(polar*Pair(a.Q*a.mag0,2*delta[4]+x*dx[4])).change+time*T[4];
    // For the change in the winding quotient split at x=a0 to avoid applying the
    // worst inverse W/x (near the equator) to the removable pole.
    I a0=.125;
    I near=exponential(2*((a0+r)*(d.dx[0]+d.dx[1])+delta[0]+delta[1]))
           *(dy[0]+dy[1]);
    I far=sq(a.far)*growth(de);
    I near0=exponential(2*(a0+r)*(d.dx[0]+d.dx[1]))*(d.dxx[0]+d.dxx[1]);
    I far0=sq(a.far)+I(1)/sq(a0-r);
    Pair divided(max(near0.h,far0.h),max(near.h,far.h));
    I U=3*dy[5]+(polar*gx).change+time*T[5]+(divided*G).change
        +4*alpha*(Pair(a.wind,a.wind*growth(ds))*vortex*G).change;
    I P=Y[6].sum()+volume.sum()*X[6].sum()+time*T[6]+lapse*(2.25*phi+h*inv*imbalance);
    I B=Y[7].sum()+volume.sum()*X[7].sum()+time*T[7]+m2*lapse*imbalance;
    Fields rhs{S,W,R,C,Z,U,P,B};
    for(int i=0;i<8;i++) rhs[i]=a.acc[i]+rhs[i]+(i<6?Y[i].change:Y[i].sum());
    return rhs;
}
