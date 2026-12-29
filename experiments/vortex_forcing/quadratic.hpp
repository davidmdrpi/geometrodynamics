#pragma once
#include "../vortex_signed/driver.hpp"

// Degree-two part of the nonnegative majorant in residuals(), restricted
// to the affine predictor. Evaluate at the same upper time as the full
// expression. Subtract its lower endpoint only from that majorant.
Fields pure(const Coefficients& b,I time) {
    auto& a=b.a;
    auto& f=b.slow;
    I t=speed0*time;
    I s=t*a.f[5],w=t*a.f[6],r=t*a.f[7],c=t*a.f[8],j=t*f.j1;
    I em=speed0*f.e1+t*f.m1;
    auto p=[&](int i){return speed0*a.f[i]+t*a.fx[i];};
    I pr=p(7),pz=p(6)+3*pr,pc=p(8),pj=speed0*f.j1+t*f.jx;
    I H=2*a.flux*sq(s+3*r);
    I magnetic=2*a.magnetic*sq(w)+4*w*a.mag0*em+sq(em);
    I g=a.g,A=sq(g)+vev;
    I V=2*a.pot*sq(s)+a.wind*alpha*(2*A*sq(j)+4*sq(g*j)+8*s*g*j*A);
    I dU=4*alpha*a.wind*(2*sq(s)*g*A+2*s*j*(3*sq(g)+vev)+3*g*sq(j));
    I wind=sq(b.polar)*(2*sq((s+w)*g)+4*(s+w)*g*j+sq(j));
    I trig=exponential(2*a.fx[3]*b.radius);
    I ang=a.curv*(2*sq(s+r)*(F0*trig+2)+F0*trig*(2*(s+r)*c+sq(c)));
    I chi=3*a.curv*trig*sq(s+r+c);
    I factor=b.phase?time:I(1);
    I phi=factor*a.f[11],mix=factor*a.f[12]+h*phi;
    I pp=factor*a.fx[11]+b.phase*a.f[11],pb=factor*a.fx[12]+b.phase*a.f[12];
    I n_inv=a.flux/(I(28)/100000);
    I mass=2.25*a.wind*sq(phi),flux=n_inv*sq(mix),vec=a.inv*sq(pb)/m2;
    return {
        6*sq(pr)+V+(H+magnetic+wind)/2+1.5*ang
            +.5*(F0*sq(pc)+sq(pj)+kappa*(mass+flux+vec+sq(pp))),
        sq(pz)+2*V+H+3*ang+wind+kappa*(mass+flux),
        pr*pz+(V+H)/2+magnetic/4+ang+kappa*(mass/4+flux/2+vec/4),
        pc*pz+chi,(6*pr+pz)*em,
        pz*pj+sq(b.polar)*(2*sq(s+w)*g+2*(s+w)*j)+dU,
        pz*pp+4.5*a.wind*s*phi+h*n_inv*(2*s+6*r)*mix,
        (pz+6*pr)*pb+2*m2*a.wind*s*mix
    };
}

using Load=array<C,8>;
// Coefficients of 1,t,t² on either line (the lower one by conjugation).
struct Polynomial {
    Load constant{},linear{},square{};
    Load at(I t) const {
        Load q;
        for(int i=0;i<8;i++) q[i]=constant[i]+C(t)*(linear[i]+C(t)*square[i]);
        return q;
    }
};

// Components 0..5 are slow rates and their x derivatives, in physical
// variables s,w,r,c,e,j. Slot 4 of the derivative array is m/t.
// Components 6,7 are packet amplitudes at unit factor (1 or t).
Polynomial quadratic(const Line& a,C g,C iw,C inv,const Load& v,const Load& x,int phase) {
    const auto& [s,w,r,c,e,j,phi,pi0]=v;
    const auto& [sx,wx,rx,cx,m,jx,px,bx]=x;
    C z=w+3*r,zx=wx+3*rx,d=s-w,q=s-r;
    C V=a.dv*s*s+2*a.Vg*s*j+.5*a.Vgg*j*j;
    C dV=2*a.Vg*s*s+2*a.Vgg*s*j+12*C(alpha)*a.U*g*j*j;
    C H=a.dh*(s-3*r)*(s-3*r);
    C mag=-a.dm*w*w-4*a.B*w*m+m*m;
    C wind=a.dw*d*d+4*a.wind_g*d*j+a.U*iw*iw*j*j;
    C angle=a.da[0]*q*q+2*a.da[1]*q*c-C(F0)*a.dc[1]*c*c*C(I(1)/3);
    C chi=a.dc[0]*(q*q-c*c)+2*a.dc[1]*q*c;
    C mix=pi0-a.hc*phi;
    C mass=2.25*a.U*phi*phi,flux=a.inverse*mix*mix;
    C vec=inv*C(I(1)/m2);
    Polynomial f;
    auto& u=f.constant;
    auto& b=f.square;
    u[0]=-6*r*r+.5*(e*e-C(F0)*c*c-j*j);
    u[1]=-z*z;
    u[2]=-r*z+.25*e*e;
    u[3]=-c*z;
    u[4]=-(6*r-z)*e;
    u[5]=-z*j;
    b[0]=6*rx*rx+V+.5*(H-mag-wind)+1.5*angle+.5*(C(F0)*cx*cx+jx*jx);
    b[1]=zx*zx+2*V+H+3*angle+wind;
    b[2]=rx*zx+.5*(V+H)-.25*mag+angle;
    b[3]=cx*zx+chi;
    b[4]=(6*rx-zx)*m;
    b[5]=zx*jx-2*a.U*iw*iw*(d*d*g+d*j)-dV;
    if(phase) {
        u[0]=u[0]-.5*C(kappa)*(phi*phi+vec*pi0*pi0);
        u[2]=u[2]-.25*C(kappa)*vec*pi0*pi0;
        u[6]=-z*phi;
        u[7]=-(z-6*r)*pi0;
    }
    auto& packet=phase?b:u;
    packet[0]=packet[0]+.5*C(kappa)*(mass+flux+px*px+vec*bx*bx);
    packet[1]=packet[1]+C(kappa)*(mass+flux);
    packet[2]=packet[2]+C(kappa)*(.25*mass+.5*flux+.25*vec*bx*bx);
    auto& cross=phase?b:f.linear;
    cross[6]=zx*px-4.5*a.U*s*phi+a.hc*a.inverse*(2*s-6*r)*mix;
    cross[7]=(zx-6*rx)*bx-2*C(m2)*a.U*s*mix;
    return f;
}

using Rows=array<Coeff,13>;
Polynomial coefficients(const Chart& map,int site,const Rows& rows,int phase,
                        double width=1,I speed=I(-wide(.0062).h,-wide(.006).l)) {
    Load v,x;
    C g,iw,inv;
    Line line(map,site,width,[&](const FourierJets& t,C z,const Jet& N,const Jet& W,
                              const Jet& G,const Jet& co,const Jet& S,const auto& a,const auto& b) {
        g=evaluate(G,z);
        inv=evaluate(expj(-6*a[2]),z);
        iw=reciprocal(evaluate(W,z));
        Jet Wx=N*expj(a[1])*(co+S*b[1]*(I(1)/map.omega));
        for(int i=0;i<8;i++) {
            I scale=i<6?speed:I(1);
            Jet y=t.get(rows[i+5]),d=N*t.get(deriv(rows[i+5],map.omega),true);
            if(i==4 || i==5) {
                d=(i==4?2:1)*Wx*y+W*d;
                y=W*y;
            }
            v[i]=C(scale)*evaluate(y,z);
            x[i]=C(scale)*evaluate(d,z);
        }
    });
    return quadratic(line,g,iw,inv,v,x,phase);
}
