#pragma once
#include "residual.hpp"
#include "../vortex_signed/driver.hpp"

struct Check {
    Fields err{},peak{},rate{},grad{};
    Norm initial{};
    I ham,mom,trial,deriv0,shift;
    static void bound(I& m,C z) {m=max(m.h,z.size().h);}
    pair<C,C> start(const Background& a,const Proposal& p,const Space& x,const Point& v,int phase) {
        auto& f=a.f;
        C P=x.at(p.psi,0),d=x.at(p.psi,1),dd=x.at(p.psi,2);
        C U=x.at(p.u,0),du=x.at(p.u,1);
        C A=(f[5]+U)*(f[6]+3*f[7]+4*U)+3*(f[7]+U)*(f[6]+f[7]+2*U)
          -.5*(C(F0)*sq(f[8])+exp0(-2*P)*sq(a.W*f[9])+sq(a.W*f[10]));
        C packet=.09375*(phase?exp0(-8*P)*sq(f[11])+divreal(exp0(-2*P)*a.inv*sq(f[12]),m2):
            sq(a.dx[11])+a.n*(2.25*exp0(2*P)+C(h2)*exp0(-4*P)*a.inv)*sq(f[11]));
        auto rem=[](C z){return ex1(z)-z;};
        C Y=a.C0+(-2*a.V+2*a.F+sq(a.B))*P-6*sq(d)-a.V*rem(2*P)-.5*a.F*rem(-4*P)-.5*sq(a.B)*rem(-2*P)-packet;
        C H=Y+C(sq(p.speed))*A-4*dd-4*(a.u+3*a.l-a.a)*d;
        C M0=du-(a.a+d)*U-.25*a.M0-d*f[5]+.25*ex1(-2*P)*a.B*a.W*f[9];
        bound(ham,H); bound(mom,M0);
        bound(trial,P); bound(deriv0,d); bound(shift,U);
        for(int i=0;i<8;i++) {
            C y,g,t;
            if(i<3) {y=(i==2?1:4)*P; g=(i==2?1:4)*d;}
            if(i<6) {
                t=C(p.speed)*(f[5+i]+(i<3?U:C(0)));
                if(i<2) t=t+3*C(p.speed)*(f[7]+U);
            } else if(phase) t=f[i+5]*exp0((i==6?-4:2)*P);
            else {y=f[i+5]; g=a.dx[i+5];}
            y=y-v.y[i]; g=g-v.x[i]; t=t-v.v[i];
            if(i==4||i==5) {
                g=a.W*(g+2*a.u*y);
                t=a.W*t; y=a.W*y;
            }
            if(i==1) g=g+a.u*y;
            if(i!=4) bound(initial[i<4?i+8:i+7],y);
            bound(initial[i],t+g); bound(initial[i],t-g);
        }
        return {H,-4*C(p.speed)*M0};
    }
    void cell(const Background& b,const Proposal& p,const Space& x,const Schedule& t,int phase) {
        Slice sl(x,p);
        start(b,p,x,sl.at(t.row.back()),phase);
        for(auto& a:t.row) {
            Point v=sl.at(a);
            Wave z=b.residual(v);
            for(int i=0;i<8;i++) {
                bound(err[i],z[i]);
                C y=v.y[i],g=v.x[i],r=v.v[i];
                if(i==4 || i==5) {
                    g=b.W*(g+(i==4?2:1)*b.u*y);
                    y=b.W*y;
                    r=b.W*r;
                }
                bound(peak[i],y); bound(rate[i],r); bound(grad[i],g);
            }
        }
    }
    void print() const {
        auto row=[](const auto& a){for(auto i:a) cout<<i.h<<" "; cout<<"\n";};
        row(array{ham,mom,trial,deriv0,shift});
        row(initial); row(err); row(peak); row(rate); row(grad);
    }
};
