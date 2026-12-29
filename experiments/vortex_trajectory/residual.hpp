#pragma once
#include "grid.hpp"

C sq(C z) {return z*z;}
C divreal(C z,I v) {return z*C(I(1)/v);}
C ex1(C z) {
    require(z.size().h<.125,"trajectory exponential");
    C v=1;
    for(int i=10;i>=2;i--) v=1+divreal(z*v,i);
    return z*v+pad(1.e-17); // 2 (1/8)^11 / 11!
}
C exp0(C z) {return 1+ex1(z);}
pair<C,C> trig(C z) {
    C v=ex1(C(-z.i,z.r)),w=ex1(C(z.i,-z.r));
    return {.5*C(0,-1)*(v-w),1+.5*(v+w)};
}

struct Background {
    C N,n,W,iw,u,l,k,B,curv,F,g,gx,V,Vg,inv,wind,Z2,co,si;
    C C0,M0,a;
    array<C,13> f,dx;
    Wave acc{};
    Background(const Chart& map,const Rows& rows,int pos,int nx,I height=rho) {
        I x=map.x.back()*pos/nx;
        int j=0;
        while(j<map.cells && map.x[j+1].mid()<=x.mid()) j++;
        I radius=map.step+rho*1.015625;
        Free free;
        free.cell(map.table,j,radius,map.omega,map.step,rho,rows,nullptr,
           [&](const auto& y,const auto& d,const auto& dd,const Jet& lapse,const Jet& S,
               const Jet&,const Jet& circle,const Jet& magnetic,const Jet& H,const Jet& pot,
               const Jet& dg,const Jet& base,const Jet&,const Jet& mom,const auto& bare,
               const FourierJets& t,I o) {
            // Invert in the chart's larger disk and then change scale.
            FourierJets big(map.table,j,map.d,o);
            C z=map.invert(big,{(x-map.x[j])/map.d,height/map.d},0)*C(map.d/radius);
            auto value=[&](const Jet& v){return evaluate(v,z);};
            for(int i=0;i<13;i++) {
                f[i]=value(y[i]);
                dx[i]=value(lapse*d[i]);
            }
            C0=value(base); M0=value(mom);
            for(int i=0;i<6;i++) acc[i]=value(bare[i]);
            N=value(lapse); n=sq(N); W=value(circle); iw=reciprocal(W);
            acc[5]=W*acc[5];
            a=dx[0]; l=dx[2]; k=dx[3];
            B=value(lapse*magnetic);
            curv=value(sq(lapse)*expj(-2*y[2]));
            F=value(sq(lapse)*H);
            g=value(S*y[4]); gx=N*value(dg);
            V=value(sq(lapse)*pot);
            Vg=4*C(alpha)*n*g*(sq(g)-C(vev));
            inv=value(expj(-6*y[2]));
            wind=n*sq(iw);
            auto sc=compose(2*y[3],true);
            si=-value(sc.first); co=-value(sc.second);
            Coeff one{};
            one[1]=1;
            u=N*(value(t.get(one)*expj(y[1]))*iw+value(d[1]));
            auto cot=[&](int i){return o*t.get(cot_product(deriv(rows[i],o),true));};
            Z2=value(sq(lapse)*(dd[1]+sq(d[1])-sq(o)+2*cot(1)+d[0]*d[1]+cot(0)));
        });
    }
    Wave residual(const Point& v0) const {
        auto& [y,x,xx,t,tt]=v0;
        C s=y[0]-3*y[2],w=y[1]-3*y[2],r=y[2],chi=y[3];
        C z=x[1],rx=x[2],cx=x[3],rt=t[2],rate=t[1];
        C m=W*(x[4]+2*u*y[4]),e=W*t[4],j=W*y[5],jx=W*(x[5]+u*y[5]);
        C L=ex1(2*s),lapse=n*(1+L),inverse=inv*exp0(-6*r);
        C mag=ex1(-2*w)*sq(B)+exp0(-2*w)*(m*(2*B+m)-sq(e));
        C H=F*ex1(2*s-6*r),angle=ex1(2*(s-r));
        auto [sn,cs]=trig(chi);
        C ang=curv*(angle*(.5*C(F0)*(1-co)-2)+C(F0)*(1+angle)*sn*(si*cs+co*sn));
        C dc=-1.5*curv*(angle*si+2*(1+angle)*sn*(co*cs-si*sn));
        C dj=j*(2*g+j);
        C pot=V*L+lapse*C(alpha)*dj*(2*(sq(g)-C(vev))+dj);
        C dw=ex1(2*(y[0]-y[1]));
        C wound=wind*(dw*sq(g)+(1+dw)*dj);
        C vortex=4*C(alpha)*j*(3*sq(g)-C(vev)+j*(3*g+j));
        C h0=I(.0236643191323984,.0236643191323986);
        C mix=y[7]-h0*y[6],mass=2.25*lapse*sq(y[6]),flux=lapse*inverse*sq(mix);
        C vec=divreal(inverse*(sq(t[7])-sq(x[7])),m2);
        C D=u+3*l;
        Wave out;
        out[0]=acc[0]+3*acc[2]+12*l*rx+6*(sq(rx)-sq(rt))+pot+.5*(H-mag-wound)+1.5*ang
            +.5*(C(F0)*(cx*(2*k+cx)-sq(t[3]))+jx*(2*gx+jx)-sq(W*t[5])
                  +C(kappa)*(mass+flux-vec+sq(x[6])-sq(t[6])));
        out[1]=acc[1]+3*acc[2]+2*D*z+sq(z)-sq(rate)+2*pot+H+3*ang+wound+C(kappa)*(mass+flux);
        out[2]=acc[2]+D*rx+(l+rx)*z-rt*rate+.5*(pot+H)-.25*mag+ang
                  +C(kappa)*(.25*mass+.5*flux-.25*vec);
        out[3]=acc[3]+D*cx+(k+cx)*z-t[3]*rate+dc;
        out[4]=W*(3*(u+l)*x[4]+2*(Z2+3*u*l)*y[4]-(6*rt-rate)*t[4])+(6*rx-z)*(B+m);
        out[5]=acc[5]+W*(3*(u+l)*x[5]+(Z2+D*u-wind)*y[5]-rate*t[5])
               +z*(gx+jx)-wind*dw*(g+j)-L*Vg-lapse*vortex;
        out[6]=(D+z)*x[6]-rate*t[6]-lapse*(2.25*y[6]-h0*inverse*mix);
        out[7]=(u-3*l+z-6*rx)*x[7]-(rate-6*rt)*t[7]-C(m2)*lapse*mix;
        for(int i=0;i<8;i++) out[i]=out[i]+(i==4||i==5?W:C(1))*(xx[i]-tt[i]);
        return out;
    }
};
