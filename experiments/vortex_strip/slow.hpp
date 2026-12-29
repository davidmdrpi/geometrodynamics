#pragma once
#include "../vortex_continuum/launch.hpp"

// Static first variation on the launch velocity. The independent variable
// for the variation is lambda_ref * t. No exact eigenmode assumption.
struct Slow {
    Fields residual;
    I m1,j1,jx,e1,packet0,packet1;
    array<Fields,4> reaction{};
    void measure(I& v,const Jet& x) {v=max(v.h,x.sum().h);}
    using Rows=array<Jet,13>;
    void operator()(const Rows& a,const Rows& b,const Rows& c,const Jet& N,
                    const Jet& S,const Jet& L,const Jet& W,const Jet& B,const Jet& H,
                    const Jet& V,const Jet& dg,const Jet& cos2,const Jet& quotient,
                    I omega,auto cot,const FourierJets& t,const Coeff& sf) {
        Jet n=sq(N),g=S*a[4],gW=omega*a[4]*expj(-a[1]),T=expj(2*(a[0]-a[2]));
        Jet sin2=-compose(2*a[3],true).first;
        Jet U=4*alpha*g*(sq(g)-vev),UU=4*alpha*(3*sq(g)-vev);
        Jet Wx=N*expj(a[1])*(L+S*b[1]*(I(1)/omega));
        Jet curvature=(.5*F0*(1+cos2)-2)*T;
        Jet vol=b[6]+3*b[7], D=b[1]+3*b[2];
        Jet W2=n*(c[1]+sq(b[1])-sq(omega)+2*cot(1)+b[0]*b[1]+cot(0));
        Jet mag=2*Wx*a[9]+W*N*b[9], v=W*a[10], vx=Wx*a[10]+W*N*b[10];
        measure(m1,mag);
        measure(j1,v);
        measure(jx,vx);
        measure(e1,W*a[9]);

        auto reaction_at=[&](Jet s,Jet w,Jet r,Jet chi,Jet m,Jet j,Jet jW) {
            Jet dv=n*(2*s*V+U*j),dh=n*H*(2*s-6*r);
            Jet dm=2*N*B*(m-N*B*w),dw=2*n*gW*((s-w)*gW+jW);
            Jet da=2*(s-r)*curvature+F0*T*sin2*chi;
            return array<Jet,4>{dv+.5*(dh-dm-dw)+1.5*da,
                2*dv+dh+3*da+dw,.5*(dv+dh)-.25*dm+da,
                -3*T*((s-r)*sin2-cos2*chi)};
        };
        for(int i=0;i<6;i++) {
            Jet r=(i==2?1:0);
            auto col=reaction_at(Jet(i==0?1:0)-3*r,Jet(i==1?1:0)-3*r,r,
                                 i==3?1:0,i==4?1:0,i==5?1:0,0);
            for(int k=0;k<4;k++) measure(reaction[k][i],col[k]);
        }
        auto force=reaction_at(a[5],a[6],a[7],a[8],mag,v,a[10]);
        auto xx=[&](int i){return n*(c[i]+b[0]*b[i]);};
        Jet mix=a[12]; // Bound the h-dependent terms separately below.
        Jet inv=expj(-6*a[2]);
        measure(residual[6],xx(11)+n*(D*b[11]+cot(11)-(2.25+h2*inv)*a[11]));
        measure(residual[7],xx(12)+n*((b[1]-3*b[2])*b[12]+cot(12)-m2*mix));
        measure(packet0,n*inv*mix);
        measure(packet1,n*a[11]);
        measure(residual[0],xx(5)+3*xx(7)+n*(12*b[2]*b[7]+F0*b[3]*b[8])+N*dg*vx+force[0]);
        measure(residual[1],xx(6)+3*xx(7)+2*n*(D*vol+cot(6)+3*cot(7))+force[1]);
        measure(residual[2],xx(7)+n*(D*b[7]+cot(7)+b[2]*vol)+force[2]);
        measure(residual[3],xx(8)+n*(D*b[8]+cot(8)+b[3]*vol)+force[3]);
        measure(residual[4],2*W2*W*a[9]+3*Wx*N*b[9]+W*xx(9)
                +3*N*b[2]*mag+n*B*(3*b[7]-b[6]));

        Coeff reg{};
        for(int k=2;k<=degree;k+=2) {
            reg[0]=reg[0]-k*sf[k];
            for(int i=2;i<k;i+=2) reg[i]=reg[i]-2*(k-i)*sf[k];
        }
        // W_xx/W + u^2 + 3hu - N^2/W^2 = 2 W_xx/W - (u'+wind) + 3hu.
        Jet uforce=n*(c[1]+b[0]*b[1]+cot(0)-sq(omega)*quotient);
        Jet op=2*W2-uforce+3*n*(b[2]*b[1]+cot(2));
        measure(residual[5],W*(xx(10)+3*n*((b[1]+b[2])*b[10]+cot(10))
             +(op-n*UU)*a[10])+n*(vol*dg-2*sq(omega)*expj(-2*a[1])*t.get(reg)*g-2*a[5]*U));
    }
};
