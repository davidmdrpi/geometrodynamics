#pragma once
#include "jets.hpp"

using Fields=array<I,8>;
const I beta0=wide(.005335967691207192), alpha=wide(2480888.1301937094),
    vev=wide(.000045346663813985004), lambda0=wide(.022779176649979804),
    F0=wide(2.976083726075489), m2=wide(7.094728915022598),
    h2=I(56)/100000, h=I(24)/1000, kappa=.1875;

struct Free {
    I n,inv,curv,flux,magnetic,pot,wind,g,gx,C,M,linear;
    I Qmin=10,Q,Qx,Qxx,G,Gx,Gxx;
    array<I,13> f,fx,fxx;
    Fields acc;
    I kinetic,packet[2];
    I circle,wx,X1,X2,mag0,far,hu,radial_volume,radial_vortex;
    void bound(I& a,const Jet& v) {a=max(a.h,v.sum().h);}
    template<class Extra=std::nullptr_t,class Capture=std::nullptr_t>
    void cell(const Table& table,int j,I d,I omega,I step,I radius,
              const array<Coeff,13>& rows,Extra extra=nullptr,Capture capture=nullptr) {
        FourierJets t(table,j,d,omega);
        array<Jet,13> a,b,c;
        for(int i=0;i<13;i++) {
            a[i]=t.get(rows[i]);
            b[i]=t.get(deriv(rows[i],omega),true);
            c[i]=-t.get(deriv(deriv(rows[i],omega),omega));
        }
        Coeff one{};
        one[1]=1;
        Jet S=t.get(one,true), L=t.get(one), N=expj(a[0]), U=expj(a[1])*(I(1)/omega);
        require((step+radius*N.sum()).h<d.l,"conformal composition");
        for(int i=0;i<13;i++) {
            bound(f[i],a[i]);
            bound(fx[i],N*b[i]);
            bound(fxx[i],sq(N)*(c[i]+b[0]*b[i]));
        }
        auto cot=[&](int i) {
            auto b1=deriv(rows[i],omega);
            if(i!=3 && i!=8) return omega*t.get(cot_product(b1,true));
            Coeff terms{};
            I tail;
            for(int k=degree-1;k>0;k-=2) {
                terms[k]=b1[k]+2*tail;
                tail=tail+b1[k];
            }
            return omega*t.get(terms);
        };
        auto third=[&](int i) {return -t.get(deriv(deriv(deriv(rows[i],omega),omega),omega),true);};
        // Jets in ell of the first three x derivatives of W and g.
        auto radial=[&](Jet u,Jet v,Jet w,Jet y,I& v0,I& v1,I& v2,I& v3) {
            Jet p=omega*L*u+S*v;
            Jet q=S*(w-sq(omega)*u)+2*omega*L*v;
            Jet r=S*(y-3*sq(omega)*v)+omega*L*(3*w-sq(omega)*u);
            bound(v0,S*u);
            bound(v1,N*p);
            bound(v2,sq(N)*(q+b[0]*p));
            bound(v3,N*sq(N)*(r+3*b[0]*q+(c[0]+2*sq(b[0]))*p));
            return p;
        };
        radial(U,U*b[1],U*(c[1]+sq(b[1])),U*(third(1)+3*b[1]*c[1]+b[1]*sq(b[1])),
               circle,wx,Qx,Qxx);
        Jet dg=radial(a[4],b[4],c[4],third(4),g,gx,Gx,Gxx);
        // sinc(theta) >= 2/pi, x <= 1.84 ell. Lower bound on real cell.
        I real_w=a[1].p[0]+pm((step*mag(b[1].sum())).h);
        // On the far part N/W is nonsingular on the proper disk.
        if(((j+1)*step*wide(1.84)).h>=.125) {
            I sin_min=S.p[0]-S.sum(1);
            bound(far,omega*expj(a[0]-a[1])*(I(1)/sin_min));
        }
        Qmin=min(Qmin.l,(2*exponential(real_w)/(pi*wide(1.84))).l);
        Jet W=U*S,B=beta0*expj(-3*a[2]-a[0]),H=wide(.00028)*expj(-6*a[2]);
        Jet V=lambda0+alpha*sq(sq(S*a[4])-vev);
        Jet angular=sq(omega*a[4]*expj(-a[1]));
        Jet cos2=compose(2*a[3],true).second;
        Jet base=sq(N)*(-c[1]-sq(b[1])+sq(omega)-3*c[2]-6*sq(b[2])
              -3*b[1]*b[2]-2*cot(1)-3*cot(2)+(3-.75*F0*(1+cos2))*expj(-2*a[2])
              -V-.5*(H+sq(B)+F0*sq(b[3])+angular+sq(dg)));
        Jet defect=sq(N)*(-2*V+2*H+sq(B)-4*(c[0]+sq(b[0])+cot(0)+b[0]*(b[1]+3*b[2])));
        Coeff sf{};
        for(int k=2;k<=degree;k+=2) sf[k]=rows[5][k]-rows[6][k];
        Jet mom=N*(-b[6]-3*b[7]+b[0]*(a[6]+3*a[7])+omega*t.get(cot_product(sf,false),true)
             +b[1]*(a[5]-a[6])+3*b[2]*(a[5]-a[7])-F0*b[3]*a[8]-B*W*a[9]-dg*W*a[10]);
        bound(X1,-b[0]*expj(-a[0]));
        bound(X2,(sq(b[0])-c[0])*expj(-a[0]));
        bound(mag0,beta0*expj(-3*a[2]));
        // Evaluate the bare accelerations before taking absolute values.
        Jet cw=.5*(V-H)+.75*sq(B)+angular;
        Jet cr=.5*(V+H)-.25*sq(B)+(.5*F0*(1+cos2)-2)*expj(-2*a[2]);
        Jet D=b[0]+b[1]+3*b[2];
        std::array<Jet,6> bare;
        auto record=[&](int i,const Jet& v) {
            bound(acc[i],v);
            if constexpr(!is_same_v<Capture,std::nullptr_t>) bare[i]=v;
        };
        record(0,sq(N)*(c[0]+sq(b[0])-3*(b[1]*b[2]+cot(2)+sq(b[2]))
             +.5*(V-H+.5*sq(B)+F0*sq(b[3])+sq(dg)-cw-3*cr)));
        record(1,sq(N)*(c[1]+sq(b[1])-sq(omega)+2*cot(1)
             +b[1]*(b[0]+3*b[2])+cot(0)+3*cot(2)+cw));
        record(2,sq(N)*(c[2]+D*b[2]+cot(2)+cr));
        record(3,sq(N)*(c[3]+D*b[3]+cot(3)
             +1.5*compose(2*a[3],true).first*expj(-2*a[2])));
        // w / sin^2(theta) from the finite squared sine ratios.
        Coeff reg{};
        for(int k=2;k<=degree;k+=2) {
            reg[0]=reg[0]-k*rows[1][k];
            for(int i=2;i<k;i+=2) reg[i]=reg[i]-2*(k-i)*rows[1][k];
        }
        Jet z=-a[1]*.125, ex=expj(z), ratio=1;
        require(z.sum().h<.5,"exprel");
        for(int i=18;i>=1;i--) ratio=1+z*ratio*(I(1)/(i+1));
        // Sum of errors over all degrees, including the constant.
        I rem=pm(1e-23);
        for(auto& p:ratio.p) p=p+rem;
        ratio.tail=ratio.tail+rem.h;
        for(int i=0;i<4;i++) {
            ratio=.5*ratio*(ex+1);
            ex=sq(ex);
        }
        Jet quotient=2*t.get(reg)*ratio;
        // Combinations regular at the real axis used in strip transport.
        Jet hu0=sq(N)*(b[2]*b[1]+cot(2));
        bound(hu,hu0);
        bound(radial_volume,sq(N)*(c[1]+sq(b[1])-sq(omega)+2*cot(1)
             +b[0]*b[1]+cot(0))+6*hu0);
        bound(radial_vortex,sq(N)*(c[1]+b[0]*b[1]+cot(0)-sq(omega)*quotient)+3*hu0);
        record(5,sq(N)*omega*expj(-a[1])*(c[4]+3*cot(4)+D*b[4]
             +a[4]*(sq(omega)*(quotient-2)+cot(0)+cot(1)+3*cot(2)
             -4*alpha*(sq(S*a[4])-vev))));
        if constexpr(!is_same_v<Capture,std::nullptr_t>)
            capture(a,b,c,N,S,L,W,B,H,V,dg,base,defect,mom,bare,t,omega);
        bound(kinetic,a[5]*(a[6]+3*a[7])+3*a[7]*(a[6]+a[7])
              -.5*(F0*sq(a[8])+sq(W*a[9])+sq(W*a[10])));
        bound(packet[0],.09375*sq(N)*(sq(b[11])+(2.25+h2*expj(-6*a[2]))*sq(a[11])));
        bound(packet[1],.09375*(sq(a[11])+expj(-6*a[2])*sq(a[12])*(I(1)/m2)));
        if constexpr(!is_same_v<Extra,std::nullptr_t>)
            extra(a,b,c,N,S,L,W,B,H,V,dg,cos2,quotient,omega,cot,t,sf);
        bound(n,N);
        bound(inv,expj(-6*a[2]));
        bound(curv,expj(2*(a[0]-a[2])));
        bound(flux,sq(N)*H);
        bound(magnetic,sq(N*B));
        bound(pot,sq(N)*V);
        bound(wind,expj(2*a[0]));
        bound(C,base);
        bound(linear,defect);
        bound(M,mom);
    }
    void finish() {
        Q=wx;
        acc[5]=acc[5]*Q;
        Qx=Qx/2;
        Qxx=Qxx/3;
        G=gx;
        Gx=Gx/2;
        Gxx=Gxx/3;
    }
};

struct Data {
    Fields dx, dxx, v, dv;
    I psi,psix,u,pp;
    I ang,rad;
    Data(const Free& a,I r,I omega,int phase,bool tight=false) {
        auto& f=a.f;
        auto& b=a.fx;
        auto& c=a.fxx;
        // Log(W/x) = w + log sinc(omega ell) - log(x/ell).
        I ell=r*a.n, s1=omega*exponential(omega*ell)/2,s2=omega*omega*exponential(omega*ell)/3;
        I x1=a.X1/2,x2=a.X2/3;
        I s=2/pi-ell*s1,x=I(1)/wide(1.01)-ell*x1;
        I d=s1/s+x1/x,dd=s2/s+sq(s1/s)+x2/x+sq(x1/x);
        I w=b[1]+a.n*d,ww=c[1]+sq(a.n)*dd+a.n*b[0]*d;
        // Solve inequalities for ||z'|| and ||u'||. Only constant
        // coefficients use the real-axis contraction.
        I zp=wide(tight?.0001:.001),up0=wide(.001),z;
        for(int it=0;it<32;it++) {
            z=wide(tight?1.38e-6:2e-6)+r*zp;
            psi=a.n*(wide(tight?2.415e-6:3.5e-6)+r*z);
            psix=a.n*z+b[0]*psi;
            u=wide(4e-5)+r*up0;
            I e=exponential(8*psi);
            I E=.09375*(phase?e*(sq(f[11])+a.inv*sq(f[12])/m2):
                       sq(b[11])+a.wind*e*(2.25+h2*a.inv)*sq(f[11]));
            I A=(f[5]+u)*(f[6]+3*f[7]+4*u)+3*(f[7]+u)*(f[6]+f[7]+2*u)
                +.5*(F0*sq(f[8])+e*sq(a.circle*f[9])+sq(a.circle*f[10]));
            if(tight) {
                I change=phase?.09375*(sq(f[11])+a.inv*sq(f[12])/m2)
                       :.09375*a.wind*(2.25+h2*a.inv)*sq(f[11]);
                E=a.packet[phase]+(e-1)*change;
                A=a.kinetic+4*(f[5]+f[6]+3*f[7])*u+10*sq(u)+psi*e*sq(a.circle*f[9]);
            }
            I Y=a.C+a.linear*psi+6*sq(psix)+e*sq(psi)*(2*a.pot+4*a.flux+a.magnetic)+E;
            I rhs=wide(1.84)*exponential(r*b[0])*(Y+wide(4e-5)*A)/4+(w+3*b[2]+b[0])*z;
            I need_z=1.5*rhs;
            I need_u=(b[0]+psix)*u+a.M/4+psix*f[5]+2*psi*e*a.mag0*a.circle*f[9]/4;
            if(need_z.h<zp.l && need_u.h<up0.l) break;
            require(it<31,"constraint majorant");
            zp=max(zp.h,need_z.h*1.1);
            up0=max(up0.h,need_u.h*1.1);
        }
        pp=a.n*zp+a.n*b[0]*z+c[0]*psi+b[0]*psix;
        I speed=wide(.0064);
        for(int i=0;i<4;i++) {
            dx[i]=(i==1?w:b[i])+(i==3?I(0):psix);
            dxx[i]=(i==1?ww:c[i])+(i==3?I(0):pp);
            v[i]=speed*(f[i+5]+(i==3?I(0):u));
            dv[i]=speed*(b[i+5]+(i==3?I(0):up0));
        }
        // A = integral_0^1 s (beta Q/R^3)(sx) ds, Q=W/x.
        dx[4]=a.mag0*(a.Qx+3*a.Q*b[2])/3;
        dxx[4]=a.mag0*(a.Qxx+6*a.Qx*b[2]+a.Q*(3*c[2]+9*sq(b[2])))/4;
        v[4]=speed*sq(a.Q)*f[9];
        dv[4]=speed*(sq(a.Q)*b[9]+2*a.Q*a.Qx*f[9]);
        dx[5]=a.Gx;
        dxx[5]=a.Gxx;
        v[5]=speed*a.Q*f[10];
        dv[5]=speed*(a.Q*b[10]+a.Qx*f[10]);
        if(phase) {
            v[6]=exponential(4*psi)*f[11];
            dv[6]=exponential(4*psi)*(b[11]+4*psix*f[11]);
            v[7]=exponential(2*psi)*f[12];
            dv[7]=exponential(2*psi)*(b[12]+2*psix*f[12]);
        } else {
            dx[6]=b[11];
            dxx[6]=c[11];
        }
        ang=exponential(r*w)/a.Qmin;
        rad=phase?I(0):f[11];
    }
};
