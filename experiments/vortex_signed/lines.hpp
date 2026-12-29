#pragma once
#include "../vortex_strip/strip.hpp"

// Rectangles enclosing complex coefficients on a horizontal segment.
struct C {
    I r,i;
    C(I a=0,I b=0):r(a),i(b) {}
    C(double a):r(a) {}
    C mid() const {return {r.mid(),i.mid()};}
    C conj() const {return {r,-i};}
    I size() const {
        I n=sq(mag(r))+sq(mag(i));
        double b=up(sqrt(n.h))*1.000000001;
        require(sq(I(b)).l>=n.h || n.h<1e-250,"square root");
        return max(b,1e-120);
    }
};
C operator+(C x,C y) {return {x.r+y.r,x.i+y.i};}
C operator-(C x) {return {-x.r,-x.i};}
C operator-(C x,C y) {return x+(-y);}
C operator*(C x,C y) {return {x.r*y.r-x.i*y.i,x.r*y.i+x.i*y.r};}
C pad(I v) {return {pm(v.h),pm(v.h)};}
C reciprocal(C w) {
    C c=w.mid(),d=w-c;
    I n=sq(c.r)+sq(c.i);
    C b=c.conj()*(I(1)/n);
    C t=d*b;
    I r=t.size();
    return b*(C(1)-t+t*t+pad(r*sq(r)/(1-r)));
}

// Integral of dx/dell from the center to ell=center+d*z, divided by d.
C primitive(const Jet& a,C z) {
    require(z.size().h<=1,"coordinate disk");
    C v;
    for(int i=K;i>=0;i--) v=v*z+C(a.p[i]/(i+1));
    return v*z+pad(a.tail/(K+2));
}
C evaluate(const Jet& a,C z) {
    require(z.size().h<=1,"evaluation disk");
    C v;
    for(int i=K;i>=0;i--) v=v*z+C(a.p[i]);
    return v+pad(a.tail);
}
struct Chart {
    static constexpr int cells=1024;
    Table table{cells};
    I d=I(5)/128,omega,step,dx,rho;
    vector<I> x{0};
    const array<Coeff,13>& rows;

    Chart(const array<Coeff,13>& data,I end,int count,I radius):
        omega(pi/(2*end)),step(end/cells),rho(radius),rows(data) {
        for(int j=0;j<cells;j++) {
            FourierJets t(table,j,step,omega);
            Jet a=expj(-t.get(rows[0]));
            I sum=pm((a.tail/(K+2)).h);
            for(int i=0;i<=K;i++) sum=sum+a.p[i]/(i+1);
            x.push_back(x.back()+step*sum);
        }
        dx=x.back()/count;
    }

    // Validate the inverse at a single complex center by a residual
    // test, then enclose its horizontal segment by Taylor's formula.
    C invert(const FourierJets& t,C target,I reach) const {
        Jet L=t.get(rows[0]),a=expj(-L);
        // The same contraction maps the unit disk into itself for
        // every target on the segment from the real chart origin.
        require(target.size().h<(a.p[0]-a.sum(1)).l,"inverse branch");
        C z;
        for(int j=0;j<14;j++)
            z=(z+(target-primitive(a,z))*(I(1)/a.p[0])).mid();
        I err=(target-primitive(a,z)).size()/(a.p[0]-a.sum(1));
        Jet N=expj(L);
        require((z.size()+err+reach*N.sum()/d).h<1,"inverse reach");
        C base=z+pad(err);
        Jet l1=t.get(deriv(rows[0],omega),true);
        return base+evaluate(N,base)*C(pm((reach/d).h))
            +pad(sq(reach)*sq(N.sum())*l1.sum()/(2*d));
    }
};

constexpr int M=15;
template<class T> using Vec=array<T,M>;
template<class T> using Mat=array<Vec<T>,M>;
// Per direction: 8 characteristic fields, then Q,Z,r,c,j,phi,Pi.
struct Line {
    C u,l,k,B,gx,wind_g,Vg,Vgg,U,volume,vortex,hu,inverse;
    C dv,dh,dm,dw;
    array<C,2> da,dc;
    C hc;
    template<class Observer=std::nullptr_t>
    Line(const Chart& map,int index,double width=1,Observer observe=nullptr) {
        I x=(index+.5)*map.dx;
        int j=0;
        while(j<map.cells && map.x[j+1].mid()<=x.mid()) j++;
        FourierJets t(map.table,j,map.d,map.omega);
        C z=map.invert(t,{(x-map.x[j])/map.d,map.rho/map.d},map.dx*width);
        auto val=[&](const Jet& a){return evaluate(a,z);};
        array<Jet,5> a,b,c;
        for(int i=0;i<5;i++) {
            a[i]=t.get(map.rows[i]);
            b[i]=t.get(deriv(map.rows[i],map.omega),true);
            c[i]=-t.get(deriv(deriv(map.rows[i],map.omega),map.omega));
        }
        Coeff one{};
        one[1]=1;
        I o=map.omega;
        Jet S=t.get(one,true),co=t.get(one),N=expj(a[0]),n=sq(N);
        Jet W=S*expj(a[1])*(I(1)/o),G=S*a[4],T=expj(2*(a[0]-a[2]));
        Jet gw=o*a[4]*expj(-a[1]);
        Jet sin2=-compose(2*a[3],true).first,cos2=-compose(2*a[3],true).second;
        Jet pot=lambda0+alpha*sq(sq(G)-vev);
        Jet F=n*wide(.00028)*expj(-6*a[2]),magnetic=beta0*expj(-3*a[2]);
        C iw=reciprocal(val(W));
        u=val(N*(co*expj(a[1])+b[1]*W))*iw;
        l=val(N*b[2]);
        k=val(N*b[3]);
        B=val(magnetic);
        gx=val(N*(o*co*a[4]+S*b[4]));
        U=val(n);
        inverse=val(n*expj(-6*a[2]));
        hc=I(.0236643191323984,.0236643191323986);
        require(sq(I(hc.r.l)).h<h2.l && sq(I(hc.r.h)).l>h2.h,"packet coupling");
        wind_g=val(n*gw)*iw;
        Vg=val(4*alpha*n*G*(sq(G)-vev));
        Vgg=val(4*alpha*n*(3*sq(G)-vev));
        auto cot=[&](int i){return o*t.get(cot_product(deriv(map.rows[i],o),true));};
        Jet hu0=n*(b[2]*b[1]+cot(2));
        hu=val(hu0);
        volume=val(n*(c[1]+sq(b[1])-sq(o)+2*cot(1)+b[0]*b[1]+cot(0))+6*hu0);
        Coeff reg{};
        for(int p=2;p<=degree;p+=2) {
            reg[0]=reg[0]-p*map.rows[1][p];
            for(int i=2;i<p;i+=2) reg[i]=reg[i]-2*(p-i)*map.rows[1][p];
        }
        Jet q=-a[1]*.125,ratio=1,e=expj(q);
        require(q.sum().h<.5,"exprel");
        for(int i=18;i>=1;i--) ratio=1+q*ratio*(I(1)/(i+1));
        for(auto& p:ratio.p) p=p+pm(1e-23);
        ratio.tail=ratio.tail+1e-23;
        for(int i=0;i<4;i++) {ratio=.5*ratio*(e+1); e=sq(e);}
        vortex=val(n*(c[1]+b[0]*b[1]+cot(0)-2*sq(o)*t.get(reg)*ratio)+3*hu0);
        dv=val(2*n*pot);
        dh=val(2*F);
        dm=val(-2*sq(magnetic));
        dw=val(2*n*sq(gw));
        da[0]=val(2*T*(.5*F0*(1-cos2)-2));
        da[1]=val(T*F0*sin2);
        dc[0]=val(-3*T*sin2);
        dc[1]=val(-3*T*cos2);
        if constexpr (!std::is_same_v<Observer,std::nullptr_t>)
            observe(t,z,N,W,G,co,S,a,b);
    }
};

// Signed first-order operator for a left (+1) or right (-1) ray.
// Only the reaction rows have an optional averaged extension away
// from the subspace where the two position copies agree.
Vec<C> apply_line(const Line& b,int sign,const Vec<C>& same,const Vec<C>& other,bool average=false) {
    Vec<C> out{};
    auto X=[&](int i){return (.5*sign)*(same[i]-other[i]);};
    auto y=[&](int i){return average ? .5*(same[i]+other[i]) : same[i];};
    C Q=y(8),Z=y(9),r=y(10),c=y(11),j=y(12);
    C s=Q-3*r,w=Z-3*r,rx=X(2),cx=X(3),m=X(4);
    C zx=X(1)-b.u*Z,jx=X(5)-b.u*j;
    C V=b.dv*s+b.Vg*j,H=b.dh*(s-3*r),mag=b.dm*w+2*b.B*m;
    C winding=b.dw*(Q-Z)+2*b.wind_g*j;
    C angle=b.da[0]*(s-r)+b.da[1]*c;
    C chi=b.dc[0]*(s-r)+b.dc[1]*c;
    C D=b.u+3*b.l;
    out[0]=12*b.l*rx+F0*b.k*cx+b.gx*jx+V+.5*(H-mag-winding)+1.5*angle;
    out[1]=sign*b.u*same[1]+6*b.l*X(1)-b.volume*Z+2*V+H+3*angle+winding;
    out[2]=D*rx+b.l*X(1)-b.hu*Z+.5*(V+H)-.25*mag+angle;
    out[3]=D*cx+b.k*zx+chi;
    out[4]=3*b.l*m+b.B*(6*rx-zx)+(.5*sign)*b.u*(same[4]+other[4]);
    out[5]=(.5*sign)*b.u*(same[5]+other[5])+3*b.l*X(5)-b.vortex*j
        +b.gx*zx-2*b.wind_g*(Q-Z)-2*b.Vg*s-b.Vgg*j;
    C mix=y(14)-b.hc*y(13);
    out[6]=D*X(6)-2.25*b.U*y(13)+b.hc*b.inverse*mix;
    out[7]=(b.u-3*b.l)*X(7)-m2*b.U*mix;
    for(int i=8;i<M;i++) out[i]=other[i<12?i-8:i-7];
    for(int i:{9,12}) out[i]=out[i]+sign*b.u*same[i];
    return out;
}
