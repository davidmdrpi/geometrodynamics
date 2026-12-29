#pragma once
#include "../vortex_signed/lines.hpp"

// Q,Z,r,c,z,f,phi,Pi with z = delta A/W^2, f = delta g/W.
// theta = pi x/(2 X), t = (1 + cos(tau))/4.
constexpr int modes=168, terms=105;
using Wave=array<C,8>;
using Rows=array<Coeff,13>;
struct Point {Wave y,x,xx,v,tt;};
using Series=array<I,terms>;
using Profile=array<I,modes>;
const I rho=3./128;

struct Proposal {
    I speed;
    Profile psi,u;
    array<array<Series,modes>,8> c;
    Proposal() {
        int n,k;
        require(bool(cin>>n>>k) && n==modes && k==terms,"dimensions");
        speed=read_number();
        require(speed.h<-.006 && speed.l>-.0062,"trial speed");
        for(auto* row:{&psi,&u}) {
            I val;
            for(int i=0;i<modes;i++) {
                (*row)[i]=read_number();
                if(i) val=val+(i%2?1:-1)*(*row)[i];
            }
            (*row)[0]=val; // exact zero at the equator
        }
        for(auto& component:c) for(auto& row:component)
            for(auto& a:row) a=read_number();
        for(int j=0;j<terms;j++) {
            I q=c[1][0][j];
            for(int k=1;k<modes;k++) q=q+(c[1][k][j]-c[0][k][j]);
            c[0][0][j]=q; // Q = Z at the axis
        }
    }
    static int freq(int i,int k) {return 2*k+int(i==3 || i==4);}
    // Absolute sums on two larger contours used for alias control.
    void outer(I freq0) const {
        require(freq0.l>.89 && freq0.h<.91,"spatial frequency");
        for(int i=0;i<8;i++) {
            I a,b;
            for(int k=0;k<modes;k++) for(int j=0;j<terms;j++) {
                I v=mag(c[i][k][j]);
                a=a+v*exponential(I(7./128)*freq0*freq(i,k));
                b=b+v*exponential(rho*freq0*freq(i,k)+I(.296875)*j);
            }
            require(max(a.h,b.h)<(i==5?2:.1),"outer series");
        }
        for(auto& row:{psi,u}) {
            I a;
            for(int k=0;k<modes;k++) a=a+mag(row[k])*exponential(I(7./128)*freq0*(2*k));
            require(a.h<.001,"launch series");
        }
    }
};

// All tables enclose exact trigonometric values. For a dot product
// sum candidate midpoints in binary64, charging input widths and a
// uniform gamma bound on all products and additions.
template<int n> struct BasisRow {
    array<double,n> m{},r{};
    void set(int i,I x) {
        m[i]=x.mid();
        r[i]=up(max(m[i]-x.l,x.h-m[i])+abs(m[i])*2.e-13);
    }
    I dot(const BasisRow& b) const {
        double v=0,err=0;
        for(int i=0;i<n;i++) {
            v+=m[i]*b.m[i];
            err+=r[i]*(abs(b.m[i])+b.r[i])+abs(m[i])*b.r[i];
        }
        return I(v)+pm(up(err*1.00000000001+1e-200));
    }
};
using TimeRow=BasisRow<terms>;
struct Schedule {
    struct Weights {TimeRow value,rate,acc;};
    vector<Weights> row;
    Schedule(int nt):row(nt+1) {
        Table table(nt);
        for(int j=0;j<=nt;j++) {
            // T'_k = k U_(k-1), U a finite cosine sum.
            I d[terms]{},dd[terms]{},u[2]{},du[2]{};
            for(int k=0;k<terms;k++) {
                I c=table.lookup(2*j*k).second;
                if(k) {
                    d[k]=4*k*u[(k-1)%2];
                    dd[k]=4*k*du[(k-1)%2];
                }
                u[k%2]=u[k%2]+(k?2:1)*c;
                du[k%2]=du[k%2]+2*d[k];
                row[j].value.set(k,c);
                row[j].rate.set(k,d[k]);
                row[j].acc.set(k,dd[k]);
            }
        }
    }
};
struct Space {
    using Spatial=BasisRow<modes>;
    struct Basis {Spatial re,im;};
    Basis wave[2][3];
    Space(const Table& tab,int pos,I omega,I height=rho) {
        for(int j=0;j<2;j++) for(int i=0;i<modes;i++) {
            int k=2*i+j;
            auto [s,c]=tab.lookup(k*pos);
            I v=k*omega,p=exponential(v*height),q=I(1)/p;
            I ch=.5*(p+q),sh=.5*(p-q);
            C a(c*ch,-s*sh),d(-v*s*ch,-v*c*sh);
            for(int l=0;l<3;l++) {
                C z=l==0?a:l==1?d:C(-sq(v))*a;
                wave[j][l].re.set(i,z.r);
                wave[j][l].im.set(i,z.i);
            }
        }
    }
    C at(const Profile& coeff,int j) const {
        Spatial t;
        for(int k=0;k<modes;k++) t.set(k,coeff[k]);
        auto& b=wave[0][j];
        return {b.re.dot(t),b.im.dot(t)};
    }
};
struct Slice {
    struct LineRow {
        TimeRow re,im;
        C dot(const TimeRow& t) const {return {re.dot(t),im.dot(t)};}
    };
    LineRow rows[8][3];
    Slice(const Space& a,const Proposal& p) {
        for(int i=0;i<8;i++) for(int j=0;j<terms;j++) {
            Space::Spatial t;
            for(int k=0;k<modes;k++) t.set(k,p.c[i][k][j]);
            for(int l=0;l<3;l++) {
                auto& b=a.wave[p.freq(i,0)][l];
                rows[i][l].re.set(j,t.dot(b.re));
                rows[i][l].im.set(j,t.dot(b.im));
            }
        }
    }
    Point at(const Schedule::Weights& t) const {
        Point z;
        for(int i=0;i<8;i++) {
            z.y[i]=rows[i][0].dot(t.value);
            z.x[i]=rows[i][1].dot(t.value);
            z.xx[i]=rows[i][2].dot(t.value);
            z.v[i]=rows[i][0].dot(t.rate);
            z.tt[i]=rows[i][0].dot(t.acc);
        }
        return z;
    }
};
