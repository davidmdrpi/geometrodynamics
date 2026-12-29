// Standalone binary64 verifier, invoked by run.py. See docs/vortex_enclosure.md.
#include "fields.hpp"
#include <iostream>
#include <iomanip>
#include <string>
#include <cfenv>

using namespace std;
#define EACH for(int i=0;i<16;++i) for(int n=0;n<=N;++n)
using Box=State<I>;

I read_interval() {
    double a,b;
    require(bool(cin>>a>>b) && I(a,b).valid(),"interval input");
    return I(a,b);
}

struct Enclosure {
    Params p;
    Box x{};
    double time=0, peak=0, worst=0;
    int steps=0;
    double turn_min=1, turn_max=0;
    string bridge_face, entry_face;

    Enclosure() {
        p={read_interval(),read_interval(),read_interval(),read_interval(),read_interval(),
           read_interval(),read_interval(),read_interval(),read_interval()};
        EACH x[i][n]=read_interval();
    }
    // Order five enters order four only. Include every sign of every allowed position.
    void tail(const Box& tube,Box& err) {
        constexpr int m=5;
        I e=62.5*p.T0*exponential(tube[1][0]+3*tube[2][0]);
        auto term=[](int b){return pm((I(b)/1250000).h);};
        I s=term(90),w=term(45),r=term(45),g=term(45),z=term(16);
        I W=2*m*((2*m+1)*w+3*r), R=4*m*m*r;
        I add[]={2*m*((2*m-1)*s-3*r),W,W+3*R,4*m*m*g,
                 4*m*((m+1)*g+tube[4][0]*(3*r-w)),
                 4*m*(m+1)*g+2*tube[5][0]*(m*(w+3*r)-s+w),
                 4*m*m*term(70),4*m*m*z};
        for(int i=0;i<8;++i) err[8+i][N]=err[8+i][N]+e*add[i];
    }

    void advance(double h) {
        State<Poly<double>> y{},f{},d{};
        EACH y[i][n][0]=x[i][n].mid();
        for(int j=1;j<=order;++j) {
            rhs(y,p,f,d);
            EACH y[i][n][j]=h*(f[i][n]-d[i][n]*y[i][n])[j-1]/j;
        }
        State<Time> a{},b{},c{};
        EACH for(int j=0;j<=order;++j) a[i][n][j]=y[i][n][j];
        rhs(a,p,b,c);
        Box defect{}, path{}, endpoint{}, tube{};
        State<double> start{},size{},finish{};
        EACH {
            auto r=b[i][n]-c[i][n]*a[i][n];
            for(int j=0;j<order;++j) r[j]=r[j]-(j+1)*a[i][n][j+1]/I(h);
            path[i][n]=range(a[i][n],I(0,1));
            endpoint[i][n]=range(a[i][n],1);
            defect[i][n]=range(r,I(0,1));
            start[i][n]=(x[i][n]-a[i][n][0]).mag();
            size[i][n]=1.01*(start[i][n]+h*defect[i][n].mag())+1e-65;
        }
        bool ok=false;
        for(int j=0;j<16 && !ok;++j) {
            State<Diff> trial{},source{},diag{};
            EACH {
                trial[i][n]=Diff(path[i][n],pm(size[i][n]));
                tube[i][n]=path[i][n]+pm(size[i][n]);
            }
            rhs(trial,p,source,diag);
            Box forcing=defect;
            tail(tube,forcing);
            ok=true;
            EACH {
                auto& damp=diag[i][n];
                I residual=forcing[i][n]+source[i][n].d-damp.d*path[i][n];
                I rate=damp.a+damp.d;
                I decay=exponential(-rate*h);
                double bound=(decay*start[i][n]+I(h)*max(1.,decay.h)*residual.mag()).h;
                require(residual.valid() && rate.valid() && decay.valid() && isfinite(bound),
                        "invalid step");
                finish[i][n]=bound;
                double need=max(start[i][n],bound);
                if(!(need<size[i][n])) {
                    ok=false;
                    size[i][n]=need*1.03+1e-65;
                }
            }
        }
        require(ok,"tube did not close");
        check(tube,false);
        require((tube[10][0]-tube[9][0]).h<0,"sphere contraction");
        if(tube[9][0].l<=0 && tube[9][0].h>=0) {
            Box force{}, drag{};
            rhs(tube,p,force,drag);
            require(force[9][0].h<0,"ambiguous reversal");
            I rb=10*radius(tube);
            turn_min=min(turn_min,rb.l);
            turn_max=max(turn_max,rb.h);
        }
        EACH x[i][n]=endpoint[i][n]+pm(finish[i][n]);
        ++steps;
        time+=h;
    }

    I radius(const Box& a) const {return p.R0*exponential(a[2][0]);}
    I clock(const Box& a) const {return p.T0*exponential(a[1][0]+3*a[2][0]);}

    bool check(const Box& a,bool late) {
        I T=clock(a),R=radius(a),N0=p.N0*exponential(a[1][0]);
        I X=p.T0/(p.R0*p.R0*p.R0)*exponential(a[1][0]), U=X*X*N0*N0;
        I J=a[7][0]-p.h*a[6][0],w=a[9][0],r=a[10][0]-w,L=w+3*r,D=-L;
        double maxratio=0;
        string key;
        auto test=[&](I val,I cap,const char* name){
            require(val.valid() && cap.valid() && cap.l>0,"invalid comparison");
            double ratio=(I(val.mag())/cap).h;
            if(ratio>maxratio) { maxratio=ratio; key=name; }
        };
        auto dec=[](double v){return I(v)/1000000;};
        if(!late) {
            test(N0,1,"lapse"); test(T,dec(80),"clock"); test(dec(1080000),D,"D");
            test(w,dec(350000)*D,"wt"); test(r,dec(410000)*D,"rt");
            test(a[11][0],dec(710000)*D,"ct"); test(a[14][0],dec(1060000)*D,"pt");
            test(a[12][0],dec(150000),"At"); test(a[13][0],dec(20000),"Gt");
            test(a[15][0],dec(60),"bt"); test(a[4][0],dec(600000),"A");
            test(a[5][0],dec(250000),"G"); test(a[6][0],7,"phi"); test(J,dec(300000),"J");
            test(U,230,"U"); test(U*J,24,"UJ");
            test(U*(dec(280)+K*J*J),dec(650000),"wall");
            test(X*X,1200,"vector"); test(X*X*T*62.5,dec(10000),"gradient");
            test(T/(N0*N0),dec(1300000),"gauge"); test(T*N0/R*T*N0/R,dec(10),"curve");
            require((w-3*r).l>0,"negative electric damping");
        } else {
            bool small=U.h<.001;
            test(N0,dec(200000),"lapse"); test(T,dec(1)/1e13,"T"); test(X,15,"X");
            test(T/(N0*N0),dec(1)/1e6,"gauge");
            test(U,small?dec(150):I(7),"U"); test(J,small?dec(140000):dec(2000),"J");
            test(dec(245000),-w,"wt_min"); test(dec(245000),-r,"rt_min");
            test(w,dec(365000),"wt"); test(r,dec(365000),"rt");
            test(dec(1100000),D,"D");
            for(int j=4;j<=6;++j) test(a[j][0],7,"position");
            const int vel[]={750000,30000,10000,1340000};
            for(int j=0;j<4;++j) test(a[11+j][0],dec(vel[j]),"velocity");
            test(a[15][0],dec(1)/1e5,"Pi_velocity");
            test(a[7][1],16*dec(100),"Pi_slope");
            test(a[10][1],16*dec(160),"L_slope");
        }
        const int initial[]={9000,4500,4500,4500,4500,4500,7000,1600};
        const int last[]={600,100,100,180,80,80,350,200};
        double scale=1;
        for(int n=1;n<=N;++n) {
            if(late) scale*=16;
            for(int i=0;i<8;++i) {
                I q=dec(late?last[i]:initial[i]),v=q;
                if(i==7) v=late?dec(1)/1e4:dec(100);
                I vel=i==2?(a[10][n]-a[9][n])/3:a[8+i][n];
                test(n*n*n*a[i][n],scale*q,"position_coefficient");
                test(n*n*vel,scale*v,"velocity_coefficient");
            }
            if(late) test(n*n*a[10][n],scale*dec(220),"volume_coefficient");
        }
        if(late) {
            worst=maxratio;
            entry_face=key;
        } else if(maxratio>peak) {
            peak=maxratio;
            bridge_face=key;
        }
        if(!late && !(maxratio<1)) {
            cerr<<"failed "<<key<<" "<<maxratio<<"\n";
            throw runtime_error("bridge exited");
        }
        return maxratio<1;
    }
    void report() const {
        require(turn_max>turn_min && x[9][0].h<0,"missing reversal");
        auto pair=[](I v){cout<<' '<<v.l<<' '<<v.h;};
        cout<<steps<<' '<<time<<' '<<peak<<' '<<bridge_face<<' '<<worst<<' '<<entry_face;
        pair({turn_min,turn_max});
        pair(10*radius(x));
        pair(clock(x));
        pair(2*x[9][0]-3*x[10][0]);
        pair(x[7][0]-p.h*x[6][0]);
        pair(x[10][1]/16);
        pair(x[9][0]);
        pair(x[10][0]-x[9][0]);
        cout<<'\n';
    }
    // Cross-check against Disk.rhs, including an arbitrary allowed fifth order.
    void evaluate() {
        Box force{},drag{},extra{};
        rhs(x,p,force,drag);
        tail(x,extra);
        EACH {
            I v=force[i][n]-drag[i][n]*x[i][n]+extra[i][n];
            cout<<v.l<<' '<<v.h<<'\n';
        }
    }
};
int main(int argc,char** argv) {
    try {
        bool smooth=argc==4 && string(argv[3])=="smooth" && string(argv[2])=="1";
        require((argc==2 || argc==3 || smooth) && fegetround()==FE_TONEAREST,"usage or rounding mode");
        cout<<setprecision(17);
        Enclosure proof;
        if(string(argv[1])=="rhs") {
            proof.evaluate();
            return 0;
        }
        int power=stoi(argv[1]);
        require(power==5 || power==6,"invalid time step");
        double h=ldexp(1.,-power);
        require(proof.x[9][0].l>0,"initial expansion");
        require(smooth || (argc==3 && (string(argv[2])=="0" || string(argv[2])=="1")),"phase");
        double stop=string(argv[2])=="0" ? 19.6875 : 15.234375;
        // The wider smooth-sample hull needs another 1/256 before the radius gate.
        if(smooth) stop += 1./256;
        while(proof.time<stop) {
            // Refine at reversal to bound the radius more closely.
            double step=proof.x[9][0].mag()<.02 ? h/64 : h;
            proof.advance(min(step,stop-proof.time));
        }
        require(proof.radius(proof.x).h < (I(1)/5242880).l,"radius missed");
        require(proof.check(proof.x,true),"entry failed");
        proof.report();
        return 0;
    } catch(const exception& e) {
        cerr<<e.what()<<"\n";
        return 1;
    }
}
