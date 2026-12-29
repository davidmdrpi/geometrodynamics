#include "strip.hpp"

State launch(const Free& a,const Data& d) {
    State z;
    I speed=wide(.0062);
    z.y={4*d.psi,4*d.psi,d.psi,0,0,0,d.rad,0};
    z.p={d.v[0]+3*d.v[2]+4*d.psix,d.v[1]+3*d.v[2]+4*d.psix,
         d.v[2]+d.psix,d.v[3],speed*a.circle*a.f[9],speed*a.circle*a.f[10],
         d.v[6]+d.dx[6],d.v[7]};
    return z;
}

State step(const Coefficients& b,const State& z,I dt,I time) {
    State box=z;
    for(int j=0;j<32;j++) {
        Fields f=b.affine?moving_source(b,box,time):source(b,box);
        State out=z;
        bool ok=true;
        for(int i=0;i<8;i++) {
            I beta1=i==0?0:(i==1?1:.5);
            I slope=b.weighted?beta1*b.u:I(0);
            // Linear kernel for the transported source. The opposite null
            // component with coefficient u/2 costs a constant kernel only.
            I cross=(b.weighted && i>1)?.5*b.u*box.p[i]:I(0);
            out.memory[i]=z.memory[i]+dt*slope*f[i];
            out.p[i]=z.p[i]+dt*(f[i]+cross+out.memory[i]);
            if(i!=4) out.y[i]=z.y[i]+dt*box.p[i];
            if(out.p[i].h>=box.p[i].h || (i!=4 && out.y[i].h>=box.y[i].h)) ok=false;
        }
        if(ok) return out;
        for(int i=0;i<8;i++) {
            box.p[i]=max(box.p[i].h,out.p[i].h*1.00001);
            box.y[i]=max(box.y[i].h,out.y[i].h*1.00001);
        }
    }
    throw runtime_error("slab bootstrap");
}

void transport(Coefficients& b,const Data& d,int power,int mode) {
    b.weighted=mode!=0;
    b.affine=mode==2;
    I dt=1./(1<<power);
    State z=launch(b.a,d);
    if(b.affine) {
        I shift=wide(.0062)*d.u;
        z.p[0]=z.p[1]=4*(shift+d.psix);
        z.p[2]=shift+d.psix;
        z.p[3]=z.p[4]=z.p[5]=z.y[6]=0;
        z.p[6]=b.phase*growth(4*d.psi)*b.a.f[11];
        z.p[7]=b.phase*growth(2*d.psi)*b.a.f[12];
    }
    if(b.weighted) {
        for(int i=1;i<8;i++) z.memory[i]=(i==1?1:.5)*b.u*z.p[i];
        // u Z(0) already has a factor 1/W. Its transport needs no slope.
        z.p[1]=z.p[1]+b.u*z.y[1];
    }
    int n=0;
    try {
        for(;n<(1<<power)/4;n++) {
            z=step(b,z,dt,(n+1)*dt);
            if((n+1)%(1<<(power-8))==0) {
                cout<<power<<" "<<mode<<" "<<(n+1)*dt.h;
                for(auto v:z.y) cout<<" "<<v.h;
                for(auto v:z.p) cout<<" "<<v.h;
                cout<<"\n";
            }
        }
    } catch(const runtime_error& error) {
        cout<<power<<" "<<mode<<" stop "<<n*dt.h<<" "<<error.what()<<"\n";
    }
}

int main(int argc,char** argv) {
    try {
        require(argc==2 && fegetround()==FE_TONEAREST,"rounding mode");
        int width=stoi(argv[1]);
        require(width==16 || width==24,"width");
        I rho=width/1024.;
        I end=read_number(),omega=pi/(2*end);
        int phase;
        require(bool(cin>>phase) && (phase==0 || phase==1),"phase");
        array<Coeff,13> rows;
        for(int i=0;i<13;i++) rows[i]=read_series(i==3 || i==8 || i==9,i==1 || i==5);
        for(int k=0;k<=degree;k+=2) rows[5][0]=rows[5][0]+rows[6][k];
        Coefficients b(rows,end,rho);
        b.phase=phase;
        Data d(b.a,rho,omega,phase,true);
        cout<<setprecision(17)<<b.iw.h<<" "<<b.u.h<<" "<<b.polar.h<<" "<<b.a.Q.h<<"\n";
        for(auto values:{b.slow.residual,d.dx,d.v}) {
            for(I v:values) cout<<v.h<<" ";
            cout<<"\n";
        }
        for(int mode=width==16?0:2;mode<=2;mode++)
            for(int power:{14,15}) transport(b,d,power,mode);
    } catch(const exception& e) {
        cerr<<e.what()<<"\n";
        return 1;
    }
}
