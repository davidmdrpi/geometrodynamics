#include "grid.hpp"
#include "../vortex_signed/driver.hpp"

// Large contours for the interpolation error. Continue d ell/dx=N
// vertically, using cosh(k y)-1 <= (y/d)(cosh(k d)-1).
void outer_background(const Rows& rows,I omega) {
    require(omega.l>.95 && omega.h<1,"frequency");
    I re,im;
    for(int i=0;i<13;i++) {
        I size;
        for(int k=0;k<=degree;k++) {
            I v=mag(rows[i][k]),e=exponential(wide(.066)*k*omega);
            size=size+e*v;
            if(!i) {
                re=re+v*(.5*(e+I(1)/e)-1);
                im=im+.5*v*(e-I(1)/e);
            }
        }
        double cap[]={2,4,3,2,1};
        require(size.h<(i<5?cap[i]:100),"background series");
    }
    require(re.h<.234 && im.h<.46,"outer lapse");
}

I spatial(I sample) {
    I eps=wide(1e-15);
    return (sample+eps)/(1-sq(pi*3840/7168)/8)+eps;
}
I whole(I sample) {
    I eps=wide(1e-15);
    return spatial((sample+eps)/(1-sq(pi*360/512)/8)+eps);
}

// On real time these three rows have time degree at most 104.
// Their larger spatial contour needs only the first derivatives.
I amplitude(I sample) {
    return (sample/(1-sq(pi*104/512)/8)+wide(1e-14))/(1-sq(pi*2200/7168)/8)+wide(1e-14);
}

struct Trial {
    I s0,w0,diff0;
    Norm initial;
    Fields force,position,rate,grad;
    I ham,mom,speed_error,axis,variation,offset,slope;
    Trial(const Proposal& p,const Coefficients& b,const Data& d) {
        auto& a=b.a;
        ham=spatial(read_number());
        mom=spatial(read_number());
        I psi=spatial(read_number()),px=spatial(read_number()),u=spatial(read_number());
        for(int i=0;i<M;i++) {
            I v=read_number();
            // W times the weighted Z derivative is regular at the axis.
            initial[i]=i==1?b.iw*spatial(a.circle*v):spatial(v);
        }
        for(auto& v:force) v=whole(read_number());
        for(auto* f:{&position,&rate,&grad}) for(auto& v:*f) v=amplitude(read_number());
        for(int k=0;k<modes;k++) {
            I e=exponential(wide(.91)*rho*(2*k)),weight=.5*(e+I(1)/e);
            for(int j=0;j<terms;j++) {
                I Q=p.c[0][k][j],Z=p.c[1][k][j],r=p.c[2][k][j];
                s0=s0+weight*mag(Q-3*r);
                w0=w0+weight*mag(Z-3*r);
                diff0=diff0+weight*mag(Q-Z);
            }
        }

        require(a.n.h<1.001 && a.fx[0].h<2.86 && a.fx[1].h<3.04 && a.fx[2].h<3.76
            && a.f[5].h<.811 && a.f[6].h<1.001 && a.f[7].h<1.001 && a.f[9].h<11.03
            && a.kinetic.h<3.18 && a.linear.h<4.5e-6 && a.mag0.h<5.81 && a.circle.h<.141
            && a.flux.h<90 && a.magnetic.h<34 && a.pot.h<.023 && a.packet[b.phase].h<.0007
            && max(d.psi.h,psi.h)<3e-6 && max(d.psix.h,px.h)<3.3e-5
            && d.u.h<6.4e-5 && u.h<1e-5,"launch caps");

        I z=wide(2.3)*(ham+wide(.00288)*mom);
        I dp=wide(1.8)*z,dx=wide(6.3)*z,du=wide(3.6)*(mom+14*z);
        I G=ham+wide(.02)*z+wide(4.e-5)*(20*du+4.5*z);
        require((2*G).h<z.l,"constraint estimate");
        speed_error=G/wide(.001344);
        I dv=speed0*du+speed_error*u;
        offset=psi+initial[10];
        slope=mag(p.speed+wide(.0061))*a.f[7]+mag(p.speed)*u+initial[2];
        initial[8]=initial[8]+4*dp;
        initial[9]=initial[9]+4*dp;
        initial[10]=initial[10]+dp;
        initial[0]=initial[0]+4*(dv+dx);
        initial[1]=initial[1]+4*(dv+dx+b.u*dp);
        initial[2]=initial[2]+dv+dx;
        if(b.phase) {
            initial[6]=initial[6]+wide(1.001)*growth(4*dp)*a.f[11];
            initial[7]=initial[7]+wide(1.001)*growth(2*dp)*a.f[12];
        }
        // Chebyshev velocity coefficients via T'_k = k U_(k-1).
        Series velocity{};
        for(auto& row:p.c[2]) {
            I sum[2]{};
            for(int k=terms-1;k>=1;k--) {
                sum[k%2]=sum[k%2]+4*k*row[k];
                I v=(k==1?1:2)*sum[k%2];
                velocity[k-1]=velocity[k-1]+v;
                if(k>1) variation=variation+2*mag(v);
            }
        }
        axis=velocity[0];
        for(int i=1;i<terms;i++) axis=axis-mag(velocity[i]);
    }
    Amplitudes amplitudes(const Coefficients& b,const State& error,I time,I speed) const {
        auto& a=b.a;
        auto& f=b.slow;
        auto& y=error.y;
        auto& p=error.p;
        I t=time*speed;
        Fields q;
        for(int i=0;i<8;i++) q[i]=rate[i]+grad[i]+p[i];
        I r=y[2],Q=y[0],Z=y[1];
        return {s0+Q+3*r+t*a.f[5],w0+Z+3*r+t*a.f[6],position[2]+r+t*a.f[7],position[3]+y[3]+t*a.f[8],
                diff0+Q+Z+t*(a.f[5]+a.f[6]),position[5]+y[5]+t*f.j1,q[4]+speed*f.e1+t*f.m1,
                q[1]+b.u*y[1]+speed*(a.f[6]+3*a.f[7])+t*(a.fx[6]+3*a.fx[7]),
                q[2]+speed*a.f[7]+t*a.fx[7],q[3]+speed*a.f[8]+t*a.fx[8],
                q[5]+b.u*y[5]+speed*f.j1+t*f.jx,position[6]+y[6],position[7]+y[7],q[6],q[7]};
    }
};

void run(const Coefficients& b,const Trial& v,const Transfers& tr,
         const Response& r,I h) {
    History history(v.initial);
    Fields base;
    nonlinear(b,v.amplitudes(b,State{},0,0),base);
    cout<<b.phase<<" start";
    cout<<" "<<v.ham.h<<" "<<v.mom.h<<" "<<v.speed_error.h<<" "<<v.axis.l<<" "<<v.variation.h;
    for(auto x:v.initial) cout<<" "<<x.h;
    for(auto x:v.force) cout<<" "<<x.h;
    cout<<"\n";
    int n=0;
    try {
        for(;;n++) {
            // Extend only the linear error system with zero load after t=1/2.
            I time=(n+1)*h;
            if(time.h>.5) time=.5;
            Norm box=history.input;
            for(int j=0;;j++) {
                require(j<96,"cell bootstrap");
                Fields total;
                nonlinear(b,v.amplitudes(b,polar_state(box),time,v.speed_error),total);
                Norm load{};
                for(int i=0;i<8;i++) {
                    I defect=v.force[i]+(i<6?time*v.speed_error*b.slow.residual[i]:I(0));
                    load[i]=h*(defect+max(0.,(total[i]-base[i]).h));
                }
                Norm next=history.input+tr.full*box+load;
                bool ok=true;
                for(int i=0;i<M;i++) if(next[i].h>=box[i].h) {
                    box[i]=next[i].h*1.001+1.e-60;
                    ok=false;
                }
                if(ok) {
                    history.advance(r,box,load);
                    break;
                }
            }
            if(!n) continue;
            I end=n*h;
            if(end.l>=.5) end=.5;
            I dv=v.speed_error*b.a.f[7];
            I rate=v.axis-dv-history.peak[2];
            I ref=history.peak[10]+end*dv;
            I affine=ref+v.offset+end*(v.variation+v.slope);
            cout<<b.phase<<" "<<n<<" "<<end.l<<" "<<rate.l<<" "<<ref.h<<" "<<affine.h;
            for(auto x:history.peak) cout<<" "<<x.h;
            cout<<"\n";
            if(end.l>=.5) return;
        }
    } catch(const runtime_error& e) {
        cout<<b.phase<<" stop "<<n<<" "<<e.what()<<"\n";
    }
}

int main(int argc,char** argv) {
    return driver(argc,argv,[](const auto& rows,auto& both,auto& init,const Chart& map,int N,int length) {
        Transfers tr(map,N,true);
        Response r(tr,length);
        vector<Proposal> proposals(2);
        for(int i=0;i<34;i++) {
            double x;
            require(bool(cin>>x) && isfinite(x),"sample header");
        }
        vector<Trial> trials;
        for(int p=0;p<2;p++) {
            outer_background(rows[p],map.omega);
            trials.emplace_back(proposals[p],both[p],init[p]);
        }
        for(int window:{length,length/2}) {
            cout<<"window "<<window<<"\n";
            for(auto* v:{&r.K,&r.E,&r.F}) v->resize(window+1);
            for(int p=0;p<2;p++) run(both[p],trials[p],tr,r,map.dx);
        }
    });
}
