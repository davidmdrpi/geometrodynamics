// Square-root neck. Canonical variables are integrated Fourier coefficients
// of momentum and nodal Fourier coefficients of position. No pointwise
// velocity inversion is applied to a projected momentum.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
struct Stop { int code; };
struct Refine { int node; };
constexpr int columns=29;

template<int K> struct Neck {
    static constexpr int D=2*K;
    using Vec=std::array<double,D>;
    struct Node { Vec q,p; };
    using State=std::vector<Node>;
    struct Angle { Vec f,df; double wt; };
    struct Point {
        double r,a,b,c,e,A,B,C,det;
    };
    struct Sample {
        const Angle* angle;
        Point g;
        int element;
        double u,w,Q;
    };
    struct Metrics {
        double auditResidual=0, peakEnergy=0, peakSite=0;
        double dense=0, projected=0, localPanels=0, dense8=0;
        double gap=1, low=1, peak=0, where=0, phi=0, energy=0, zone[4]={};
    };
    int n,base,limit,auditFactor;
    bool fixed;
    double z,drive,dz,db;
    std::vector<double> rest,mass;
    std::vector<int> level;
    std::vector<Vec> guess;
    std::vector<std::vector<Angle>> rules;
    std::vector<Sample> samples;
    int lo,hi,updates=0,iterations=0,duals=0;
    double error=0,jump=0,variation=0,minGap=1,failedGap=1,failedTime=0;
    int failedNode=-1;

    Neck(int n,bool fixed,double z,double drive,int base,int limit,int auditFactor):
        n(n),base(base),limit(limit),auditFactor(auditFactor),fixed(fixed),
        z(z),drive(drive),rest(2*n+1),mass(2*n+1),level(n+1),guess(n+1) {
        const double a=std::pow(std::sin(1.),2);
        dz=a*std::atanh(std::cos(1.))/n;
        db=(std::acos(0.)-1)/n;
        for(int i=0;i<=n;i++) rest[i]=a*std::cosh(i*dz/a);
        for(int i=n;i<=2*n;i++) {
            if(i>n) rest[i]=std::sin(1+(i-n)*db);
            mass[i]=(i==n || i==2*n ? 0.5 : 1)*db*rest[i];
        }
        for(int p=base;p<=limit*auditFactor;p*=2) {
            rules.emplace_back();
            for(int j=0;j<=p;j++) {
                Angle angle{};
                angle.wt=(j==0 || j==p ? 1. : 2.)/p;
                for(int m=0;m<D;m++) {
                    int winding=2*(m%K)+(m>=K);
                    double arg=winding*std::acos(0.)*j/p;
                    angle.f[m]=std::cos(arg);
                    angle.df[m]=-winding*std::sin(arg);
                }
                rules.back().push_back(angle);
            }
        }
        samples.reserve(2*(limit+1));
    }

    static double dot(const Vec& x,const Vec& y,int offset) {
        double t=0;
        for(int j=offset;j<offset+K;j++) t+=x[j]*y[j];
        return t;
    }

    static Point point(const Vec& q,const Vec& grad,const Angle& s) {
        double r=dot(q,s.f,0),a=dot(grad,s.f,0),b=dot(grad,s.f,K);
        if(!(r>0)) throw Stop{1};
        double c=dot(q,s.df,0)/r,e=dot(q,s.df,K)/r;
        double A=1+a*a+c*c,B=1+b*b+e*e,C=a*b+c*e;
        return {r,a,b,c,e,A,B,C,A*B-C*C};
    }

    static double radicand(const Point& g,double u,double w) {
        return g.det-u*(g.B*u-g.C*w)-w*(g.A*w-g.C*u);
    }

    // Assemble both incident half-elements before solving for a single
    // velocity vector. The band contributes its endpoint mass at the rim.
    void prepare(const State& s,int i) {
        lo=i==n ? K : 0;
        hi=i==0 && fixed ? K : D;
        samples.clear();
        for(int l=std::max(0,i-1);l<=std::min(i,n-1);l++) {
            Vec grad;
            for(int j=0;j<D;j++) grad[j]=(s[l+1].q[j]-s[l].q[j])/dz;
            for(const auto& angle:rules[level[i]])
                samples.push_back({&angle,point(s[i].q,grad,angle),l,0,0,0});
        }
    }

    using Matrix=std::array<Vec,D>;

    void factor(Matrix& H,Vec& b) const {
        for(int j=lo;j<hi;j++) {
            for(int k=lo;k<=j;k++) {
                double a=H[j][k];
                for(int m=lo;m<k;m++) a-=H[j][m]*H[k][m];
                if(k==j) {
                    if(!(a>0)) throw Stop{2};
                    H[j][j]=1/std::sqrt(a);
                } else {
                    H[j][k]=a*H[k][k];
                    b[j]-=H[j][k]*b[k];
                }
            }
            b[j]*=H[j][j];
        }
        for(int j=hi-1;j>=lo;j--) {
            for(int k=j+1;k<hi;k++) b[j]-=H[k][j]*b[k];
            b[j]*=H[j][j];
        }
    }

    static void accumulate(Matrix& H,const Vec& f,double rr,double rw,double ww) {
        for(int j=0;j<K;j++) for(int k=0;k<K;k++) {
            H[K+j][k]+=rw*f[K+j]*f[k];
            if(k<=j) {
                H[j][k]+=rr*f[j]*f[k];
                H[K+j][K+k]+=ww*f[K+j]*f[K+k];
            }
        }
    }

    // Dual warm start for nearly tangent Newton steps. Use the variational
    // representation sqrt(Q)=min_{lambda>0} (lambda Q+1/lambda)/2.
    // Eliminate the multiplier step via a D by D Schur complement.
    void dual(int i,const Vec& p,Vec& v) {
        struct Mult {double x=1,old=1,step=0;};
        std::vector<Mult> m(samples.size());
        double last=1e100,alpha=1,slope=0;
        for(int it=0;it<160;it++) {
            Matrix A{};
            double value=0;
            for(int j=lo;j<hi;j++) A[j][j]=mass[i];
            for(size_t j=0;j<m.size();j++) {
                const auto& t=samples[j];
                const auto& g=t.g;
                const double w=0.5*dz*t.angle->wt*g.r,x=m[j].x;
                accumulate(A,t.angle->f,w*x*g.B,-w*x*g.C,w*x*g.A);
                value+=w*(g.det*x+1/x);
            }
            Matrix H=A;
            v=p;
            factor(A,v);
            for(int j=lo;j<hi;j++) value+=v[j]*p[j];
            if(value>last-1e-4*alpha*slope+1e-13*dz) {
                alpha*=0.5;
                for(auto& a:m) a.x=a.old+alpha*a.step;
                continue;
            }
            Vec b{};
            double mismatch=0;
            for(size_t j=0;j<m.size();j++) {
                auto& t=samples[j];
                const auto& g=t.g;
                const auto& f=t.angle->f;
                const double x=m[j].x;
                double u=dot(v,f,0),w=dot(v,f,K);
                t.u=g.B*u-g.C*w;
                t.w=g.A*w-g.C*u;
                t.Q=radicand(g,u,w)-1/(x*x);
                mismatch=std::max(mismatch,std::abs(t.Q)*x*x);
                double h=0.5*dz*t.angle->wt*g.r*x*x*x;
                accumulate(H,f,h*t.u*t.u,h*t.u*t.w,h*t.w*t.w);
                for(int k=0;k<K;k++) {
                    b[k]+=0.5*h*t.Q*t.u*f[k];
                    b[K+k]+=0.5*h*t.Q*t.w*f[K+k];
                }
            }
            if(mismatch<0.005) return;
            for(int j=0;j<lo;j++) b[j]=0;
            for(int j=hi;j<D;j++) b[j]=0;
            factor(H,b);
            alpha=1; slope=0; last=value;
            for(size_t j=0;j<m.size();j++) {
                const auto& t=samples[j];
                auto& a=m[j];
                a.old=a.x;
                a.step=a.x*a.x*a.x*(t.u*dot(b,t.angle->f,0)+t.w*dot(b,t.angle->f,K)-0.5*t.Q);
                if(a.step<0) alpha=std::min(alpha,-0.95*a.x/a.step);
                slope-=0.5*dz*t.angle->wt*t.g.r*t.Q*a.step;
            }
            for(auto& a:m) a.x=a.old+alpha*a.step;
        }
        throw Stop{5};
    }

    // Minimize -L(v) - p.v in the intersection of open velocity ellipsoids.
    // The positive Hessian is the projected sum of a Gram term and a rank-one term.
    double solve(const State& s,int i,Vec& v) {
        prepare(s,i);
        const auto& p=s[i].p;
        double scale=dz;
        for(int m=lo;m<hi;m++) scale=std::max(scale,std::abs(p[m]));
        Vec origin{},step{};
        double alpha=1,old=0,slope=0,previous=0;
        for(int it=1;it<=60;it++) {
            if(it==15) {
                duals++;
                dual(i,p,v);
                alpha=1; slope=0; old=1e100; previous=0;
            }
            double value=0;
            Vec b{};
            for(int j=lo;j<hi;j++) {
                b[j]=p[j]-mass[i]*v[j];
                value+=v[j]*(0.5*mass[i]*v[j]-p[j]);
            }
            bool feasible=true;
            for(auto& t:samples) {
                const auto& g=t.g;
                const auto& f=t.angle->f;
                t.u=dot(f,v,0); t.w=dot(f,v,K);
                t.Q=radicand(g,t.u,t.w);
                if(!(t.Q>0)) {feasible=false;break;}
                const double h=0.5*dz*t.angle->wt*g.r/std::sqrt(t.Q);
                value-=h*t.Q;
                const double pr=h*(g.B*t.u-g.C*t.w),pv=h*(g.A*t.w-g.C*t.u);
                for(int m=0;m<K;m++) {
                    b[m]-=pr*f[m];
                    b[K+m]-=pv*f[K+m];
                }
            }
            double norm=0;
            for(int j=lo;j<hi;j++) norm=std::max(norm,std::abs(b[j])/scale);
            failedGap=norm;
            if(!feasible || (norm>std::max(1.5,previous*0.95)) || (it>1 && value>old-1e-4*alpha*slope+1e-14*scale &&
                             norm>0.5*previous)) {
                if(it==1) {
                    step=v; slope=0; old=1e100;
                }
                alpha*=0.5;
                for(int j=lo;j<hi;j++) v[j]=origin[j]+alpha*step[j];
                continue;
            }
            if(norm<2e-10 || (it>15 && norm<2e-8)) {
                error=std::max(error,norm);
                iterations=std::max(iterations,it);
                return -value;
            }
            Matrix H{};
            for(const auto& t:samples) {
                const auto& g=t.g;
                const auto& f=t.angle->f;
                double h=0.5*dz*t.angle->wt*g.r/std::sqrt(t.Q);
                double a=g.B*t.u-g.C*t.w,b0=g.A*t.w-g.C*t.u;
                double rr=h*(g.B+a*a/t.Q),rw=h*(-g.C+a*b0/t.Q),ww=h*(g.A+b0*b0/t.Q);
                accumulate(H,f,rr,rw,ww);
            }
            for(int j=lo;j<hi;j++) H[j][j]+=mass[i];
            origin=v; old=value; previous=norm; alpha=1;
            step=b;
            for(int j=0;j<lo;j++) step[j]=0;
            for(int j=hi;j<D;j++) step[j]=0;
            factor(H,step);
            slope=0;
            for(int j=lo;j<hi;j++) slope+=b[j]*step[j];
            // The first positive root of Q(v + alpha step) gives the exact
            // feasible interval. Stay inside it even for a poor warm start.
            for(const auto& t:samples) {
                const auto& g=t.g;
                double du=dot(step,t.angle->f,0),dw=dot(step,t.angle->f,K);
                double bu=g.B*du-g.C*dw,bw=g.A*dw-g.C*du;
                double cross=t.u*bu+t.w*bw, curve=du*bu+dw*bw;
                double probe=alpha/0.9;
                if(probe*(2*cross+probe*curve)>=t.Q) {
                    double root=std::sqrt(cross*cross+t.Q*curve);
                    alpha=0.9*(cross>0 ? t.Q/(root+cross) : (root-cross)/curve);
                }
            }
            for(int j=lo;j<hi;j++) v[j]+=alpha*step[j];
        }
        throw Stop{3};
    }

#include "log_neck.inc"

    void check(const State& s,int i,const Vec& v,double time,Metrics* obs) {
        // Keep uniform probes between angles even on promoted nodes.
        // At output, also audit their composite rule on twice the panels.
        const bool log=layered(i);
        if(log && obs) checkLayer(s,i,*obs);
        int factor=obs ? auditFactor : 2;
        int index=level[i];
        for(int m=factor;m>1;m/=2) index++;
        const auto& rule=rules[index];
        double margin=1, gap=1;
        for(int l=std::max(0,i-1);l<=std::min(i,n-1);l++) {
            Vec grad;
            for(int j=0;j<D;j++) grad[j]=(s[l+1].q[j]-s[l].q[j])/dz;
            for(const auto& a:rule) {
                Point g=point(s[i].q,grad,a);
                double u=dot(v,a.f,0),w=dot(v,a.f,K);
                double Q=radicand(g,u,w);
                if(log) {
                    int side=l-std::max(0,i-1);
                    const auto& axis=samples[side*layerRule.size()];
                    double raw=radicand(axis.g,axis.u,axis.w);
                    Q=(Q-raw)+axis.g.det*std::exp(seeds[i][hi+side]);
                }
                if(!std::isfinite(Q)) throw Stop{2};
                margin=std::min(margin,Q/g.det);
                if(g.A-u*u>0) gap=std::min(gap,Q/(g.A-u*u));
                if(obs && Q>0) {
                    obs->low=std::min(obs->low,g.r);
                    double density=g.r*(g.det/std::sqrt(Q)-std::sqrt(g.A));
                    const double excess=0.5*dz*a.wt*density;
                    if(!log) obs->dense+=excess;
                    if(!log) obs->dense8+=excess*std::clamp(double(n)/8-l,0.,1.);
                    if(density>obs->peak) {
                        obs->localPanels=base<<level[i];
                        obs->peak=density; obs->where=double(i)/n;
                        obs->phi=90.*(&a-rule.data())/(rule.size()-1);
                    }
                }
            }
        }
        // Allocate resolution as the normalized distance to the velocity
        // boundary falls. At the cap only a sampled violation is fatal.
        if((base<<level[i])<limit && margin<promotion/(1<<(2*level[i])))
            throw Refine{i};
        if(!(margin>0)) {
            failedNode=i; failedGap=gap; failedTime=time;
            throw Stop{4};
        }
        minGap=std::min(minGap,gap);
        if(obs) obs->gap=std::min(obs->gap,gap);
    }

    void traction(const Sample& t,int i,State& out) const {
        const auto& g=t.g;
        const auto& f=t.angle->f;
        const auto& df=t.angle->df;
        const int l=t.element;
        const double h=std::sqrt(t.Q),wt=0.5*dz*t.angle->wt;
        const double A=g.A-t.u*t.u,B=g.B-t.w*t.w,C=g.C-t.u*t.w;
        const double k=-g.r*wt/h;
        double La=k*(B*g.a-C*g.b),Lb=k*(A*g.b-C*g.a);
        double Lc=k*(B*g.c-C*g.e),Le=k*(A*g.e-C*g.c);
        double Lr=-wt*h-(Lc*g.c+Le*g.e)/g.r;
        for(int j=0;j<K;j++) {
            out[i].p[j]+=Lr*f[j]+Lc*df[j]/g.r;
            out[i].p[K+j]+=Le*df[K+j]/g.r;
            double rflux=La*f[j]/dz,vflux=Lb*f[K+j]/dz;
            out[l].p[j]-=rflux; out[l+1].p[j]+=rflux;
            out[l].p[K+j]-=vflux; out[l+1].p[K+j]+=vflux;
        }
    }

    // Differentiate L with respect to q holding velocities fixed. At the
    // Legendre solution this equals minus the position derivative of H.
    double rhs(const State& s,State& out,double time,Metrics* obs=nullptr) {
        std::fill(out.begin(),out.end(),Node{});
        for(int i=0;i<=n;i++) {
            auto& v=guess[i];
            failedTime=time; failedNode=i;
            double energy=reconstruct(s,i,v);
            double nodal=0;
            check(s,i,v,time,obs);
            out[i].q=v;
            if(obs) obs->energy+=energy;
            int last=-1;
            double a0=0,d0=0;
            for(const auto& t:samples) {
                const auto& g=t.g;
                const int l=t.element;
                if(l!=last) {
                    a0=(rest[l+1]-rest[l])/dz;
                    d0=std::sqrt(1+a0*a0);
                    out[i].p[0]+=dz*d0;
                    double correction=rest[i]*a0/d0;
                    out[l].p[0]-=correction;
                    out[l+1].p[0]+=correction;
                    last=l;
                }
                const double h=std::sqrt(t.Q),wt=0.5*dz*t.angle->wt;
                if(obs) {
                    obs->energy-=wt*(d0*g.r+rest[i]*a0/d0*(g.a-a0));
                    double excess=wt*g.r*(g.det/h-std::sqrt(g.A));
                    obs->projected+=excess;
                    nodal+=excess;
                    if(nodal>obs->peakEnergy) {
                        obs->peakEnergy=nodal;
                        obs->peakSite=double(i)/n;
                    }
                    for(int j=0;j<4;j++) {
                        double cells=double(n)/(8<<j);
                        obs->zone[j]+=excess*std::clamp(cells-l,0.,1.);
                    }
                    continue;
                }
                traction(t,i,out);
            }
        }
        for(int i=n;i<=2*n;i++) for(int j=K;j<D;j++) {
            const double m=2*(j-K)+1, r=rest[i];
            const double stiffness=m*m*mass[i]/(r*r);
            if(i>n) {
                out[i].q[j]=s[i].p[j]/mass[i];
                if(obs) obs->energy+=0.5*s[i].p[j]*out[i].q[j];
            }
            out[i].p[j]-=stiffness*s[i].q[j];
            if(obs) obs->energy+=0.5*stiffness*s[i].q[j]*s[i].q[j];
            if(i<2*n) {
                double diff=s[i+1].q[j]-s[i].q[j];
                double flux=(rest[i]+rest[i+1])*diff/(2*db);
                out[i].p[j]+=flux; out[i+1].p[j]-=flux;
                if(obs) obs->energy+=0.5*flux*diff;
            }
        }
        for(int j=0;j<K;j++) {
            out[n].p[j]=0;
            if(fixed) out[0].p[K+j]=0;
        }
        double force=time*z<8*std::acos(-1.) ? drive*std::pow(std::sin(time*z/8),4)*std::cos(time*z):0;
        out[n].p[K]+=force;
        return force*out[n].q[K];
    }

    static void add(State& out,const State& s,const State& k,double dt) {
        for(size_t i=0;i<s.size();i++) for(int j=0;j<D;j++) {
            out[i].q[j]=s[i].q[j]+dt*k[i].q[j];
            out[i].p[j]=s[i].p[j]+dt*k[i].p[j];
        }
    }

    void record(const State& s,State& k,double time,double work,double* rows,int index) {
        Metrics obs;
        rhs(s,k,time,&obs);
        int top=base;
        for(int m:level) top=std::max(top,base<<m);
        double row[columns]={time,obs.low,s[0].q[0],s[0].q[1],s[n].q[K],
            obs.energy,work,jump,variation,obs.energy-work-jump,
            obs.gap,minGap,obs.peak,obs.where,obs.phi,
            obs.zone[0],obs.zone[1],obs.zone[2],obs.zone[3],
            double(top),double(updates),error,double(iterations),guess[n][K],
            obs.dense,obs.projected,obs.localPanels,obs.dense8,double(duals)};
        std::copy(row,row+columns,rows+columns*index);
        if(extra) {
            double impulse=0,quad=0;
            for(int i=0;i<n;i++) {
                impulse+=s[i].p[0]; quad+=s[i].p[1];
            }
            const double data[extraColumns]={double(calls),lowestLog,residualLog,
                obs.auditResidual,obs.peakEnergy,obs.peakSite,
                impulse,quad,s[0].p[0],s[0].p[1]};
            std::copy(data,data+extraColumns,extra+extraColumns*index);
        }
    }

#include "temporal_neck.inc"

    void run(int count,int stride,double* rows,double* snapshot=nullptr) {
        State s(2*n+1),k=s,tmp=s,next=s;
        for(int i=0;i<=2*n;i++) s[i].q[0]=rest[i];
        double work=0,dt=0.01/stride;
        const int steps=(count-1)*stride;
        for(int j=0;j<=steps;) {
            const double time=dt*j, prior=minGap, priorLog=lowestLog;
            try {
                if(j%stride==0) {
                    record(s,k,time,work,rows,j/stride);
                }
                if(j==steps) {
                    if(snapshot) for(int i=0;i<=n;i++) {
                        double* dst=snapshot+3*D*i;
                        std::copy(s[i].q.begin(),s[i].q.end(),dst);
                        std::copy(s[i].p.begin(),s[i].p.end(),dst+D);
                        std::copy(guess[i].begin(),guess[i].end(),dst+2*D);
                    }
                    break;
                }
                double power=rhs(s,k,time);
                add(next,s,k,dt/6); add(tmp,s,k,dt/2);
                power+=2*rhs(tmp,k,time+dt/2);
                add(next,next,k,dt/3); add(tmp,s,k,dt/2);
                power+=2*rhs(tmp,k,time+dt/2);
                add(next,next,k,dt/3); add(tmp,s,k,dt);
                power+=rhs(tmp,k,time+dt);
                add(s,next,k,dt/6);
                work+=dt*power/6;
                j++;
            } catch(Refine ref) {
                // Return to the start of this step. Rebuild the local
                // Legendre transform on both grids at identical (q,p).
                minGap=prior; lowestLog=priorLog;
                int i=ref.node;
                double old=solve(s,i,guess[i]);
                level[i]++; updates++;
                double delta=reconstruct(s,i,guess[i])-old;
                jump+=delta; variation+=std::abs(delta);
            }
        }
    }
};

template<int K>
int execute(int n,int fixed,double z,double drive,int base,int limit,int audit,
            int count,int stride,double* rows,double* failure) {
    Neck<K> model(n,fixed,z,drive,base,limit,audit);
    try {
        model.run(count,stride,rows);
    } catch(Stop stop) {
        failure[0]=model.failedTime; failure[1]=model.failedNode; failure[2]=model.failedGap;
        return stop.code;
    }
    return 0;
}
} // namespace

extern "C" int canonical(int modes,int n,int fixed,double z,double drive,int base,int limit,
                         int audit,int count,int stride,double* rows,double* failure) {
    auto fn=modes==3?execute<3>:modes==5?execute<5>:execute<7>;
    return fn(n,fixed,z,drive,base,limit,audit,count,stride,rows,failure);
}

// Small projected system for the independent determinant-variation test.
extern "C" int canonical_rhs(int n,int fixed,const double* data,double* result) {
    Neck<2> model(n,fixed,1.,0.,6,6,8);
    Neck<2>::State s(2*n+1),ds=s;
    for(int i=0;i<=2*n;i++) for(int j=0;j<4;j++) {
        s[i].q[j]=data[8*i+j];
        s[i].p[j]=data[8*i+4+j];
    }
    // Deliberately start outside the timelike domain on a free coordinate.
    model.guess[0][0]=3;
    try {
        model.rhs(s,ds,0.);
    } catch(Stop stop) {
        return stop.code;
    }
    for(int i=0;i<=2*n;i++) for(int j=0;j<4;j++) {
        result[8*i+j]=ds[i].q[j];
        result[8*i+4+j]=ds[i].p[j];
    }
    return 0;
}

// Reproduce a selected K=5 output from rest and return all neck nodes.
extern "C" int snapshot(int n,int fixed,double z,double drive,int count,int stride,
                        double* rows,double* state) {
    Neck<5> model(n,fixed,z,drive,10,160,8);
    try {
        model.run(count,stride,rows,state);
        return 0;
    } catch(Stop stop) {
        return stop.code;
    }
}

extern "C" int log_neck(int n,int fixed,double z,double drive,int depth,int order,
                        const double* rule,double cut,double promotion,int count,int stride,
                        double* rows,double* extra,double* failure) {
    Neck<5> model(n,fixed,z,drive,10,10<<depth,8);
    model.extra=extra;
    model.promotion=promotion;
    if(order) model.configure(order,rule,cut);
    try {
        model.run(count,stride,rows);
    } catch(Stop stop) {
        failure[0]=model.failedTime; failure[1]=model.failedNode; failure[2]=model.failedGap;
        return stop.code;
    }
    return 0;
}

// Reconstruct a selected unconstrained peak and its contribution to the
// adjacent nodal forces. Input contains the archived (q,p,v) and slopes.
extern "C" int log_patch(int n,int i,int order,const double* rule,double cut,
                         const double* data,double* result) {
    Neck<5> model(n,false,1.,0.,10,160,8);
    Neck<5>::State s(2*n+1),out=s;
    if(order) model.configure(order,rule,cut);
    model.level[i]=4;
    for(int j=0;j<10;j++) {
        s[i].q[j]=data[j];
        s[i].p[j]=data[10+j];
        model.guess[i][j]=data[20+j];
        if(i) s[i-1].q[j]=data[j]-model.dz*data[30+j];
        s[i+1].q[j]=data[j]+model.dz*data[(i?40:30)+j];
    }
    try {
        auto& v=model.guess[i];
        double energy=model.reconstruct(s,i,v);
        double gap=0;
        for(const auto& t:model.samples) {
            model.traction(t,i,out);
            energy-=0.5*model.dz*t.angle->wt*t.g.r*std::sqrt(t.g.A);
            gap=std::min(gap,std::log(t.Q/t.g.det));
        }
        if(order) {
            gap=model.seeds[i][10];
            if(i) gap=std::min(gap,model.seeds[i][11]);
        }
        result[0]=gap; result[1]=energy;
        std::copy(v.begin(),v.end(),result+2);
        for(int j=std::max(0,i-1);j<=i+1;j++)
            std::copy(out[j].p.begin(),out[j].p.end(),result+12+10*(j-i+1));
    } catch(Stop stop) {
        return stop.code;
    }
    return 0;
}

extern "C" int temporal_neck(int n,int fixed,double z,double drive,const double* rule,
                             double tolerance,double bracket,double capFactor,int count,double* rows,
                             double* extra,double* stats,double* failure) {
    Neck<5> model(n,fixed,z,drive,10,160,8);
    model.extra=extra;
    model.configure(10,rule,5e-5);
    try {
        model.adaptive(count,tolerance,bracket,capFactor,rows,stats);
    } catch(Stop stop) {
        failure[0]=model.failedTime; failure[1]=model.failedNode; failure[2]=model.failedGap;
        return stop.code;
    }
    return 0;
}
