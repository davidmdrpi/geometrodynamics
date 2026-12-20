// Variational Fourier projection of a radial graph and one real scalar.
// K radius harmonics 0,2,... and K scalar harmonics 1,3,... at each node.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
struct Stop { int code; };
template<int K> struct Solver {
    static constexpr int D=2*K;
    using Vec=std::array<double,D>;
    struct Node {Vec q, u;};
    using State=std::vector<Node>;
    struct Block { double mass[D][D]; Vec force; };
    struct Angle {Vec value, derivative; double weight;};
    int n;
    bool fixed, root=false;
    double *event=nullptr, *trace=nullptr;
    double clock=0, xmin=0, xmax=0;
    int stage=0;
    double dz,db,z,drive;
    State rest;
    std::vector<Block> blocks;
    std::vector<Angle> angles, audit;
    double margin=1, speed=0;

    Solver(int n,bool fixed,int panels,double z,double drive)
        : n(n),fixed(fixed),z(z),drive(drive),rest(2*n+1),blocks(2*n+1) {
        double a=std::sin(1.)*std::sin(1.);
        dz=a*std::atanh(std::cos(1.))/n;
        db=(std::acos(0.)-1)/n;
        for(int i=0;i<=n;i++) rest[i].q[0]=a*std::cosh(i*dz/a);
        for(int i=1;i<=n;i++) rest[n+i].q[0]=std::sin(1.+i*db);
        angles=grid(panels);
    }

    static std::vector<Angle> grid(int panels) {
        std::vector<Angle> result;
        for(int i=0;i<=panels;i++) {
            Angle s{};
            s.weight=(i==0||i==panels ? 1. : 2.)/panels;
            for(int j=0;j<D;j++) {
                int m=2*(j%K)+(j>=K);
                double phase=m*std::acos(0.)*i/panels;
                s.value[j]=std::cos(phase);
                s.derivative[j]=-m*std::sin(phase);
            }
            result.push_back(s);
        }
        return result;
    }

    // Endpoint quadrature on each linear axial element. Output either
    // energies or the velocity Hessian and Euler-Lagrange residual.
    template<bool measure, bool inspect=false>
    void neck(const State& s,double* energy) {
        const auto& points=inspect ? audit : angles;
        for(int i=0;i<n;i++) {
            Vec grad{}, rate{}, flux{};
            for(int j=0;j<D;j++) {
                grad[j]=(s[i+1].q[j]-s[i].q[j])/dz;
                rate[j]=(s[i+1].u[j]-s[i].u[j])/dz;
            }
            const double a0=(rest[i+1].q[0]-rest[i].q[0])/dz;
            const double d0=std::sqrt(1+a0*a0);
            for(int l=i;l<=i+1;l++) {
                auto& block=blocks[l];
                for(const auto& angle:points) {
                    const auto& f=angle.value;
                    const auto& df=angle.derivative;
                    double r=0,u=0,w=0,a=0,b=0,c=0,e=0,da=0,dbdt=0,dc=0,de=0;
                    for(int j=0;j<K;j++) {
                        r+=f[j]*s[l].q[j];
                        u+=f[j]*s[l].u[j]; w+=f[K+j]*s[l].u[K+j];
                        a+=f[j]*grad[j]; b+=f[K+j]*grad[K+j];
                        c+=df[j]*s[l].q[j]; e+=df[K+j]*s[l].q[K+j];
                        da+=f[j]*rate[j]; dbdt+=f[K+j]*rate[K+j];
                        dc+=df[j]*s[l].u[j]; de+=df[K+j]*s[l].u[K+j];
                    }
                    const double inv=1/r;
                    c*=inv; e*=inv;
                    dc=(dc-c*u)*inv; de=(de-e*u)*inv;
                    const double h=1+a*a+c*c, d2=h-u*u;
                    if(!(d2>0 && r>0)) {
                        if constexpr(inspect) {
                            energy[2]=1;
                            continue;
                        }
                        throw Stop{1};
                    }
                    const double d=std::sqrt(d2), id=1/d, id2=id*id;
                    const double j=(a*b+c*e-u*w)*id2;
                    const double x=b*b+e*e-w*w-j*j*d2;
                    if constexpr(inspect) {
                        // Denser check at output times only. Never changes the projection.
                        energy[0]=std::min(energy[0],x);
                        energy[1]=std::max(energy[1],x);
                        continue;
                    }
                    const double gap=root ? 1+x : 1-0.5*std::abs(x);
                    if(!(gap>0 && std::isfinite(x))) {
                        if(event) {
                            double hit[]={clock,double(stage),x,double(i),double(l)/n,
                                90.*(&angle-angles.data())/(angles.size()-1),r,d2,u,w,a,c,b,e};
                            std::copy(hit,hit+14,event);
                        }
                        throw Stop{std::isfinite(x) ? (root?4:2) : 5};
                    }
                    xmin=std::min(xmin,x);
                    xmax=std::max(xmax,x);
                    margin=std::min(margin,gap);
                    speed=std::max(speed,u*u/h);
                    // t=F, g=2 F', gx=2 F''. The band remains linear.
                    const double t=root ? std::sqrt(gap) : 1+0.5*x, y=w-j*u;
                    const double g=root ? 1/t : 1, gx=root ? -0.5*g*g*g : 0;
                    const double p=r*d*g*y, pr=r*t*id*u-j*p;
                    const double wt=0.5*angle.weight*dz;
                    if constexpr(measure) {
                        const double r0=rest[l].q[0];
                        const double correction=d0*(r-r0)+r0*a0/d0*(a-a0);
                        const double bare=r*h*id;
                        energy[0]+=wt*(bare-r0*d0-correction);
                        energy[1]+=wt*(pr*u+p*w+r*d*t-bare);
                        continue;
                    }
                    // Differentiate momenta along known rates, holding velocities fixed.
                    const double b1=b-j*a, e1=e-j*c;
                    const double logd=(a*da+c*dc)*id2;
                    const double dj=(da*b+a*dbdt+dc*e+c*de)*id2-2*j*logd;
                    const double half_dx=b1*(dbdt-j*da)+e1*(de-j*dc);
                    const double dt=g*half_dx;
                    const double dp=p*(u*inv+logd)-r*d*g*dj*u+2*r*d*gx*half_dx*y;
                    const double dpr=u*id*(u*t+r*(dt-t*logd))-dj*p-j*dp;
                    const double Lb=-r*d*g*b1, Le=-r*d*g*e1;
                    const double La=-r*t*id*a-j*Lb, Lc=-r*t*id*c-j*Le;
                    const double Lr=-d*t-(Lc*c+Le*e)*inv;
                    const double vv=wt*r*(g*h*id-2*d*gx*y*y), rv=-j*vv;
                    const double rr=wt*r*id*(t*h*id2+g*y*y)+j*j*vv;
                    for(int m=0;m<K;m++) {
                        block.force[m]+=wt*((Lr-dpr)*f[m]+Lc*inv*df[m]);
                        block.force[K+m]+=wt*(-dp*f[K+m]+Le*inv*df[K+m]);
                        flux[m]+=0.5*angle.weight*La*f[m];
                        flux[K+m]+=0.5*angle.weight*Lb*f[K+m];
                        for(int k=0;k<K;k++) {
                            block.mass[K+m][k]+=rv*f[K+m]*f[k];
                            if(k<=m) {
                                block.mass[m][k]+=rr*f[m]*f[k];
                                block.mass[K+m][K+k]+=vv*f[K+m]*f[K+k];
                            }
                        }
                    }
                }
                // Cancel the first variation of the discrete rest area.
                block.force[0]+=dz*d0;
                flux[0]+=rest[l].q[0]*a0/d0;
            }
            for(int j=0;j<D;j++) {
                blocks[i].force[j]-=flux[j];
                blocks[i+1].force[j]+=flux[j];
            }
        }
    }

    template<bool measure>
    void band(const State& s,double* energy) {
        for(int i=n;i<2*n;i++) {
            for(int j=K;j<D;j++) {
                double b=(s[i+1].q[j]-s[i].q[j])/db;
                int m=2*(j-K)+1;
                for(int l=i;l<=i+1;l++) {
                    double r=rest[l].q[0],v=s[l].q[j],w=s[l].u[j];
                    if constexpr(measure) {
                        energy[1]+=0.25*db*(r*(w*w+b*b)+m*m*v*v/r);
                    } else {
                        blocks[l].mass[j][j]+=0.5*db*r;
                        blocks[l].force[j]-=0.5*db*m*m*v/r;
                        blocks[i].force[j]+=0.5*r*b;
                        blocks[i+1].force[j]-=0.5*r*b;
                    }
                }
            }
        }
    }

    double rhs(const State& s,State& out,double time,int rk=0) {
        clock=time; stage=rk;
        std::fill(blocks.begin(),blocks.end(),Block{});
        neck<false>(s,nullptr);
        band<false>(s,nullptr);
        double force=time*z<8*std::acos(-1.) ? drive*std::pow(std::sin(time*z/8),4)*std::cos(time*z):0;
        blocks[n].force[K]+=force;
        for(int i=0;i<=2*n;i++) {
            auto& a=blocks[i].mass;
            auto& b=blocks[i].force;
            out[i].q=s[i].u;
            auto& acc=out[i].u;
            acc.fill(0);
            if(i>n) {
                for(int j=K;j<D;j++) acc[j]=b[j]/a[j][j];
                continue;
            }
            int lo=i==n?K:0, hi=i==0&&fixed?K:D;
            // Cholesky on the free coordinates of this node.
            for(int j=lo;j<hi;j++) {
                for(int k=lo;k<=j;k++) {
                    double v=a[j][k];
                    for(int m=lo;m<k;m++) v-=a[j][m]*a[k][m];
                    if(k==j) {
                        if(!(v>0)) throw Stop{3};
                        a[j][j]=1/std::sqrt(v);
                    } else {
                        a[j][k]=v*a[k][k];
                        b[j]-=a[j][k]*b[k];
                    }
                }
                b[j]*=a[j][j];
            }
            for(int j=hi-1;j>=lo;j--) {
                for(int k=j+1;k<hi;k++) b[j]-=a[k][j]*acc[k];
                acc[j]=b[j]*a[j][j];
            }
        }
        return force*s[n].u[K];
    }

    void add(State& out,const State& s,const State& k,double dt) {
        for(int i=0;i<=2*n;i++) for(int j=0;j<D;j++) {
            out[i].q[j]=s[i].q[j]+dt*k[i].q[j];
            out[i].u[j]=s[i].u[j]+dt*k[i].u[j];
        }
    }

    double smallest(const Vec& q) {
        if constexpr(K==1) return q[0];
        double low=q[0]-std::abs(q[1]);
        if constexpr(K==3) {
            low+=q[2];
            if(q[2]>0 && std::abs(q[1])<4*q[2])
                low=q[0]-q[2]-q[1]*q[1]/(8*q[2]);
        }
        // For K=4,5 minimize a polynomial in x=cos(2 phi). Its derivative
        // is monotone between consecutive real roots of the second derivative.
        if constexpr(K>=4) {
            const double a=K==5?8*q[4]:0,b=4*q[3],c=2*q[2]-a;
            const double d=q[1]-3*q[3],e=q[0]-q[2]+a/8;
            auto value=[&](double x){return (((a*x+b)*x+c)*x+d)*x+e;};
            auto slope=[&](double x){return ((4*a*x+3*b)*x+2*c)*x+d;};
            low=std::min(value(-1),value(1));
            if(std::abs(d)>4*std::abs(a)+3*std::abs(b)+2*std::abs(c)) return low;
            double points[4]={-1,1};
            int count=2;
            auto add_root=[&](double x){if(-1<x && x<1) points[count++]=x;};
            double det=9*b*b-24*a*c;
            if(a==0) {
                if(b!=0) add_root(-c/(3*b));
            } else if(det>0) {
                double v=-3*b-std::copysign(std::sqrt(det),b);
                add_root(v/(12*a)); add_root(2*c/v);
            }
            for(int j=2;j<count;j++)
                for(int k=j;k>0 && points[k]<points[k-1];k--) std::swap(points[k],points[k-1]);
            for(int j=1;j<count;j++) {
                double x=points[j-1],y=points[j];
                if(slope(x)>=0 || slope(y)<=0) continue;
                for(int it=0;it<38;it++) {
                    const double mid=(x+y)/2;
                    if(slope(mid)>0) y=mid; else x=mid;
                }
                low=std::min(low,value((x+y)/2));
            }
        }
        return low;
    }

    int run(int count,int stride,bool reverse,double* rows,double* echo) {
        State s=rest,k=s,tmp=s,next=s,saved=s;
        const double dt=0.01/stride;
        const int steps=(count-1)*stride, checkpoint=200*stride;
        double work=0,error=0;
        int idx=0;
        for(int j=0; j<=steps+(reverse ? steps-checkpoint : 0);j++) {
            double t=j*dt;
            if(j<=steps && j%stride==0) {
                clock=t; stage=0;
                double energy[2]={};
                neck<true>(s,energy);
                band<true>(s,energy);
                error=std::max(error,std::abs(energy[0]+energy[1]-work));
                double low=rest[n].q[0], mean=low, location=1;
                for(int l=0;l<=n;l++) {
                    mean=std::min(mean,s[l].q[0]);
                    double m=smallest(s[l].q);
                    if(m<low) {low=m;location=double(l)/n;}
                }
                const auto& q=s[0].q;
                double data[]={t,low,mean,location,smallest(q),q[0],K>1?q[1]:0,K>2?q[2]:0,
                    s[n].q[K],K>1?s[n].q[K+1]:0,K>2?s[n].q[K+2]:0,
                    energy[0],energy[1],work,error,margin,std::sqrt(speed)};
                if(trace) {
                    // Relative axial roughness of scalar slopes, summed over harmonics.
                    double norm=0,jump=0;
                    for(int l=0;l<n;l++) for(int m=K;m<D;m++) {
                        double b=s[l+1].q[m]-s[l].q[m];
                        norm+=b*b;
                        if(l) {
                            double delta=b-(s[l].q[m]-s[l-1].q[m]);
                            jump+=delta*delta;
                        }
                    }
                    double *sample=trace+6*idx;
                    sample[0]=xmin;
                    sample[1]=xmax;
                    sample[2]=norm>0 ? 0.5*std::sqrt(jump/norm) : 0;
                    sample[3]=sample[4]=sample[5]=0;
                    neck<true,true>(s,sample+3);
                }
                std::copy(data,data+17,rows+17*idx++);
            }
            if(j==checkpoint && reverse) saved=s;
            if(j==steps) {
                if(!reverse) break;
                for(auto& x:s) for(auto& v:x.u) v=-v;
            }
            if(j>steps && j==2*steps-checkpoint) {
                for(int l=0;l<=2*n;l++) for(int m=0;m<D;m++)
                    *echo=std::max({*echo,std::abs(s[l].q[m]-saved[l].q[m]),std::abs(s[l].u[m]+saved[l].u[m])});
                break;
            }
            double power=rhs(s,k,t,1);
            add(next,s,k,dt/6);
            add(tmp,s,k,dt/2);
            power+=2*rhs(tmp,k,t+dt/2,2);
            add(next,next,k,dt/3);
            add(tmp,s,k,dt/2);
            power+=2*rhs(tmp,k,t+dt/2,3);
            add(next,next,k,dt/3);
            add(tmp,s,k,dt);
            power+=rhs(tmp,k,t+dt,4);
            add(s,next,k,dt/6);
            work+=dt*power/6;
        }
        return idx;
    }
};

template<int K>
int execute(int n,int fixed,int panels,double z,double drive,int count,int stride,
            int reverse,double* rows,double* echo,
            int root,double* event,double* trace) {
    Solver<K> model(n,fixed,panels,z,drive);
    model.root=root; model.event=event; model.trace=trace;
    if(trace) model.audit=model.grid(8*panels);
    return model.run(count,stride,reverse,rows,echo);
}
} // namespace

extern "C" int quadrupole(int modes,int n,int fixed,int panels,double z,double drive,
                          int count,int stride,int reverse,double* rows,double* echo,
                          int root,double* event,double* trace) {
    try {
        auto fn=modes==1?execute<1>:modes==2?execute<2>:modes==3?execute<3>:modes==4?execute<4>:execute<5>;
        return fn(n,fixed,panels,z,drive,count,stride,reverse,rows,echo,root,event,trace);
    } catch(const Stop& stop) {
        return -stop.code;
    }
}

// Test the projected equations independently of time stepping.
extern "C" int angular_acceleration(int n,int fixed,int panels,const double* data,double* out,int root) {
    Solver<2> model(n,fixed,panels,1.,0.);
    model.root=root;
    auto s=model.rest, ds=s;
    for(int i=0;i<=2*n;i++) for(int j=0;j<4;j++) {
        s[i].q[j]=data[8*i+j];
        s[i].u[j]=data[8*i+4+j];
    }
    try {
        model.rhs(s,ds,0.);
    } catch(const Stop& stop) {
        return -stop.code;
    }
    for(int i=0;i<=2*n;i++)
        std::copy(ds[i].u.begin(),ds[i].u.end(),out+4*i);
    return 0;
}

extern "C" double angular_minimum(const double* q) {
    Solver<5>::Vec a{};
    std::copy(q,q+5,a.begin());
    return Solver<5>(4,false,10,1.,0.).smallest(a);
}
