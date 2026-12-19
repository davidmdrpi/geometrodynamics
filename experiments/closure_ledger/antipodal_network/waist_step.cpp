// Axisymmetric material surface and one winding-one scalar quadrature.
// Differentiate the same endpoint-quadrature Lagrangian for both fields.
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
struct Node { double r, v, u, w; }; // radius, scalar, and their time derivatives
struct Block { double rr, rv, vv, fr, fv; };
using State = std::vector<Node>;
struct Stop { int reason; };

struct Model {
    int n;
    bool fixed, frozen;
    double dz, db, z, drive;
    State rest;
    std::vector<Block> blocks;
    double min_margin = 1, max_speed = 0;

    Model(int n, bool fixed, bool frozen, double z, double drive)
        : n(n), fixed(fixed), frozen(frozen), z(z), drive(drive),
          rest(2*n+1), blocks(2*n+1) {
        const double a = std::pow(std::sin(1.), 2);
        dz = a * std::atanh(std::cos(1.)) / n;
        db = (std::acos(0.) - 1.) / n;
        for (int i=0; i<=n; ++i) rest[i].r = a*std::cosh(i*dz/a);
        for (int i=1; i<=n; ++i) rest[n+i].r = std::sin(1.+i*db);
    }

    // When energy is non-null, accumulate energies instead of assembling the equations.
    void neck(const State& s, double* energy) {
        for (int i=0; i<n; ++i) {
            const double a = (s[i+1].r-s[i].r)/dz, b = (s[i+1].v-s[i].v)/dz;
            const double da = (s[i+1].u-s[i].u)/dz, dbdt = (s[i+1].w-s[i].w)/dz;
            const double a0 = (rest[i+1].r-rest[i].r)/dz;
            const double d0 = std::sqrt(1+a0*a0);
            double flux_r=0, flux_v=0;
            for (int j=i; j<=i+1; ++j) {
                const auto [r,v,u,w] = s[j];
                const double d2=1+a*a-u*u;
                if (!(r>0 && d2>0)) throw Stop{1};
                const double d=std::sqrt(d2), k=a*w-u*b;
                const double h=w*w-b*b+k*k, c=2*r+v*v/(2*r);
                const double g=c+r*h/(2*d2);
                const double margin=1-std::abs(r*h/(2*d2*c));
                if (!(margin>0)) throw Stop{2};
                min_margin=std::min(min_margin,margin);
                max_speed=std::max(max_speed,std::abs(u)/std::sqrt(1+a*a));
                if (energy) {
                    const double r0=rest[j].r;
                    const double correction=2*d0*(r-r0)+2*r0*a0/d0*(a-a0);
                    const double membrane=2*r*(1+a*a)/d;
                    const double pr=(u*g-r*k*b)/d, pv=r*(w+a*k)/d;
                    const double total=u*pr+w*pv+c*d-r*h/(2*d);
                    energy[0]+=0.5*dz*(membrane-2*r0*d0-correction);
                    energy[1]+=0.5*dz*(total-membrane);
                    continue;
                }
                // Momentum derivatives along the known rates of r, v, a, b.
                // The two unknown accelerations multiply the velocity Hessian.
                const double dk=da*w-u*dbdt, dh=2*(k*dk-b*dbdt);
                const double dc=(2-v*v/(2*r*r))*u+v*w/r;
                const double rate=a*da/d2;
                const double dg=dc+(u*h+r*dh-2*r*h*rate)/(2*d2);
                const double dpr=(u*dg-u*k*b-r*(dk*b+k*dbdt)-rate*(u*g-r*k*b))/d;
                const double dpv=((u-r*rate)*(w+a*k)+r*(da*k+a*dk))/d;
                auto& row=blocks[j];
                const double wt=0.5*dz/d;
                row.rr+=wt*(g+r*b*b+(u*u*(g+r*h/d2)-2*r*u*k*b)/d2);
                row.rv+=wt*r*(u*(w+a*k)/d2-a*b);
                row.vv+=wt*r*(1+a*a);
                // Subtract the residual of the sampled static catenoid.
                row.fr+=0.5*dz*(-(2-v*v/(2*r*r))*d+h/(2*d)+2*d0-dpr);
                row.fv+=0.5*dz*(-v*d/r-dpv);
                flux_r+=0.5*((r*k*w-a*g)/d+2*rest[j].r*a0/d0);
                flux_v-=0.5*r*(b+k*u)/d;
            }
            blocks[i].fr-=flux_r;
            blocks[i+1].fr+=flux_r;
            blocks[i].fv-=flux_v;
            blocks[i+1].fv+=flux_v;
        }
    }

    void band(const State& s, double* energy) {
        for (int i=n; i<2*n; ++i) {
            const double b=(s[i+1].v-s[i].v)/db;
            for (int j=i; j<=i+1; ++j) {
                const auto [r,v,u,w]=s[j];
                if (energy) {
                    energy[1]+=0.25*db*(r*(w*w+b*b)+v*v/r);
                } else {
                    blocks[j].vv+=0.5*db*r;
                    blocks[j].fv-=0.5*db*v/r;
                    blocks[i].fv+=0.5*r*b;
                    blocks[i+1].fv-=0.5*r*b;
                }
            }
        }
    }

    double rhs(const State& s, State& out, double t) {
        std::fill(blocks.begin(),blocks.end(),Block{});
        neck(s,nullptr);
        band(s,nullptr);
        const double f=(t>=0 && t*z<8*std::acos(-1.)) ?
            drive*std::pow(std::sin(t*z/8),4)*std::cos(t*z) : 0.;
        blocks[n].fv+=f;
        for (int i=0; i<=2*n; ++i) {
            const auto& [rr,rv,vv,fr,fv]=blocks[i];
            double du=0, dw=0;
            if (i>=n || frozen) {
                if (!(fixed && i==0)) dw=fv/vv;
            } else if (fixed && i==0) {
                du=fr/rr;
            } else {
                const double det=rr*vv-rv*rv;
                if (!(det>0)) throw Stop{3};
                du=(fr*vv-fv*rv)/det;
                dw=(fv*rr-fr*rv)/det;
            }
            out[i]={s[i].u,s[i].w,du,dw};
        }
        return f*s[n].w;
    }
};

void add(State& result, const State& base, const State& delta, double scale) {
    for (size_t i=0; i<base.size(); ++i) {
        const auto x=base[i], y=delta[i];
        result[i]={x.r+scale*y.r,x.v+scale*y.v,x.u+scale*y.u,x.w+scale*y.w};
    }
}
} // namespace

// Each row holds t, radius at waist, minimum radius, rim scalar, energies
// (material excess and scalar), work, worst energy error, minimum margin,
// maximum normal speed, and smallest radius anywhere so far.
extern "C" int evolve_waist(int n, int fixed, int frozen, double z, double drive,
                            double dt, int steps, int stride, int reverse,
                            double* rows, double* snapshots, double* echo) {
    Model model(n,fixed,frozen,z,drive);
    State s=model.rest, temp=s, k=s, next=s, saved=s;
    double work=0, error=0, minimum=s[0].r;
    int sample=0;
    const int save_at=static_cast<int>(std::round(2./dt));
    try {
        for (int j=0; j<=steps+(reverse ? steps-save_at : 0); ++j) {
            const double t=j*dt;
            if (j<=steps) {
                double radius=s[0].r;
                for(int i=1;i<=n;++i) radius=std::min(radius,s[i].r);
                minimum=std::min(minimum,radius);
                if (j%stride==0) {
                    double energy[2]={};
                    model.neck(s,energy);
                    model.band(s,energy);
                    error=std::max(error,std::abs(energy[0]+energy[1]-work));
                    const double row[]={t,s[0].r,radius,s[n].v,energy[0],energy[1],
                                        work,error,model.min_margin,model.max_speed,minimum};
                    std::copy(row,row+11,rows+11*sample);
                    if(snapshots) for(int i=0;i<=n;++i) snapshots[sample*(n+1)+i]=s[i].r;
                    ++sample;
                }
                if (j==save_at && reverse) saved=s;
                if (j==steps) {
                    if (!reverse) break;
                    for(auto& x:s) {x.u=-x.u;x.w=-x.w;}
                }
            }
            if (j>steps && j==2*steps-save_at) {
                for (size_t i=0; i<s.size(); ++i) {
                    const auto x=s[i], y=saved[i];
                    *echo=std::max({*echo,std::abs(x.r-y.r),std::abs(x.v-y.v),
                                    std::abs(x.u+y.u),std::abs(x.w+y.w)});
                }
                break;
            }
            double power=model.rhs(s,k,t);
            add(next,s,k,dt/6);
            add(temp,s,k,dt/2);
            power+=2*model.rhs(temp,k,t+dt/2);
            add(next,next,k,dt/3);
            add(temp,s,k,dt/2);
            power+=2*model.rhs(temp,k,t+dt/2);
            add(next,next,k,dt/3);
            add(temp,s,k,dt);
            power+=model.rhs(temp,k,t+dt);
            add(s,next,k,dt/6);
            work+=dt*power/6;
        }
    } catch (const Stop& stop) {
        return -stop.reason;
    }
    return sample;
}

// Small-state interface for an independent variation of the discrete action.
extern "C" int waist_acceleration(int n, int fixed, const double* data, double* acc) {
    Model model(n,fixed,false,1.,0.);
    State s=model.rest, out=s;
    for (int i=0; i<=2*n; ++i) {
        const double* x=data+4*i;
        s[i]={x[0],x[1],x[2],x[3]};
    }
    try {
        model.rhs(s,out,0.);
    } catch (const Stop& stop) {
        return -stop.reason;
    }
    for (int i=0; i<=2*n; ++i) {
        acc[2*i]=out[i].u;
        acc[2*i+1]=out[i].w;
    }
    return 0;
}
