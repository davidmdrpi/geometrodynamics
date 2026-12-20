// Included inside Neck<K>. Augment the nodal solve with one logarithm
// per incident half-element. The two one-sided slopes need not coincide.
static constexpr int extraColumns=10;
using Extended=std::array<double,D+2>;
using System=std::array<Extended,D+2>;
std::vector<Angle> layerRule, layerAudit;
std::vector<Vec> layerDiff, auditDiff;
std::vector<Extended> seeds;
std::vector<bool> seeded;
double promotion=0.06, cut=0, lowestLog=0, residualLog=0;
int calls=0;
double* extra=nullptr;

bool layered(int i) const {
    return !layerRule.empty() && (base<<level[i])==limit;
}

static Angle angleAt(double phi,double weight) {
    Angle a{};
    a.wt=weight;
    for(int j=0;j<D;j++) {
        int m=2*(j%K)+(j>=K);
        a.f[j]=std::cos(m*phi);
        a.df[j]=-m*std::sin(m*phi);
    }
    return a;
}

// The Python driver supplies Gauss nodes and weights on [0,1]. Use
// logarithmic panels near zero, ordinary panels on the rest of the quadrant.
void makeRule(std::vector<Angle>& rule,int order,const double* table,int refine) {
    const double halfpi=std::acos(0.);
    const double scale=2/halfpi;
    auto& diff=refine==1 ? layerDiff : auditDiff;
    auto append=[&](double phi,double wt) {
        rule.push_back(angleAt(phi,wt));
        Vec d;
        for(int j=0;j<D;j++) {
            double half=std::sin((2*(j%K)+(j>=K))*phi/2);
            d[j]=-2*half*half;
        }
        diff.push_back(d);
    };
    append(0,cut*scale);
    append(cut,0); // curvature probe
    const double join=0.16;
    int count=int(std::ceil(std::log(join/cut)))*refine;
    double dt=std::log(join/cut)/count;
    for(int i=0;i<count;i++) for(int j=0;j<order;j++) {
        double phi=cut*std::exp((i+table[2*j])*dt);
        append(phi,phi*dt*table[2*j+1]*scale);
    }
    count=16*refine;
    dt=(halfpi-join)/count;
    for(int i=0;i<count;i++) for(int j=0;j<order;j++)
        append(join+(i+table[2*j])*dt,dt*table[2*j+1]*scale);
}

void configure(int order,const double* table,double width) {
    cut=width;
    seeded.resize(n+1);
    seeds.resize(n+1);
    makeRule(layerRule,order,table,1);
    makeRule(layerAudit,order,table,2);
}

void prepareLayer(const State& s,int i,const std::vector<Angle>& rule) {
    lo=i==n ? K : 0;
    hi=i==0 && fixed ? K : D;
    samples.clear();
    for(int l=std::max(0,i-1);l<=std::min(i,n-1);l++) {
        Vec grad;
        for(int j=0;j<D;j++) grad[j]=(s[l+1].q[j]-s[l].q[j])/dz;
        for(const auto& angle:rule)
            samples.push_back({&angle,point(s[i].q,grad,angle),l,0,0,0});
    }
}

// Average of 1/sqrt(q + b x^2) for x in [0,1], and its partial
// derivative with respect to b. Keep the small positive q independent.
static double kernel(double q,double b,double& db) {
    double x=b/q;
    if(std::abs(x)<1e-4) {
        db=(-1./6+x*(3./20-15.*x/112))/(q*std::sqrt(q));
        return (1+x*(-1./6+x*(3./40-5.*x/112)))/std::sqrt(q);
    }
    double h=x>0 ? std::asinh(std::sqrt(x))/std::sqrt(b)
                 : std::asin(std::sqrt(-x))/std::sqrt(-b);
    db=(1/std::sqrt(q+b)-h)/(2*b);
    return h;
}

// Use the signed residual p_model - p_target. The extra equations
// enforce exp(ell) = Q(0)/det. In all inverse square roots subtract
// Q(0) first and add back det*exp(ell) to preserve the narrow layer.
double layerResidual(const State& s,int i,const Extended& x,int count,
                     Extended& res,System* jac,double& energy) {
    Vec v{};
    energy=0;
    for(int j=lo;j<hi;j++) {
        v[j]=x[j];
        res[j]=mass[i]*x[j]-s[i].p[j];
        if(jac) (*jac)[j][j]=mass[i];
        energy+=x[j]*(s[i].p[j]-0.5*mass[i]*x[j]);
    }
    int side=0;
    for(int start=0;start<int(samples.size());start+=count,side++) {
        auto& axis=samples[start];
        const int col=hi+side;
        const auto& g=axis.g;
        double u=dot(v,axis.angle->f,0),w=dot(v,axis.angle->f,K);
        const double ell=x[col];
        if(!(ell>=-640 && ell<1)) return HUGE_VAL;
        double q=g.det*std::exp(ell),raw=radicand(g,u,w);
        res[col]=dz*(raw-q)/g.det;
        Vec first{};
        for(int j=lo;j<hi;j++) first[j]=j<K ? g.B*u-g.C*w : g.A*w-g.C*u;
        if(jac) {
            (*jac)[col][col]=-dz*q/g.det;
            for(int j=lo;j<hi;j++) (*jac)[col][j]=-2*dz*first[j]/g.det;
        }
        // Compute small differences without ever forming cos(m phi)-1
        // by subtraction. Q=(A-U^2)(B-W^2)-(C-UW)^2.
        const auto& diffF=count==int(layerRule.size()) ? layerDiff : auditDiff;
        Vec grad;
        int l=axis.element;
        for(int j=0;j<D;j++) grad[j]=(s[l+1].q[j]-s[l].q[j])/dz;
        auto delta=[&](int k,const Point& a,double uk,double wk) {
            const auto& d=diffF[k];
            double da=dot(grad,d,0),db=dot(grad,d,K),du=dot(v,d,0),dw=dot(v,d,K);
            double dx=da*(a.a+g.a)+a.c*a.c-du*(uk+u);
            double dy=db*(a.b+g.b)+a.e*a.e-dw*(wk+w);
            double dc=da*a.b+g.a*db+a.c*a.e-du*wk-u*dw;
            return dx*(g.B-w*w)+(a.A-uk*uk)*dy-dc*(a.C-uk*wk+g.C-u*w);
        };
        auto& edge=samples[start+1];
        double ue=dot(v,edge.angle->f,0),we=dot(v,edge.angle->f,K);
        double b=delta(1,edge.g,ue,we);
        if(!(q+b>0)) return HUGE_VAL;
        for(int k=0;k<count;k++) {
            auto& t=samples[start+k];
            const auto& a=t.g;
            const auto& f=t.angle->f;
            t.u=dot(v,f,0); t.w=dot(v,f,K);
            double Q=delta(k,a,t.u,t.w)+q;
            if(!(Q>0)) return HUGE_VAL;
            double db=0;
            double inv=k==0 ? kernel(q,b,db) : 1/std::sqrt(Q);
            // The first sample represents the entire quadratic core.
            // Reuse its averaged inverse root for momentum and stress.
            // The regular sqrt(Q) terms use the reciprocal approximation.
            t.Q=k==0 ? 1/(inv*inv) : Q;
            if(k==1) continue;
            const double weight=0.5*dz*t.angle->wt*a.r;
            const double h=weight*inv;
            energy+=weight/inv;
            Vec moment{},diff{};
            for(int j=lo;j<hi;j++) {
                moment[j]=f[j]*(j<K ? a.B*t.u-a.C*t.w : a.A*t.w-a.C*t.u);
                res[j]+=h*moment[j];
                if(jac) {
                    if(k==0) {
                        double m=edge.angle->f[j]*(j<K ? edge.g.B*ue-edge.g.C*we
                                                        : edge.g.A*we-edge.g.C*ue);
                        diff[j]=-2*weight*db*(m-first[j]);
                    } else diff[j]=h*(moment[j]-first[j])/Q;
                }
            }
            if(jac) {
                double logRate=k==0 ? -0.5*weight/std::sqrt(q+b) : -0.5*h*q/Q;
                for(int j=lo;j<hi;j++) {
                    (*jac)[j][col]+=moment[j]*logRate;
                    for(int l=lo;l<hi;l++) {
                        double m=j<K ? (l<K ? a.B : -a.C) : (l<K ? -a.C : a.A);
                        (*jac)[j][l]+=h*m*f[j]*f[l]+moment[j]*diff[l];
                    }
                }
            }
        }
    }
    double norm=0;
    for(int j=lo;j<hi+side;j++) {
        if(!std::isfinite(res[j])) return HUGE_VAL;
        norm=std::max(norm,std::abs(res[j])/dz);
    }
    return norm;
}

bool correct(const State& s,int i,Extended& x,double& energy) {
    const int count=int(layerRule.size()),end=hi+int(samples.size())/count;
    for(int it=0;it<24;it++) {
        Extended b{};
        System J{};
        double norm=layerResidual(s,i,x,count,b,&J,energy);
        if(!std::isfinite(norm)) return false;
        if(norm<2e-9 && std::abs(b[hi])<2e-13*dz && std::abs(b[end-1])<2e-13*dz) {
            residualLog=std::max(residualLog,norm);
            for(int j=hi;j<end;j++) lowestLog=std::min(lowestLog,x[j]);
            return true;
        }
        for(int j=lo;j<end;j++) {
            int pivot=j;
            for(int l=j+1;l<end;l++) if(std::abs(J[l][j])>std::abs(J[pivot][j])) pivot=l;
            if(!(std::abs(J[pivot][j])>1e-18*dz)) return false;
            std::swap(J[j],J[pivot]); std::swap(b[j],b[pivot]);
            for(int l=j+1;l<end;l++) {
                double a=J[l][j]/J[j][j];
                b[l]-=a*b[j];
                for(int k=j+1;k<end;k++) J[l][k]-=a*J[j][k];
            }
        }
        for(int j=end-1;j>=lo;j--) {
            for(int k=j+1;k<end;k++) b[j]-=J[j][k]*b[k];
            b[j]/=J[j][j];
        }
        bool accepted=false;
        for(double alpha=1;alpha>=1./4096;alpha*=0.5) {
            Extended trial=x,r{};
            for(int j=lo;j<end;j++) trial[j]-=alpha*b[j];
            if(layerResidual(s,i,trial,count,r,nullptr,energy)<norm) {
                x=trial; accepted=true; break;
            }
        }
        if(!accepted) { failedGap=norm; return false; }
    }
    return false;
}

double solveLayer(const State& s,int i,Vec& v) {
    Extended x=seeds[i];
    double energy=0;
    bool ok=false;
    if(seeded[i]) {
        prepareLayer(s,i,layerRule);
        ok=correct(s,i,x,energy);
    }
    if(!ok) {
        solve(s,i,v); // predictor only. Never use its forces or accept on failure.
        prepareLayer(s,i,layerRule);
        for(int j=0;j<D;j++) x[j]=v[j];
        int side=0;
        for(size_t start=0;start<samples.size();start+=layerRule.size()) {
            const auto& t=samples[start];
            double u=dot(v,t.angle->f,0),w=dot(v,t.angle->f,K);
            x[hi+side++]=std::log(radicand(t.g,u,w)/t.g.det);
        }
        ok=correct(s,i,x,energy);
    }
    if(!ok) throw Stop{6};
    seeded[i]=true; seeds[i]=x; calls++;
    for(int j=lo;j<hi;j++) v[j]=x[j];
    return energy;
}

double reconstruct(const State& s,int i,Vec& v) {
    return layered(i) ? solveLayer(s,i,v) : solve(s,i,v);
}

// Evaluate the same state on a second composite rule. Restore the
// original samples for the force assembly after the audit.
void checkLayer(const State& s,int i,Metrics& obs) {
    std::vector<Sample> saved;
    saved.swap(samples);
    prepareLayer(s,i,layerAudit);
    Extended res{};
    double energy;
    double norm=layerResidual(s,i,seeds[i],int(layerAudit.size()),res,nullptr,energy);
    if(!std::isfinite(norm)) throw Stop{7};
    obs.auditResidual=std::max(obs.auditResidual,norm);
    for(const auto& t:samples) {
        double excess=0.5*dz*t.angle->wt*t.g.r*(t.g.det/std::sqrt(t.Q)-std::sqrt(t.g.A));
        obs.dense+=excess;
        obs.dense8+=excess*std::clamp(double(n)/8-t.element,0.,1.);
    }
    samples.swap(saved);
}
