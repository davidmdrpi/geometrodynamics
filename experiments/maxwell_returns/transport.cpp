// Uniform periodic Klein-Gordon solver. The time polynomials are in
// s=(t-t0)/h. Only the four cut traces need dense output for the flux.
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
constexpr int M=12, P=24, cuts=4, fields=12;
constexpr double h=.001;

// The periodic halo makes the same centered formula valid at both poles.
void coefficient(int n, int j, const double* __restrict__ c,
                 const double* __restrict__ a, const double* __restrict__ q,
                 double* __restrict__ out) {
    const int stride=n+2*M;
    double denom=1./((j+1)*(j+2));
    for(int i=0;i<n;i++) {
        double acc=(c[0]-a[i])*q[i];
        #pragma GCC unroll 12
        for(int r=1;r<=M;r++) acc+=c[r]*(q[i-r]+q[i+r]);
        if(j>=1) acc-=a[i+n]*q[i-stride];
        if(j>=2) acc-=a[i+2*n]*q[i-2*stride];
        if(j>=3) acc-=a[i+3*n]*q[i-3*stride];
        out[i]=denom*acc;
    }
}

struct Trace {
    double u[P+1], dx[P+1];
    void evaluate(double s, double& val, double& vel, double& grad) const {
        val=u[P]; vel=0.; grad=dx[P];
        for(int j=P-1;j>=0;j--) {
            vel=vel*s+val;
            val=val*s+u[j];
            grad=grad*s+dx[j];
        }
        vel/=h;
    }
};
} // namespace

extern "C" void propagate(int n, int frames, int ng, double dx, const int* map,
        const double* medium, const double* init, const double* c,
        const double* interp, const double* weights, const double* half,
        double* record) {
    const int stride=n+2*M, width=n/4+1;
    std::vector<double> a(4*n), data(init,init+8*n), poly((P+1)*stride);
    double sums[2][fields]={};
    for(int t=0;t<=frames;t++) {
        // Cubic Hermite for V in each millisecond of conformal time.
        const double *v=medium+2*width*t;
        for(int i=0;i<n;i++) {
            int k=map[i];
            a[i]=h*h*v[k];
            if(t<frames) {
                double b=h*v[k+width], d=h*v[k+3*width], delta=v[k+2*width]-v[k];
                a[n+i]=h*h*b;
                a[2*n+i]=h*h*(3*delta-2*b-d);
                a[3*n+i]=h*h*(b+d-2*delta);
            }
        }
        for(int b=0;b<2;b++) {
            auto &s=sums[b];
            Trace tr[2][cuts];
            // Q = -Im(conj(u) u_t). Left half is x in [-2L,0].
            double charge=0., part=0., energy=0., work=0.;
            for(int i=0;i<n;i++) {
                double rho=data[(2*b+1)*n+i]*data[(2*b+4)*n+i]
                          -data[(2*b)*n+i]*data[(2*b+5)*n+i];
                charge+=rho; part+=half[i]*rho;
            }
            for(int d=0;d<2;d++) {
                double* u=data.data()+(2*b+d)*n;
                double* speed=u+4*n;
                auto q=[&](int j){return poly.data()+j*stride+M;};
                for(int i=0;i<n;i++) {q(0)[i]=u[i]; q(1)[i]=h*speed[i];}
                for(int j=0;j<(t==frames?1:P-1);j++) {
                    double *p=q(j);
                    std::copy(p+n-M,p+n,p-M);
                    std::copy(p,p+M,p+n);
                    coefficient(n,j,c,a.data(),p,q(j+2));
                }
                for(int i=0;i<n;i++)
                    energy+=speed[i]*speed[i]-2/(h*h)*u[i]*q(2)[i];
                if(t==frames) continue;
                for(int k=0;k<cuts;k++) {
                    const double* w=interp+k*(1+2*(2*M+1));
                    int mid=int(w[0]);
                    for(int j=0;j<=P;j++) {
                        double val=0., grad=0.;
                        for(int l=0;l<=2*M;l++) {
                            double x=q(j)[(mid+n+l-M)%n];
                            val+=w[1+l]*x;
                            grad+=w[2+2*M+l]*x;
                        }
                        tr[d][k].u[j]=val;
                        tr[d][k].dx[j]=grad;
                    }
                }
                // Endpoint and midpoint for Simpson integration of V_t |u|^2/2.
                // Evaluate points in small blocks for contiguous reads.
                for(int start=0;start<n;start+=64) {
                    double end[64]={}, rate[64]={}, mid[64]={};
                    for(int j=P;j>=0;j--) {
                        const double* p=q(j)+start;
                        for(int l=0;l<64;l++) {
                            end[l]+=p[l];
                            rate[l]+=j*p[l];
                            mid[l]=.5*mid[l]+p[l];
                        }
                    }
                    for(int l=0;l<64;l++) {
                        int i=start+l;
                        double z=a[n+i], y=a[2*n+i], w=a[3*n+i];
                        work+=z*u[i]*u[i]+(4*z+4*y+3*w)*mid[l]*mid[l]
                              +(z+2*y+3*w)*end[l]*end[l];
                        u[i]=end[l]; speed[i]=rate[l]/h;
                    }
                }
            }
            s[0]=dx*energy*.5;
            s[1]=dx*charge;
            s[2]=dx*part;
            std::copy(s,s+fields,record+(t*2+b)*fields);
            if(t==frames) continue;
            s[3]+=dx*work/(12*h*h);
            for(int k=0;k<cuts;k++) for(int g=0;g<ng;g++) {
                double r,rt,rx,i,it,ix;
                tr[0][k].evaluate(weights[2*g],r,rt,rx);
                tr[1][k].evaluate(weights[2*g],i,it,ix);
                double w=h*weights[2*g+1], p=rt*rx+it*ix;
                if(k<2) {
                    double out=k==0?p:-p;
                    s[4+k]+=w*std::max(0.,out);
                    s[6+k]+=w*std::max(0.,-out);
                }
                if(k==2) s[8]+=w*p;
                if(k!=1) s[k==0?9:k+8]+=w*(i*rx-r*ix);
            }
        }
    }
}
