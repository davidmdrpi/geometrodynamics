// Batched RK4 for the same mass-lumped Maxwell operator as finite_width.
// The innermost dimension packs real quadratures of independent pulses.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
constexpr double barrier = 128.0*129;
constexpr int fields = 9;  // input, left, right, work, E, return L/R, collar work/E

template<int B> using Row = std::array<double, B>;
template<int B> using Field = std::vector<Row<B>>;

struct Mesh {
    int n, m;
    const int *index, *ptr, *col;
    const double *mass, *k, *logf;
    // The two boundary rows of the stiffness on the collar alone.
    int left, right;
    const double *fraction, *ends;
};

template<int B, bool ring>
void integrate(Mesh g, int steps, int frames, const double *initial, const double *drive,
               double *record) {
    const int n = g.n;
    const double dt = .001/steps;
    Field<B> u(n), v(n), y(n), z(n), du(n), dv(n), accel(n);
    std::vector<double> V(g.m), dV(g.m);
    std::array<Row<B>, fields> budget{};
    if constexpr (ring) {
        for (int i=0;i<n;i++) for (int b=0;b<B;b++) {
            u[i][b] = initial[i*B+b];
            v[i][b] = initial[(n+i)*B+b];
        }
    }
    // Cubic Hermite interpolation of log F, then analytic time derivative.
    auto medium = [&](int frame, double s) {
        const double *f = g.logf + 2*g.m*frame;
        const double h = s*s*(3-2*s), d = 6000*s*(1-s);
        for (int j=0;j<g.m;j++) {
            double l = f[j], a = f[j+g.m], r = f[j+2*g.m], b = f[j+3*g.m];
            V[j] = barrier*std::exp(2*(l+h*(r-l)+.001*s*(s-1)*((s-1)*a+s*b)));
            dV[j] = 2*V[j]*(d*(r-l)+(3*s*s-4*s+1)*a+(3*s*s-2*s)*b);
        }
    };
    auto stiffness = [&](const Field<B>& q) {
        for (int i=0;i<n;i++) {
            Row<B> a{};
            for (int j=g.ptr[i];j<g.ptr[i+1];j++) {
                const Row<B>& other = q[g.col[j]];
                for (int b=0;b<B;b++) a[b] += g.k[j]*other[b];
            }
            accel[i] = a;
        }
    };
    auto surface = [&](int e, int b, const Field<B>& q) {
        double sum = 0;
        for (int j=0;j<9;j++)
            sum += g.ends[9*e+j]*q[e ? g.right-j : g.left+j][b];
        return sum;
    };
    auto sample = [&](int t) {
        stiffness(u);
        budget[4].fill(0);
        budget[8].fill(0);
        for (int i=0;i<n;i++) for (int b=0;b<B;b++) {
            double x = u[i][b], speed = v[i][b];
            double term = g.mass[i]*(speed*speed+V[g.index[i]]*x*x);
            budget[4][b] += .5*(term+x*accel[i][b]);
            if constexpr (ring) {
                if (i>=g.left && i<=g.right) {
                    double k = (i==g.left || i==g.right) ? surface(i==g.right,b,u) : accel[i][b];
                    budget[8][b] += .5*(g.fraction[i]*term+x*k);
                }
            }
        }
        for (int j=0;j<fields;j++) for (int b=0;b<B;b++)
            record[(t*fields+j)*B+b] = budget[j][b];
    };
    medium(0,0);
    sample(0);
    for (int t=0;t<frames;t++) {
        for (int sub=0;sub<steps;sub++) {
            for (int stage=0;stage<4;stage++) {
                int half = (stage==3 ? 2 : stage!=0);
                if (stage==1 || stage==3) medium(t,(sub+.5*half)/steps);
                const double weight = dt*(stage==1 || stage==2 ? 2 : 1)/6;
                const double advance = stage==2 ? dt : .5*dt;
                const auto& q = stage==0 ? u : y;
                const auto& p = stage==0 ? v : z;
                stiffness(q);
                if constexpr (ring) {
                    // Weak force on the collar from its complement. At a shared
                    // node the full acceleration cancels the potential term.
                    for (int e=0;e<2;e++) {
                        int i = e ? g.right : g.left;
                        for (int b=0;b<B;b+=2) {
                            double power = 0;
                            for (int j=b;j<b+2;j++)
                                power += p[i][j]*(g.fraction[i]*accel[i][j]-surface(e,j,q));
                            budget[1+e][b] += weight*std::max(0.,power);
                            budget[5+e][b] += weight*std::max(0.,-power);
                        }
                    }
                } else {
                    const double *a = drive+((t*steps+sub)*2+half)*B;
                    for (int b=0;b<B;b++) {
                        double l=p[0][b], r=p[n-1][b]-a[b];
                        accel[0][b] += l;
                        accel[n-1][b] += r-a[b];
                        budget[0][b] += weight*a[b]*a[b];
                        budget[1][b] += weight*l*l;
                        budget[2][b] += weight*r*r;
                    }
                }
                for (int i=0;i<n;i++) {
                    const double inv = 1/g.mass[i], h=V[g.index[i]];
                    const double w = .5*weight*g.mass[i]*dV[g.index[i]];
                    for (int b=0;b<B;b++) {
                        double x=q[i][b], speed=p[i][b];
                        double acc = -inv*accel[i][b]-h*x;
                        budget[3][b] += w*x*x;
                        if constexpr (ring) budget[7][b] += g.fraction[i]*w*x*x;
                        if (!stage) {
                            du[i][b] = weight*speed;
                            dv[i][b] = weight*acc;
                        } else {
                            du[i][b] += weight*speed;
                            dv[i][b] += weight*acc;
                        }
                        if (stage<3) {
                            y[i][b] = u[i][b]+advance*speed;
                            z[i][b] = v[i][b]+advance*acc;
                        } else {
                            u[i][b] += du[i][b];
                            v[i][b] += dv[i][b];
                        }
                    }
                }
            }
        }
        sample(t+1);
    }
}
} // namespace

extern "C" void replay(int n,int m,int steps,int frames,int left,int right,
                       const int* ix,const int* ptr,const int* col,const double* mass,
                       const double* k,const double* logf,const double* fraction,
                       const double* ends,const double* initial,const double* drive,double* out) {
    Mesh mesh{n,m,ix,ptr,col,mass,k,logf,left,right,fraction,ends};
    if (left<0) integrate<56,false>(mesh,steps,frames,initial,drive,out);
    else integrate<4,true>(mesh,steps,frames,initial,drive,out);
}
