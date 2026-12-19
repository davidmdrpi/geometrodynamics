// Expansion in paired Fourier quadratures. Called only by history_shoot.py.
#include <cmath>
#include <complex>
using C = std::complex<double>;
C cis(double x) { return {cos(x), sin(x)}; }
extern "C" void run(int N, int m, int nh, int l, double *param, double *j,
                    double *wa, double *wb, double *w, double *g, C *x, C *q,
                    C *p, C *aux, double *out) {
  const double d = param[0], t0 = param[1], dt = param[2] / N, I = param[3],
               mg = param[4], O = param[5], k0 = param[6], k1 = param[7],
               k2 = param[8], u = param[9], v = param[10], gh = param[11],
               co = cos(O * dt), si = sin(O * dt);
  double qa = param[12] + d, qb = param[13], pa = param[14], pb = param[15];
  // The virtual offset is zero in the physical map. Its conjugate
  // momentum integrates the force on the bank's soft port alone.
  double kick = 0, offset = param[16];
  C A[600], B[600], z = aux[0], P = aux[1];
  double sn[600], cs[600];
  for (int i = 0; i < m; i++) {
    sn[i] = sin(fabs(j[i]) * dt);
    cs[i] = cos(j[i] * dt);
  }
  for (int it = 0; it <= N; it++) {
    double step = (it == 0 || it == N) ? dt / 2 : dt;
    C a[2] = {}, b[2] = {}, af[2] = {}, bf[2] = {};
    for (int r = 0; r < 2; r++) {
      int start = r ? nh : 0, end = r ? m : nh;
      double port = r ? qb + offset : qb;
      C ea = cis(j[start] * qa), eb = cis(j[start] * port),
        da = cis(r ? -qa : qa), db = cis(r ? -port : port);
      for (int i = start; i < end; i++) {
        A[i] = ea * wa[i];
        B[i] = eb * wb[i];
        ea *= da;
        eb *= db;
        C val = q[i] * A[i], valb = q[i] * B[i];
        a[r] += val;
        b[r] += valb;
        af[r] += val * j[i];
        bf[r] += valb * j[i];
      }
    }
    // Real displacement kicks commute. Apply the converter, hard and rim forces
    // together.
    C act[2] = {k0 * a[0] + k1 * a[1] + u * z, k1 * a[0] + k2 * a[1] + v * z};
    double amp[2] = {gh * x[0].real(), 0};
    for (int i = 1; i < l; i++)
      amp[1] += g[i] * x[i].real();
    for (int r = 0; r < 2; r++) {
      pa += 2 * step * I * imag(conj(act[r]) * af[r]);
      double impulse = 4 * step * I * amp[r] * bf[r].imag();
      pb += impulse;
      if (r)
        kick += impulse;
      for (int i = r ? nh : 0; i < (r ? m : nh); i++)
        p[i] -= 2 * step * (act[r] * conj(A[i]) + 2 * amp[r] * conj(B[i]));
    }
    P -= 2 * step * (u * a[0] + v * a[1]);
    for (int i = 0; i < l; i++)
      x[i] -= C(0, 2 * step * g[i] * b[i > 0].real());
    if (it == N)
      break;
    // Free drift including the bank proper time.
    double mass = mg;
    for (int i = 0; i < l; i++)
      mass += I * w[i] * norm(x[i]);
    double scale = 1 - cos(t0 + (it + .5) * dt), h = hypot(pb, scale * mass);
    qa += dt * pa / hypot(pa, scale);
    qb += dt * pb / h;
    double tau = dt * scale * scale * mass / h;
    for (int i = 0; i < l; i++)
      x[i] *= cis(-tau * w[i]);
    C zn = z * co + P * si;
    P = co * P - si * z;
    z = zn;
    for (int i = 0; i < m; i++) {
      C t = q[i] * cs[i] + p[i] * sn[i];
      p[i] = cs[i] * p[i] - sn[i] * q[i];
      q[i] = t;
    }
  }
  aux[0] = z;
  aux[1] = P;
  out[0] = qa - d;
  out[1] = qb;
  out[2] = pa;
  out[3] = pb;
  out[4] = kick;
}
