/* Overdamped Langevin dynamics of the symmetric-top frame model on a disk (square lattice).
   E = - sum_<ij> sum_a c_a f_a(i).f_a(j),  c = (lam/2, lam/2, 1 - lam/2)  ->  rho_n = 1 (rotations moving n = f_3), rho about n = lam.
   Rim (r > Rd - 1.5) fixed to Rz(phi): a 2 pi vortex about n.  Each step rotates every free frame about the space axis
   dt*tau + sqrt(2 T dt)*xi (tau = torque, xi isotropic Gaussian), which samples exp(-E/T) with the Haar measure.
   Output (binary doubles): core n_z (mean of n_z over r < rc) every 'every' steps.
   usage: langevin_frame out.bin L lam T dt nsteps every rc seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>

static uint64_t s[2];
static inline uint64_t nx(void) { uint64_t a = s[0], b = s[1], r = a + b; b ^= a; s[0] = ((a << 55) | (a >> 9)) ^ b ^ (b << 14); s[1] = (b << 36) | (b >> 28); return r; }
static inline double uni(void) { return ((nx() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static inline double gau(void) { return sqrt(-2.0 * log(uni())) * cos(6.283185307179586 * uni()); }

/* rotate the three column vectors of f (f[3*b + a] = component b of axis a) about axis w by |w| */
static void rot(double *f, const double *w) {
    double th = sqrt(w[0]*w[0] + w[1]*w[1] + w[2]*w[2]);
    if (th < 1e-300) return;
    double k[3] = {w[0]/th, w[1]/th, w[2]/th}, c = cos(th), sn = sin(th);
    for (int a = 0; a < 3; a++) {
        double v[3] = {f[a], f[3+a], f[6+a]}, kv = k[0]*v[0] + k[1]*v[1] + k[2]*v[2];
        double x[3] = {k[1]*v[2] - k[2]*v[1], k[2]*v[0] - k[0]*v[2], k[0]*v[1] - k[1]*v[0]};
        for (int b = 0; b < 3; b++) f[3*b + a] = v[b]*c + x[b]*sn + k[b]*kv*(1 - c);
    }
}

int main(int argc, char **argv) {
    if (argc < 10) return 1;
    int L = atoi(argv[2]); double lam = atof(argv[3]), T = atof(argv[4]), dt = atof(argv[5]), rc = atof(argv[8]);
    long nsteps = atol(argv[6]), every = atol(argv[7]); s[0] = 0x9E3779B97F4A7C15ULL ^ (uint64_t)atol(argv[9]); s[1] = 0xD1B54A32D192ED03ULL; for (int i = 0; i < 20; i++) nx();
    double c[3] = {lam/2, lam/2, 1 - lam/2}, Rd = (L - 1)/2.0 - 0.5, amp = sqrt(2*T*dt);
    long N = (long)L*L; double *f = malloc(9*N*sizeof(double)), *tq = malloc(3*N*sizeof(double));
    unsigned char *in = malloc(N), *fr = malloc(N), *core = malloc(N); long ncore = 0;
    for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) {
        long p = (long)i*L + j; double y = i - (L-1)/2.0, x = j - (L-1)/2.0, r = hypot(x, y), ph = atan2(y, x);
        in[p] = r <= Rd; fr[p] = in[p] && r <= Rd - 1.5; core[p] = r < rc; ncore += core[p];
        double *g = f + 9*p; for (int q = 0; q < 9; q++) g[q] = 0;
        g[0] = cos(ph); g[3] = sin(ph); g[1] = -sin(ph); g[4] = cos(ph); g[8] = 1;      /* columns: Rz(phi) e_x, Rz(phi) e_y, e_z */
    }
    FILE *o = fopen(argv[1], "wb"); static const int di[4] = {1, -1, 0, 0}, dj[4] = {0, 0, 1, -1};
    for (long t = 0; t <= nsteps; t++) {
        if (t % every == 0) { double m = 0; for (long p = 0; p < N; p++) if (core[p]) m += f[9*p + 8]; m /= ncore; fwrite(&m, 8, 1, o); }
        for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) {
            long p = (long)i*L + j; double *w = tq + 3*p; w[0] = w[1] = w[2] = 0; if (!fr[p]) continue;
            double *g = f + 9*p;
            for (int k = 0; k < 4; k++) { int a2 = i + di[k], b2 = j + dj[k]; long q = (long)a2*L + b2; if (!in[q]) continue; double *h = f + 9*q;
                for (int a = 0; a < 3; a++) { double u[3] = {g[a], g[3+a], g[6+a]}, v[3] = {h[a], h[3+a], h[6+a]};
                    w[0] += c[a]*(u[1]*v[2] - u[2]*v[1]); w[1] += c[a]*(u[2]*v[0] - u[0]*v[2]); w[2] += c[a]*(u[0]*v[1] - u[1]*v[0]); } }
        }
        for (long p = 0; p < N; p++) if (fr[p]) { double w[3]; for (int b = 0; b < 3; b++) w[b] = dt*tq[3*p + b] + amp*gau(); rot(f + 9*p, w); }
        if (t % 1000 == 0) for (long p = 0; p < N; p++) if (fr[p]) {      /* re-orthonormalise (Gram-Schmidt on columns) */
            double *g = f + 9*p, a0[3] = {g[0], g[3], g[6]}, a1[3] = {g[1], g[4], g[7]}, nn = sqrt(a0[0]*a0[0] + a0[1]*a0[1] + a0[2]*a0[2]);
            for (int b = 0; b < 3; b++) a0[b] /= nn; double d = a0[0]*a1[0] + a0[1]*a1[1] + a0[2]*a1[2];
            for (int b = 0; b < 3; b++) a1[b] -= d*a0[b]; nn = sqrt(a1[0]*a1[0] + a1[1]*a1[1] + a1[2]*a1[2]); for (int b = 0; b < 3; b++) a1[b] /= nn;
            double a2[3] = {a0[1]*a1[2] - a0[2]*a1[1], a0[2]*a1[0] - a0[0]*a1[2], a0[0]*a1[1] - a0[1]*a1[0]};
            for (int b = 0; b < 3; b++) { g[3*b] = a0[b]; g[3*b + 1] = a1[b]; g[3*b + 2] = a2[b]; }
        }
    }
    fclose(o); return 0;
}
