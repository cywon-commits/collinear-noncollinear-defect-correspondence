/* Overdamped relaxation of the effective theory with n and the canting field m both dynamic, and the skyrmion
   stabilised by an interfacial Dzyaloshinskii-Moriya term and easy-axis anisotropy acting on n (square lattice):
   E = (rho_n/2) sum_<ij> |n_i-n_j|^2 + D sum_<ij> (z x d_ij).(n_i x n_j) - Ku sum n_z^2
     + (K/2) sum_<ij> |m_i-m_j|^2 + Dm sum_<ij> (z x d_ij).(m_i x m_j) + sum [ r|m|^2 + u|m|^4 + (Lam/2)(n.m)^2 ],  |n| = 1.
   usage: relax_dmi in.bin out.bin L rho_n D Ku K r u Lam dt nsteps nsnap [Dm [H]]   (Dm = DMI acting on the canting field, default 0;
   H = uniform field along +z acting on n, energy -H sum n_z, default 0;  optional Mt kap: area constraint, adds (kap/2)(M - Mt)^2 with
   M = sum_inside (1 - n_z), i.e. an effective field H + kap (M - Mt); the final effective field is printed to stdout, which is
   -dE/dM of the remaining energy at the constrained M (used to measure restoring and canting pressures on any branch).)
   in.bin: L*L*3 doubles n, L*L*3 doubles m, L*L bytes inside, L*L bytes free_n, L*L bytes free_m.  out.bin: snapshots (n then m). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int argc, char **argv) {
    if (argc < 14) return 1;
    int L = atoi(argv[3]); double rn = atof(argv[4]), D = atof(argv[5]), Ku = atof(argv[6]), K = atof(argv[7]), r = atof(argv[8]), u = atof(argv[9]), Lam = atof(argv[10]), dt = atof(argv[11]);
    long nsteps = atol(argv[12]), nsnap = atol(argv[13]), N = (long)L * L;
    double Dm = argc > 14 ? atof(argv[14]) : 0.0, H0 = argc > 15 ? atof(argv[15]) : 0.0, Mt = argc > 17 ? atof(argv[16]) : 0.0, kap = argc > 17 ? atof(argv[17]) : 0.0, H = H0, M = 0;
    double *n = malloc(3*N*sizeof(double)), *m = malloc(3*N*sizeof(double)), *Fn = malloc(3*N*sizeof(double)), *Fm = malloc(3*N*sizeof(double));
    unsigned char *in = malloc(N), *fn = malloc(N), *fm = malloc(N);
    FILE *f = fopen(argv[1], "rb");
    if (!f || fread(n, 8, 3*N, f) != (size_t)(3*N) || fread(m, 8, 3*N, f) != (size_t)(3*N) || fread(in, 1, N, f) != (size_t)N || fread(fn, 1, N, f) != (size_t)N || fread(fm, 1, N, f) != (size_t)N) return 2;
    fclose(f);
    FILE *o = fopen(argv[2], "wb");
    static const int di[4] = {1, -1, 0, 0}, dj[4] = {0, 0, 1, -1};   /* axis 0 = y, axis 1 = x */
    for (long t = 0; t <= nsteps; t++) {
        if (t % nsnap == 0 || t == nsteps) { fwrite(n, 8, 3*N, o); fwrite(m, 8, 3*N, o); }
        if (kap > 0) { M = 0; for (long p = 0; p < N; p++) if (in[p]) M += 1 - n[3*p+2]; H = H0 + kap*(M - Mt); }
        if (t == nsteps) break;
        for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) {
            long p = (long)i*L + j; double a[3] = {0,0,0}, b[3] = {0,0,0};
            if (in[p]) {
                for (int k = 0; k < 4; k++) { int x = i + di[k], y = j + dj[k]; if (x < 0 || x >= L || y < 0 || y >= L) continue; long q = (long)x*L + y; if (!in[q]) continue;
                    for (int c = 0; c < 3; c++) { a[c] += rn*(n[3*q+c] - n[3*p+c]); b[c] += K*(m[3*q+c] - m[3*p+c]); }
                    double vx = -di[k], vy = dj[k], *s = n + 3*q;        /* v = z x d;  force = -D (n_q x v) */
                    a[0] -= D*(-s[2]*vy); a[1] -= D*(s[2]*vx); a[2] -= D*(s[0]*vy - s[1]*vx);
                    double *w = m + 3*q; b[0] -= Dm*(-w[2]*vy); b[1] -= Dm*(w[2]*vx); b[2] -= Dm*(w[0]*vy - w[1]*vx); }
                a[2] += 2*Ku*n[3*p+2] + H;
                double nm = n[3*p]*m[3*p] + n[3*p+1]*m[3*p+1] + n[3*p+2]*m[3*p+2], m2 = m[3*p]*m[3*p] + m[3*p+1]*m[3*p+1] + m[3*p+2]*m[3*p+2];
                for (int c = 0; c < 3; c++) { a[c] -= Lam*nm*m[3*p+c]; b[c] -= (2*r + 4*u*m2)*m[3*p+c] + Lam*nm*n[3*p+c]; }
            }
            for (int c = 0; c < 3; c++) { Fn[3*p+c] = a[c]; Fm[3*p+c] = b[c]; }
        }
        for (long p = 0; p < N; p++) {
            if (fn[p]) { double *s = n + 3*p, *h = Fn + 3*p, d = h[0]*s[0] + h[1]*s[1] + h[2]*s[2];
                double x = s[0] + dt*(h[0] - d*s[0]), y = s[1] + dt*(h[1] - d*s[1]), z = s[2] + dt*(h[2] - d*s[2]), q = 1.0/sqrt(x*x + y*y + z*z);
                s[0] = x*q; s[1] = y*q; s[2] = z*q; }
            if (fm[p]) for (int c = 0; c < 3; c++) m[3*p+c] += dt*Fm[3*p+c];
        }
    }
    printf("%.10g %.6f\n", H, M); fclose(o); return 0;
}
