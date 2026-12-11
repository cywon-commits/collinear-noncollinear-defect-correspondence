/* Overdamped relaxation of the three-coupling triangular Heisenberg model (A,B,C sublattices, J_AB=J_AC=1, J_BC=g) with a
   stabiliser acting on the collinear axis n = -S_A only: interfacial DMI on the A-A bonds (second neighbours, length sqrt3)
   and easy-axis anisotropy on the A spins,
     E = sum_<pq> J_pq S_p.S_q + Daa sum_<AA'> (z x d_hat).(S_A x S_A') - Kua sum_A (S_A^z)^2 .
   Per unit area (lattice constant 1) this is the n-sector DMI D = Daa and anisotropy K_u = Kua * 2/(3 sqrt3).
   usage: relax3d in.bin out.bin L g Daa Kua dt nsteps nsnap
   in.bin : L*L*3 doubles (spins), L*L bytes (inside mask), L*L bytes (free mask).  out.bin: snapshots every nsnap steps. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int argc, char **argv) {
    if (argc < 10) return 1;
    int L = atoi(argv[3]); double g = atof(argv[4]), Daa = atof(argv[5]), Kua = atof(argv[6]), dt = atof(argv[7]);
    long nsteps = atol(argv[8]), nsnap = atol(argv[9]), N = (long)L * L;
    double *S = malloc(3*N*sizeof(double)), *H = malloc(3*N*sizeof(double));
    unsigned char *in = malloc(N), *fr = malloc(N);
    FILE *f = fopen(argv[1], "rb");
    if (!f || fread(S, 8, 3*N, f) != (size_t)(3*N) || fread(in, 1, N, f) != (size_t)N || fread(fr, 1, N, f) != (size_t)N) return 2;
    fclose(f);
    static const int di[6] = {1, -1, 0, 0, 1, -1}, dj[6] = {0, 0, 1, -1, -1, 1};
    static const int ai[6] = {1, -1, 2, -2, 1, -1}, aj[6] = {1, -1, -1, 1, -2, 2};     /* A-A (same-sublattice) offsets */
    long *nb = malloc(6*N*sizeof(long)), *na = malloc(6*N*sizeof(long)); double *cp = malloc(6*N*sizeof(double)), va[6][2];
    for (int k = 0; k < 6; k++) { double dx = ai[k] + 0.5*aj[k], dy = 0.5*sqrt(3.0)*aj[k], l = sqrt(dx*dx + dy*dy);
        va[k][0] = -dy/l; va[k][1] = dx/l; }                                             /* v = z x d_hat */
    for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) {
        long p = (long)i*L + j; int sp = ((i - j) % 3 + 3) % 3;
        for (int k = 0; k < 6; k++) {
            int a = i + di[k], b = j + dj[k]; long q = -1; double c = 0;
            if (a >= 0 && a < L && b >= 0 && b < L) { q = (long)a*L + b; int sq = ((a - b) % 3 + 3) % 3;
                if (in[p] && in[q]) c = (sp == 0 || sq == 0) ? 1.0 : g; else q = -1; }
            nb[6*p + k] = q; cp[6*p + k] = c;
            a = i + ai[k]; b = j + aj[k]; q = -1;
            if (sp == 0 && a >= 0 && a < L && b >= 0 && b < L && in[p] && in[(long)a*L + b]) q = (long)a*L + b;
            na[6*p + k] = q;
        }
    }
    FILE *o = fopen(argv[2], "wb");
    for (long t = 0; t <= nsteps; t++) {
        if (t % nsnap == 0 || t == nsteps) fwrite(S, 8, 3*N, o);
        if (t == nsteps) break;
        for (long p = 0; p < N; p++) {
            double h[3] = {0, 0, 0};
            if (fr[p]) {
                for (int k = 0; k < 6; k++) { long q = nb[6*p + k]; if (q >= 0) { double c = cp[6*p + k];
                    h[0] -= c*S[3*q]; h[1] -= c*S[3*q+1]; h[2] -= c*S[3*q+2]; } }
                for (int k = 0; k < 6; k++) { long q = na[6*p + k]; if (q < 0) continue;      /* force -Daa (S_q x v) */
                    double *s = S + 3*q, vx = va[k][0], vy = va[k][1];
                    h[0] -= Daa*(-s[2]*vy); h[1] -= Daa*(s[2]*vx); h[2] -= Daa*(s[0]*vy - s[1]*vx); }
                if (na[6*p] >= 0 || na[6*p+1] >= 0 || na[6*p+2] >= 0 || na[6*p+3] >= 0 || na[6*p+4] >= 0 || na[6*p+5] >= 0) h[2] += 2*Kua*S[3*p+2];
            }
            H[3*p] = h[0]; H[3*p+1] = h[1]; H[3*p+2] = h[2];
        }
        for (long p = 0; p < N; p++) if (fr[p]) {
            double *s = S + 3*p, *h = H + 3*p, d = h[0]*s[0] + h[1]*s[1] + h[2]*s[2];
            double x = s[0] + dt*(h[0] - d*s[0]), y = s[1] + dt*(h[1] - d*s[1]), z = s[2] + dt*(h[2] - d*s[2]), q = 1.0/sqrt(x*x + y*y + z*z);
            s[0] = x*q; s[1] = y*q; s[2] = z*q;
        }
    }
    fclose(o); return 0;
}
