/* Overdamped relaxation of the three-coupling triangular Heisenberg model (A,B,C sublattices, J_AB=J_AC=1, J_BC=g).
   usage: relax3c in.bin out.bin L g dt nsteps nsnap
   in.bin : L*L*3 doubles (spins), then L*L bytes (inside mask), then L*L bytes (free mask)
   out.bin: snapshots of L*L*3 doubles every nsnap steps (including step 0 and the final state) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int argc, char **argv) {
    if (argc < 8) return 1;
    int L = atoi(argv[3]); double g = atof(argv[4]), dt = atof(argv[5]); long nsteps = atol(argv[6]), nsnap = atol(argv[7]);
    long N = (long)L * L;
    double *S = malloc(3 * N * sizeof(double)), *H = malloc(3 * N * sizeof(double));
    unsigned char *in = malloc(N), *fr = malloc(N);
    FILE *f = fopen(argv[1], "rb");
    if (!f || fread(S, sizeof(double), 3 * N, f) != (size_t)(3 * N) || fread(in, 1, N, f) != (size_t)N || fread(fr, 1, N, f) != (size_t)N) return 2;
    fclose(f);
    static const int di[6] = {1, -1, 0, 0, 1, -1}, dj[6] = {0, 0, 1, -1, -1, 1};
    /* neighbour table and couplings */
    long *nb = malloc(6 * N * sizeof(long)); double *cp = malloc(6 * N * sizeof(double));
    for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) {
        long p = (long)i * L + j; int sp = ((i - j) % 3 + 3) % 3;
        for (int k = 0; k < 6; k++) {
            int a = i + di[k], b = j + dj[k]; long q = -1; double c = 0;
            if (a >= 0 && a < L && b >= 0 && b < L) { q = (long)a * L + b; int sq = ((a - b) % 3 + 3) % 3;
                if (in[p] && in[q]) c = (sp == 0 || sq == 0) ? 1.0 : g; else q = -1; }
            nb[6 * p + k] = q; cp[6 * p + k] = c;
        }
    }
    FILE *o = fopen(argv[2], "wb");
    for (long t = 0; t <= nsteps; t++) {
        if (t % nsnap == 0 || t == nsteps) fwrite(S, sizeof(double), 3 * N, o);
        if (t == nsteps) break;
        for (long p = 0; p < N; p++) {
            double hx = 0, hy = 0, hz = 0;
            if (fr[p]) for (int k = 0; k < 6; k++) { long q = nb[6 * p + k]; if (q >= 0) { double c = cp[6 * p + k];
                hx -= c * S[3 * q]; hy -= c * S[3 * q + 1]; hz -= c * S[3 * q + 2]; } }
            H[3 * p] = hx; H[3 * p + 1] = hy; H[3 * p + 2] = hz;
        }
        for (long p = 0; p < N; p++) if (fr[p]) {
            double *s = S + 3 * p, *h = H + 3 * p, d = h[0] * s[0] + h[1] * s[1] + h[2] * s[2];
            double x = s[0] + dt * (h[0] - d * s[0]), y = s[1] + dt * (h[1] - d * s[1]), z = s[2] + dt * (h[2] - d * s[2]);
            double n = 1.0 / sqrt(x * x + y * y + z * z); s[0] = x * n; s[1] = y * n; s[2] = z * n;
        }
    }
    fclose(o); return 0;
}
