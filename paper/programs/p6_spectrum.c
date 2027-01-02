/* Part VI, Section 7.3: pressure p(tau) and Lyapunov spectrum of the horseshoe, in quadruple precision (33 digits).
   Collocation at N Chebyshev points; the largest eigenvalue by inverse iteration; -p'(tau) by a difference quotient.
   Compile: gcc -O2 -o p6_spectrum p6_spectrum.c -lquadmath -lm
   Usage:   ./p6_spectrum N tau1 tau2 ...     prints  tau  p  a  h(a)  D(a)  min(v)  */
#include <quadmath.h>
#include <stdio.h>
#include <stdlib.h>
typedef __float128 Q;
static int N;
static Q *x, *w, *R1, *R2, *lw;

static void row(Q y, Q *r) {
    Q s = 0;
    for (int k = 0; k < N; k++) if (y == x[k]) { for (int i = 0; i < N; i++) r[i] = (i == k); return; }
    for (int k = 0; k < N; k++) { r[k] = w[k] / (y - x[k]); s += r[k]; }
    for (int k = 0; k < N; k++) r[k] /= s;
}

static void solve(Q *M, Q *b) {                       /* Gaussian elimination with partial pivoting */
    for (int c = 0; c < N; c++) {
        int p = c;
        for (int i = c + 1; i < N; i++) if (fabsq(M[i * N + c]) > fabsq(M[p * N + c])) p = i;
        if (p != c) { for (int j = c; j < N; j++) { Q t = M[c * N + j]; M[c * N + j] = M[p * N + j]; M[p * N + j] = t; } Q t = b[c]; b[c] = b[p]; b[p] = t; }
        for (int i = c + 1; i < N; i++) {
            Q f = M[i * N + c] / M[c * N + c];
            if (f == 0) continue;
            for (int j = c; j < N; j++) M[i * N + j] -= f * M[c * N + j];
            b[i] -= f * b[c];
        }
    }
    for (int i = N - 1; i >= 0; i--) { for (int j = i + 1; j < N; j++) b[i] -= M[i * N + j] * b[j]; b[i] /= M[i * N + i]; }
}

static Q pressure(Q t, Q *vmin) {
    Q *A = malloc(sizeof(Q) * N * N), *M = malloc(sizeof(Q) * N * N), *v = malloc(sizeof(Q) * N), *u = malloc(sizeof(Q) * N);
    Q w2 = expq(-t * logq((Q)3)), lam = 0, old = 0;
    for (int i = 0; i < N; i++) { Q w1 = expq(t * lw[i]); for (int k = 0; k < N; k++) A[i * N + k] = w1 * R1[i * N + k] + w2 * R2[i * N + k]; }
    for (int i = 0; i < N; i++) v[i] = 1;
    for (int it = 0; it < 60; it++) { Q m = 0; for (int i = 0; i < N; i++) { u[i] = 0; for (int k = 0; k < N; k++) u[i] += A[i * N + k] * v[k]; if (fabsq(u[i]) > m) m = fabsq(u[i]); } for (int i = 0; i < N; i++) v[i] = u[i] / m; }
    /* upper bound of the spectral radius of the positive operator: square root of max (A^2 v)/v */
    Q top = 0;
    for (int i = 0; i < N; i++) { u[i] = 0; for (int k = 0; k < N; k++) u[i] += A[i * N + k] * v[k]; }
    for (int i = 0; i < N; i++) { Q s = 0; for (int k = 0; k < N; k++) s += A[i * N + k] * u[k]; if (v[i] > 0 && s / v[i] > top) top = s / v[i]; }
    Q sh = sqrtq(top) * (1 + 1e-3Q);
    for (int it = 0; it < 40; it++) {
        for (int i = 0; i < N * N; i++) M[i] = A[i];
        for (int i = 0; i < N; i++) M[i * N + i] -= sh;
        solve(M, v);
        int q = 0; for (int i = 0; i < N; i++) if (fabsq(v[i]) > fabsq(v[q])) q = i;
        Q m = v[q]; for (int i = 0; i < N; i++) v[i] /= m;
        Q s = 0; for (int k = 0; k < N; k++) s += A[q * N + k] * v[k];
        lam = s / v[q];
        if (it > 1 && fabsq(lam - old) < fabsq(lam) * 1e-31Q) break;
        old = lam; sh = lam * (1 + (it < 3 ? 1e-6Q : 1e-14Q));
    }
    *vmin = v[0]; for (int i = 0; i < N; i++) if (v[i] < *vmin) *vmin = v[i];
    free(A); free(M); free(v); free(u);
    return logq(lam);
}

int main(int c, char **a) {
    N = atoi(a[1]);
    x = malloc(sizeof(Q) * N); w = malloc(sizeof(Q) * N); lw = malloc(sizeof(Q) * N); R1 = malloc(sizeof(Q) * N * N); R2 = malloc(sizeof(Q) * N * N);
    for (int j = 0; j < N; j++) { Q th = (2 * j + 1) * M_PIq / (2 * N); x[j] = (1 + cosq(th)) / 2; w[j] = (j % 2 ? -1 : 1) * sinq(th); }
    for (int j = 0; j < N; j++) { row(x[j] / 3 + x[j] * x[j] / 12, R1 + j * N); row((2 + x[j]) / 3, R2 + j * N); lw[j] = logq((Q)1 / 3 + x[j] / 6); }
    Q h = 1e-9Q;
    for (int i = 2; i < c; i++) {
        Q t = strtoflt128(a[i], NULL), m0, m1, m2, p0 = pressure(t, &m0), pm = pressure(t - h, &m1), pp = pressure(t + h, &m2);
        Q al = (pm - pp) / (2 * h), H = p0 + t * al; char s[6][64];
        quadmath_snprintf(s[0], 64, "%.6Qf", t); quadmath_snprintf(s[1], 64, "%.16Qf", p0); quadmath_snprintf(s[2], 64, "%.14Qf", al);
        quadmath_snprintf(s[3], 64, "%.12Qf", H); quadmath_snprintf(s[4], 64, "%.12Qf", H / al); quadmath_snprintf(s[5], 64, "%.2Qe", m0);
        printf("%s %s %s %s %s %s\n", s[0], s[1], s[2], s[3], s[4], s[5]);
    }
    return 0;
}
