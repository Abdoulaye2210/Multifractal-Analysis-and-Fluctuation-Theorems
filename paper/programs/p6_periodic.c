/* Part VI, Section 7.2: the root of Bowen's equation for the horseshoe from its periodic points, for comparison
   with the collocation method.  With a_n(t) = sum over the 2^n points x = T^n x of ((T^n)'x)^{-t}/(1 - 1/(T^n)'x),
   the determinant det(1 - z L_t) = 1 + d_1 z + d_2 z^2 + ... satisfies n d_n = -(a_1 d_{n-1} + ... + a_n d_0), and the root
   t_n of 1 + d_1(t) + ... + d_n(t) = 0 approximates t_u.  Quadruple precision.
   Compile: gcc -O2 -o p6_periodic p6_periodic.c -lquadmath -lm ;  Usage: ./p6_periodic nmax */
#include <quadmath.h>
#include <stdio.h>
#include <stdlib.h>
typedef __float128 Q;
static Q *mult[32];                                    /* logarithms of the multipliers g_w'(x_w), by length */

static void fill(int n) {
    mult[n] = malloc(sizeof(Q) << n);
    for (long c = 0; c < (1L << n); c++) {
        Q x = 0.5Q; int rounds = 130 / n + 2;
        for (int r = 0; r < rounds; r++) for (int j = 0; j < n; j++) x = ((c >> j) & 1) ? (2 + x) / 3 : x / 3 + x * x / 12;
        Q l = 0;
        for (int j = 0; j < n; j++) { if ((c >> j) & 1) { l -= logq((Q)3); x = (2 + x) / 3; } else { l += logq((Q)1 / 3 + x / 6); x = x / 3 + x * x / 12; } }
        mult[n][c] = l;
    }
}

static Q det(Q t, int n) {
    Q a[32], d[32]; d[0] = 1; Q s = 1;
    for (int k = 1; k <= n; k++) {
        a[k] = 0;
        for (long c = 0; c < (1L << k); c++) a[k] += expq(t * mult[k][c]) / (1 - expq(mult[k][c]));
        Q e = 0; for (int j = 1; j <= k; j++) e -= a[j] * d[k - j];
        d[k] = e / k; s += d[k];
    }
    return s;
}

int main(int c, char **v) {
    int nmax = atoi(v[1]); Q tu = strtoflt128("0.70379035220889502224331964", NULL);
    for (int n = 1; n <= nmax; n++) fill(n);
    for (int n = 2; n <= nmax; n++) {
        Q t0 = 0.69Q, t1 = 0.71Q, f0 = det(t0, n), f1 = det(t1, n);
        for (int i = 0; i < 30 && fabsq(t1 - t0) > 1e-31Q && f1 != f0; i++) { Q t2 = t1 - f1 * (t1 - t0) / (f1 - f0); t0 = t1; f0 = f1; t1 = t2; f1 = det(t1, n); }
        char s[64], e[64]; quadmath_snprintf(s, 64, "%.30Qf", t1); quadmath_snprintf(e, 64, "%.2Qe", fabsq(t1 - tu));
        printf("%d %s %s\n", n, s, e); fflush(stdout);
    }
    return 0;
}
