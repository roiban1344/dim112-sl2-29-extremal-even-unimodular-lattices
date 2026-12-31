/*
 * fiber_iv: the affine fiber search of involutive_order3_fibers.py in interval arithmetic, so that it cannot miss a
 * vector.  fiber_driver.py builds it, sends the queries and reads the answers.
 *
 * Problem.  For a fixed positive definite integral Gram G (n x n, G = V^T diag(D) V with V unit upper triangular) and
 * each query (limit, col, d, c) find all y in Z^n with
 *     q(y) = y G y^T + 2 y.col + d <= limit,       where   q(y) = 1 + sum_i D_i (y_i + sum_{j>i} V_ij y_j + c_i)^2;
 * c_i is the coefficient of the fixed last coordinate 1 in row i of the LDL decomposition of the (n+1) x (n+1) Gram
 * with last row (col, d); the caller checks 1 + sum_i D_i c_i^2 = d exactly.  The output lists each y as
 * "vector of norm q: y_0 ... y_{n-1} 1", and then the counts.
 *
 * Arithmetic.  The input gives intervals of doubles containing the exact rationals D_i, V_ij, c_i (computed in exact
 * arithmetic by the caller).  The whole search runs in the rounding mode FE_DOWNWARD, as the levels below the prefix
 * level of enumerate.c (wb2-minimum/enumeration/), whose function recf() this is, without the split of the
 * tree and without the +-y symmetry: a lower bound of a+b, a*b, a/b is the computed value, an upper bound is
 * -((-a)+(-b)), -((-a)*b), -((-a)/b); sqrt is rounded down and moved one double up.  A branch is cut only when the
 * lower end of its partial value of q - 1 exceeds limit - 1, every integer in the interval allowed by the upper end of
 * the remaining budget, enlarged by one on each side, is visited, and every leaf is tested in exact integer
 * arithmetic (128-bit).  Integer ranges: |G_ij|, |col_i|, |d| < 2^40 and the visited |y_i| < 2^20 are checked, so
 * the products and sums at a leaf stay below 2^127.
 *
 * Input (stdin): n; the n x n integers of G; n pairs "lo hi" for D; the pairs for V_ij, i < j, row by row.  Then
 * queries: limit; the n integers col and d; n pairs for c.  Output per query, ending with "done".
 *
 * Build: cc -O2 -std=c11 -fno-fast-math -ffp-contract=off -frounding-math -o fiber_iv fiber_iv.c -lm
 */
#include <fenv.h>
#pragma STDC FENV_ACCESS ON
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0
#error "the error analysis assumes FLT_EVAL_METHOD == 0"
#endif
#if DBL_MANT_DIG != 53
#error "the error analysis assumes IEEE binary64 doubles"
#endif

#define MAXN 64
#define MAXB 1024
typedef __int128 i128;
static int n;
static long long limit, R, G[MAXN][MAXN], col[MAXN], dconst;
static double Dlo[MAXN], Vlo[MAXN][MAXN], Vhi[MAXN][MAXN], clo[MAXN], chi[MAXN];
static long long y[MAXN];
static double pslo[MAXN][MAXN + 1], pshi[MAXN][MAXN + 1];
static int pbeg[MAXN];
static unsigned long long nodes, count[MAXB + 1];

static void die(const char *m) { fprintf(stderr, "error: %s\n", m); exit(2); }

static void leaf(void) {
    i128 q = dconst;
    for (int i = 0; i < n; i++) {
        if (!y[i]) continue;
        if (y[i] >= (1LL << 20) || y[i] <= -(1LL << 20)) die("coordinate out of range");
        i128 s = 2 * (i128)col[i];
        for (int j = 0; j < n; j++) s += (i128)G[i][j] * y[j];
        q += s * y[i];
    }
    if (q < 1 || q > limit) return;
    count[(int)q]++;
    printf("vector of norm %lld:", (long long)q);
    for (int i = 0; i < n; i++) printf(" %lld", y[i]);
    printf(" 1\n");
}

#define UPADD(a, b) (-((-(a)) + (-(b))))
static void recf(int i, double P) {
    nodes++;
    double slo = pslo[i][i + 1] + clo[i];
    double shi = UPADD(pshi[i][i + 1], chi[i]);
    double rem = -(P - (double)R);            /* upper bound of R - P */
    if (rem < 0) return;
    double qq = -((-rem) / Dlo[i]);           /* upper bound of rem / D_i */
    double r = nextafter(sqrt(qq), INFINITY); /* upper bound of sqrt(qq) */
    double fa = floor((-shi) + (-r)), fb = ceil(-(slo + (-r)));
    if (!(fa > -1e15 && fb < 1e15)) die("range");
    long long a = (long long)fa - 1, b = (long long)fb + 1;
    for (long long k = a; k <= b; k++) {
        double kd = (double)k;
        double tlo = kd + slo, thi = UPADD(kd, shi);
        double t2;
        if (tlo <= 0.0 && thi >= 0.0) t2 = 0.0;
        else { double m = (tlo > 0.0) ? tlo : -thi; t2 = m * m; }
        double Pn = P + Dlo[i] * t2;
        if (Pn > (double)R) continue;
        y[i] = k;
        if (i == 0) { leaf(); continue; }
        for (int j = pbeg[i]; j >= i; j--) {
            if (y[j] == 0) { pslo[i - 1][j] = pslo[i - 1][j + 1]; pshi[i - 1][j] = pshi[i - 1][j + 1]; continue; }
            double yd = (double)y[j];
            double l1 = Vlo[i - 1][j] * yd, l2 = Vhi[i - 1][j] * yd;
            double u1 = -((-Vlo[i - 1][j]) * yd), u2 = -((-Vhi[i - 1][j]) * yd);
            double plo = (l1 <= l2) ? l1 : l2, phi = (u1 >= u2) ? u1 : u2;
            pslo[i - 1][j] = pslo[i - 1][j + 1] + plo;
            pshi[i - 1][j] = UPADD(pshi[i - 1][j + 1], phi);
        }
        if (pbeg[i] > pbeg[i - 1]) pbeg[i - 1] = pbeg[i];
        pbeg[i] = i;
        recf(i - 1, Pn);
    }
    y[i] = 0;
    if (i > 0 && pbeg[i - 1] < i) pbeg[i - 1] = i;
}

static void rd_ll(long long *v) { if (scanf("%lld", v) != 1) die("read integer"); }
static void rd_pair(double *lo, double *hi) {
    if (scanf("%lf %lf", lo, hi) != 2 || !(*lo <= *hi) || !isfinite(*lo) || !isfinite(*hi)) die("read interval");
}

int main(void) {
    if (fegetround() != FE_TONEAREST) die("rounding mode");
    if (scanf("%d", &n) != 1 || n < 1 || n > MAXN) die("dimension");
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        rd_ll(&G[i][j]);
        if (G[i][j] >= (1LL << 40) || G[i][j] <= -(1LL << 40)) die("Gram entry");
    }
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) if (G[i][j] != G[j][i]) die("Gram not symmetric");
    for (int i = 0; i < n; i++) { double hi; rd_pair(&Dlo[i], &hi); if (!(Dlo[i] > 0)) die("D interval"); }
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) rd_pair(&Vlo[i][j], &Vhi[i][j]);
    int got;
    while ((got = scanf("%lld", &limit)) == 1) {
        if (limit < 1 || limit > MAXB) die("bound");
        for (int i = 0; i < n; i++) {
            rd_ll(&col[i]);
            if (col[i] >= (1LL << 40) || col[i] <= -(1LL << 40)) die("column entry");
        }
        rd_ll(&dconst);
        if (dconst < 1 || dconst >= (1LL << 40)) die("last diagonal entry");
        for (int i = 0; i < n; i++) rd_pair(&clo[i], &chi[i]);
        R = limit - 1;
        memset(y, 0, sizeof y);
        memset(count, 0, sizeof count);
        for (int i = 0; i < n; i++) { for (int j = 0; j <= n; j++) pslo[i][j] = pshi[i][j] = 0.0; pbeg[i] = n - 1; }
        nodes = 0;
        if (fesetround(FE_DOWNWARD)) die("fesetround");
        recf(n - 1, 0.0);
        if (fesetround(FE_TONEAREST)) die("fesetround");
        printf("nodes %llu leaves 0\n", nodes);
        for (int q = 1; q <= limit; q++)
            if (count[q]) printf("nonzero vectors of norm %d: %llu\n", q, 2 * count[q]);
        printf("untabulated vectors of norm >= %lld: 0\ndone\n", limit + 1);
        if (fflush(stdout) != 0) die("output");
    }
    if (got != EOF) die("input");
    return 0;
}
