/*
 * Enumeration of all lattice vectors of norm <= R that cannot miss a vector
 * (Fincke-Pohst / Schnorr-Euchner in interval arithmetic).
 *
 * Input (stdin), written by lib/enumerate.py (enumerator_input; used by v1_min_L.py and short_vectors):
 *   n R                         dimension, radius (an integer)
 *   G (n lines of n integers)   the Gram matrix of the (reduced) basis
 *   n lines "lo hi"             intervals containing D_i, where G = V^T diag(D) V
 *                               (only lo is used by the enumeration; hi is read for the sanity check lo <= hi)
 *   n(n-1)/2 lines "lo hi"      intervals containing V_ij (i < j), row by row
 * The endpoints are written in hexadecimal floating-point notation (Python's float.hex), which
 * scanf("%lf") reads exactly (C99), so no decimal rounding happens between Python and C.
 *
 * The norm of x is <x, x> = sum_i D_i (x_i + sum_{j>i} V_ij x_j)^2.  Coordinates are fixed
 * from i = n-1 down to 0; at level i the partial norm P_i = sum_{k>=i} D_k (...)^2 must stay
 * <= R.  Every quantity is kept as an interval [lo, hi] that is guaranteed to contain the
 * true real value, and a branch is cut only when the LOWER end of the partial norm exceeds R.
 * Hence no vector of true norm <= R is ever cut.
 *
 * Outward rounding: after each floating-point operation (round-to-nearest, relative error
 * at most 2^-53, absolute error at most 2^-1075 for subnormals) the result is widened by
 *     dn(a) = a - |a| 2^-51 - 2^-1060,   up(a) = a + |a| 2^-51 + 2^-1060,
 * which more than covers the rounding error, so the true value stays inside.
 *
 * The analysis assumes IEEE binary64 doubles, round-to-nearest and no excess precision
 * (FLT_EVAL_METHOD == 0, as on x86-64 with SSE2 and on arm64); the compilation stops otherwise,
 * and main() checks the rounding mode at run time.
 *
 * At a leaf (all coordinates fixed) the norm x G x^T is computed exactly with 128-bit
 * integers, so the reported vectors and counts are exact.
 *
 * Only one of +-x is enumerated (when all higher coordinates are 0, x_i >= 0); the output
 * counts are doubled to count both signs.
 *
 * Output (stdout): the vectors found (one of each +-pair; at most the number given as the first
 * command-line argument, default 5) as "vector of norm q: x_0 ... x_{n-1}", then "nodes N leaves M",
 * one line per norm "nonzero vectors of norm q: count" (q < 4096), the line
 * "untabulated vectors of norm >= 4096: count" (vectors of norm <= R that do not fit the table;
 * the callers require 0), and "done".
 *
 * Compile:  gcc -O2 -std=c11 -fno-fast-math -ffp-contract=off -o enum_interval enum_interval.c -lm
 * (-fno-fast-math and -ffp-contract=off keep every operation a separately rounded IEEE operation,
 *  as the error analysis above assumes.)
 */
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0
#error "the error analysis assumes FLT_EVAL_METHOD == 0 (double operations evaluated in double precision)"
#endif
#if DBL_MANT_DIG != 53
#error "the error analysis assumes IEEE binary64 doubles"
#endif

#define MAXN 64
static int n;
static long long R;
static long long G[MAXN][MAXN];
static double Dlo[MAXN], Dhi[MAXN];
static double Vlo[MAXN][MAXN], Vhi[MAXN][MAXN];
static long long x[MAXN];
/* ps[i][j] = interval containing sum_{l>=j} V_il x_l (the centre sums of row i).
 */
static double pslo[MAXN][MAXN + 1], pshi[MAXN][MAXN + 1];
/* pbeg[i]: highest coordinate whose change has not yet been propagated into the centre sums
 * of row i-1 (lazy update, as center_partsum_begin in fplll).
 */
static int pbeg[MAXN];
/* zero_above[i]: all coordinates x_j with j >= i are 0. */
static int zero_above[MAXN + 1];
static unsigned long long nodes = 0, leaves = 0;
#define QMAX 4096
static unsigned long long found[QMAX];
static unsigned long long untabulated = 0; /* leaves of norm <= R outside 0 .. QMAX-1 */
static long long printed = 0, maxprint = 5;

static inline double dn(double a) { return a - fabs(a) * 0x1p-51 - 0x1p-1060; }
static inline double up(double a) { return a + fabs(a) * 0x1p-51 + 0x1p-1060; }

/* A leaf: compute the norm exactly and record it. */
static void leaf(void) {
    leaves++;
    int allzero = 1;
    for (int i = 0; i < n; i++)
        if (x[i]) { allzero = 0; break; }
    if (allzero) return;
    __int128 q = 0;
    for (int i = 0; i < n; i++) {
        if (!x[i]) continue;
        __int128 s = 0;
        for (int j = 0; j < n; j++) s += (__int128)G[i][j] * x[j];
        q += s * x[i];
    }
    if (q <= (__int128)R) {
        if (q >= 0 && q < QMAX) found[(int)q]++;
        else untabulated++;
        if (printed < maxprint) {
            printed++;
            printf("vector of norm %lld:", (long long)q);
            for (int i = 0; i < n; i++) printf(" %lld", x[i]);
            printf("\n");
        }
    }
}

/* Level i: all coordinates above i are fixed and their partial norm is >= P (P is a lower bound).
 */
static void rec(int i, double P) {
    nodes++;
    if ((nodes & ((1ULL << 28) - 1)) == 0) {
        fprintf(stderr, "progress: %llu nodes, top coordinates", nodes);
        for (int j = n - 1; j >= n - 4 && j >= 0; j--) fprintf(stderr, " %lld", x[j]);
        fprintf(stderr, "\n");
        fflush(stderr);
    }
    /* centre c_i = -sum_{j>i} V_ij x_j lies in [-shi, -slo]. */
    double slo = pslo[i][i + 1], shi = pshi[i][i + 1];
    /* Remaining budget R - P (upper bound) and the radius sqrt(budget / D_i) (upper bound).
     */
    double rem = up((double)R - P);
    if (rem < 0) return;
    double r = up(sqrt(up(rem / Dlo[i])));
    /* All admissible x_i lie in [a, b]; one extra integer on each side for safety.
     */
    long long a = (long long)floor(dn(-shi - r)) - 1;
    long long b = (long long)ceil(up(-slo + r)) + 1;
    if (zero_above[i + 1] && a < 0) a = 0; /* one of +-x only */
    for (long long k = a; k <= b; k++) {
        /* t = x_i + sum_{j>i} V_ij x_j in [tlo, thi]; lower bound of t^2. */
        double tlo = dn((double)k + slo), thi = up((double)k + shi);
        double t2;
        if (tlo <= 0.0 && thi >= 0.0)
            t2 = 0.0;
        else {
            double m = (tlo > 0.0) ? tlo : -thi;
            t2 = dn(m * m);
        }
        /* Lower bound of the new partial norm; cut only if it exceeds R.
         */
        double Pn = dn(P + dn(Dlo[i] * t2));
        if (Pn > (double)R) continue;
        x[i] = k;
        if (i == 0) {
            leaf();
            continue;
        }
        zero_above[i] = zero_above[i + 1] && (k == 0);
        /* Update the centre sums of row i-1 for the coordinates pbeg[i] .. i that changed.
         */
        for (int j = pbeg[i]; j >= i; j--) {
            if (x[j] == 0) {
                pslo[i - 1][j] = pslo[i - 1][j + 1];
                pshi[i - 1][j] = pshi[i - 1][j + 1];
                continue;
            }
            double u1 = Vlo[i - 1][j] * (double)x[j], u2 = Vhi[i - 1][j] * (double)x[j];
            double plo = (u1 <= u2) ? u1 : u2, phi = (u1 <= u2) ? u2 : u1;
            pslo[i - 1][j] = dn(pslo[i - 1][j + 1] + dn(plo));
            pshi[i - 1][j] = up(pshi[i - 1][j + 1] + up(phi));
        }
        if (pbeg[i] > pbeg[i - 1]) pbeg[i - 1] = pbeg[i];
        pbeg[i] = i;
        rec(i - 1, Pn);
    }
    x[i] = 0;
    /* x_i was reset to 0; row i-2 (governed by pbeg[i-1]) must later be updated from coordinate i.
     * (Row i-1 is always updated from coordinate i, see the loop above.)
     */
    if (i > 0 && pbeg[i - 1] < i) pbeg[i - 1] = i;
}

int main(int argc, char **argv) {
    if (fegetround() != FE_TONEAREST) {
        fprintf(stderr, "the rounding mode is not round-to-nearest\n");
        return 1;
    }
    if (argc > 1) maxprint = atoll(argv[1]);
    if (scanf("%d %lld", &n, &R) != 2 || n < 1 || n > MAXN) {
        fprintf(stderr, "bad header\n");
        return 1;
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (scanf("%lld", &G[i][j]) != 1) return 1;
    for (int i = 0; i < n; i++)
        if (scanf("%lf %lf", &Dlo[i], &Dhi[i]) != 2) return 1;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            if (scanf("%lf %lf", &Vlo[i][j], &Vhi[i][j]) != 2) return 1;
    for (int i = 0; i < n; i++)
        if (!(Dlo[i] > 0) || !(Dlo[i] <= Dhi[i])) {
            fprintf(stderr, "bad interval for D_%d\n", i);
            return 1;
        }
    memset(x, 0, sizeof x);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= n; j++) { pslo[i][j] = 0.0; pshi[i][j] = 0.0; }
        pbeg[i] = n - 1;
    }
    zero_above[n] = 1;
    rec(n - 1, 0.0);
    printf("nodes %llu leaves %llu\n", nodes, leaves);
    for (int q = 0; q < QMAX; q++)
        if (found[q]) printf("nonzero vectors of norm %d: %llu\n", q, 2 * found[q]);
    printf("untabulated vectors of norm >= %d: %llu\n", QMAX, 2 * untabulated);
    printf("done\n");
    return 0;
}
