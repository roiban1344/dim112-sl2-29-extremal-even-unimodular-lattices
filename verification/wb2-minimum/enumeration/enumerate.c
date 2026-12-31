/*
 * Enumeration in interval arithmetic that cannot miss a vector (the method of the enumerator of L112.01), extended by
 * a centre and by a split of the search tree.  Every quantity is an interval that contains the true real value, a
 * branch is cut only when the LOWER end of its partial norm exceeds R, and every leaf is tested exactly.
 *
 * Norm.  For z = y + tau (y integer, tau a fixed rational centre; tau = 0 in modes T and N)
 *     F(z) = sum_i D_i (z_i + sum_{j>i} V_ij z_j)^2 = sum_i D_i (y_i + sum_{j>i} V_ij y_j + c_i)^2,
 * where G = V^T diag(D) V (V unit upper triangular) and c_i = tau_i + sum_{j>i} V_ij tau_j.  The input gives
 * intervals of doubles containing the exact rationals D_i, V_ij, c_i (computed by prepare.py in exact arithmetic).
 *
 * Outward rounding.  After each IEEE binary64 operation (round to nearest) the result a is widened to
 * [a - |a| 2^-51 - 2^-1060, a + |a| 2^-51 + 2^-1060], which contains the exact result on the computed operands.
 * At level i every integer y_i in the interval allowed by the upper bound of the remaining budget, enlarged by one
 * on each side, is visited.  Requires FLT_EVAL_METHOD == 0 and round to nearest (checked).
 *
 * Modes (input file: see prepare.py)
 *   T <in> <out.bin> <K> <j> <J>   all y != 0 with y G y^T <= R, one of +-y (the highest non-zero coordinate is
 *                                   positive); writes uint64 (code << 8 | norm), code = sum_c ((yP)_c mod 29) 29^c.
 *                                   Only prefixes (accepted nodes of level n-K, numbered in DFS order) with
 *                                   number = j mod J are descended.
 *   N <in> <K> <j> <J>              reports every y != 0 with y G y^T <= R (one of +-y) and counts them.
 *   C <in> <targets> <out.txt>      for each target "key r2 c_0lo c_0hi ... t_0 ... t_{n-1}": is there y with
 *                                   b(t + y NN) <= r2?  One line "key r2 hit nodes" (hit = b of the first x, or -1).
 * Every run ends with a line "done ..." on stdout; a run without it is incomplete.
 *
 * Directed rounding below the prefix level.  At the levels below n-K (all levels in mode C) the program runs in the
 * rounding mode FE_DOWNWARD: a lower bound of a+b, a*b, a/b is the computed a+b, a*b, a/b, and an upper bound is
 * -((-a)+(-b)), -((-a)*b), -((-a)/b); sqrt is rounded down and then moved one double up.  Each bound is then exact
 * IEEE directed rounding of one operation, so no widening is needed.  The levels n-1 .. n-K (the prefixes) run in
 * round-to-nearest with the widening above, as in version 1, so that the numbering of the prefixes, and hence the
 * split of the tree, is the same as in version 1.
 *
 * Build: gcc -O2 -std=c11 -fno-fast-math -ffp-contract=off -frounding-math -o enumerate enumerate.c -lm
 */
#include <fenv.h>
#pragma STDC FENV_ACCESS ON
#include <float.h>
#include <math.h>
#include <stdint.h>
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
typedef __int128 i128;
static int n, mode;
static long long R;
static long long G[MAXN][MAXN], P8[MAXN][8], NN[MAXN][MAXN], bB[MAXN][MAXN], tt[MAXN];
static double Dlo[MAXN], Vlo[MAXN][MAXN], Vhi[MAXN][MAXN], clo[MAXN], chi[MAXN];
static long long y[MAXN];
static double pslo[MAXN][MAXN + 1], pshi[MAXN][MAXN + 1];
static int pbeg[MAXN], zero_above[MAXN + 1];
static unsigned long long nodes, leaves, found, prefixes;
static int K = 0, Jw = 1, jw = 0, halve = 1, stop_first = 0;
static long long hit;
static FILE *out;

static inline double dn(double a) { return a - fabs(a) * 0x1p-51 - 0x1p-1060; }
static inline double up(double a) { return a + fabs(a) * 0x1p-51 + 0x1p-1060; }
static void die(const char *m) { fprintf(stderr, "error: %s\n", m); exit(2); }

static void leaf(void) {
    leaves++;
    i128 q = 0;
    if (mode == 'C') {
        long long x[MAXN];
        for (int k = 0; k < n; k++) {
            i128 s = tt[k];
            for (int i = 0; i < n; i++) s += (i128)y[i] * NN[i][k];
            if (s > ((i128)1 << 40) || s < -((i128)1 << 40)) die("coordinate out of range");
            x[k] = (long long)s;
        }
        for (int i = 0; i < n; i++) {
            if (!x[i]) continue;
            i128 s = 0;
            for (int j = 0; j < n; j++) s += (i128)bB[i][j] * x[j];
            q += s * x[i];
        }
    } else {
        int allzero = 1;
        for (int i = 0; i < n; i++) if (y[i]) { allzero = 0; break; }
        if (allzero) return;
        for (int i = 0; i < n; i++) {
            if (!y[i]) continue;
            i128 s = 0;
            for (int j = 0; j < n; j++) s += (i128)G[i][j] * y[j];
            q += s * y[i];
        }
    }
    if (q > (i128)R) return;
    found++;
    if (mode == 'T') {
        uint64_t code = 0, pw = 1;
        for (int c = 0; c < 8; c++) {
            long long s = 0;
            for (int i = 0; i < n; i++) s += y[i] * P8[i][c];
            s %= 29; if (s < 0) s += 29;
            code += (uint64_t)s * pw; pw *= 29;
        }
        uint64_t rec = code << 8 | (uint64_t)q;
        if (q < 0 || q > 255) die("norm out of range");
        fwrite(&rec, 8, 1, out);
    } else if (mode == 'N') {
        printf("vector of norm %lld:", (long long)q);
        for (int i = 0; i < n; i++) printf(" %lld", y[i]);
        printf("\n");
    } else {
        if (hit < 0) hit = (long long)q;
    }
}

/* Levels below the prefixes, in FE_DOWNWARD (see the header).  Same tree as rec(). */
#define UPADD(a, b) (-((-(a)) + (-(b))))
static void recf(int i, double P) {
    nodes++;
    if (stop_first && hit >= 0) return;
    double slo = pslo[i][i + 1] + clo[i];
    double shi = UPADD(pshi[i][i + 1], chi[i]);
    double rem = -(P - (double)R);            /* upper bound of R - P */
    if (rem < 0) return;
    double q = -((-rem) / Dlo[i]);            /* upper bound of rem / D_i */
    double r = nextafter(sqrt(q), INFINITY);  /* upper bound of sqrt(q) */
    long long a = (long long)floor((-shi) + (-r)) - 1;
    long long b = (long long)ceil(-(slo + (-r))) + 1;
    if (halve && zero_above[i + 1] && a < 0) a = 0;
    for (long long k = a; k <= b; k++) {
        double kd = (double)k;
        double tlo = kd + slo, thi = UPADD(kd, shi);
        double t2;
        if (tlo <= 0.0 && thi >= 0.0) t2 = 0.0;
        else { double m = (tlo > 0.0) ? tlo : -thi; t2 = m * m; }
        double Pn = P + Dlo[i] * t2;
        if (Pn > (double)R) continue;
        y[i] = k;
        if (i == 0) {
            leaf();
            if (stop_first && hit >= 0) { y[i] = 0; return; }
            continue;
        }
        zero_above[i] = zero_above[i + 1] && (k == 0);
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
        if (stop_first && hit >= 0) { y[i] = 0; return; }
    }
    y[i] = 0;
    if (i > 0 && pbeg[i - 1] < i) pbeg[i - 1] = i;
}

static void rec(int i, double P) {
    nodes++;
    if (stop_first && hit >= 0) return;
    if (i == n - K - 1) {
        /* the node just accepted at level n-K is a prefix (K = 0: the root) */
        if (K > 0) {
            unsigned long long num = prefixes++;
            if ((long long)(num % (unsigned long long)Jw) != jw) return;
        }
        nodes--;                       /* counted again by recf */
        if (fesetround(FE_DOWNWARD)) die("fesetround");
        recf(i, P);
        if (fesetround(FE_TONEAREST)) die("fesetround");
        return;
    }
    double slo = pslo[i][i + 1] + 0.0, shi = pshi[i][i + 1] + 0.0;
    slo = dn(slo + clo[i]); shi = up(shi + chi[i]);
    double rem = up((double)R - P);
    if (rem < 0) return;
    double r = up(sqrt(up(rem / Dlo[i])));
    long long a = (long long)floor(dn(-shi - r)) - 1;
    long long b = (long long)ceil(up(-slo + r)) + 1;
    if (halve && zero_above[i + 1] && a < 0) a = 0;
    for (long long k = a; k <= b; k++) {
        double tlo = dn((double)k + slo), thi = up((double)k + shi);
        double t2;
        if (tlo <= 0.0 && thi >= 0.0) t2 = 0.0;
        else { double m = (tlo > 0.0) ? tlo : -thi; t2 = dn(m * m); }
        double Pn = dn(P + dn(Dlo[i] * t2));
        if (Pn > (double)R) continue;
        y[i] = k;
        if (i == 0) {
            if (K > 0 && n - K - 1 < 0) die("K too large");
            leaf();
            if (stop_first && hit >= 0) { y[i] = 0; return; }
            continue;
        }
        zero_above[i] = zero_above[i + 1] && (k == 0);
        for (int j = pbeg[i]; j >= i; j--) {
            if (y[j] == 0) { pslo[i - 1][j] = pslo[i - 1][j + 1]; pshi[i - 1][j] = pshi[i - 1][j + 1]; continue; }
            double u1 = Vlo[i - 1][j] * (double)y[j], u2 = Vhi[i - 1][j] * (double)y[j];
            double plo = (u1 <= u2) ? u1 : u2, phi = (u1 <= u2) ? u2 : u1;
            pslo[i - 1][j] = dn(pslo[i - 1][j + 1] + dn(plo));
            pshi[i - 1][j] = up(pshi[i - 1][j + 1] + up(phi));
        }
        if (pbeg[i] > pbeg[i - 1]) pbeg[i - 1] = pbeg[i];
        pbeg[i] = i;
        rec(i - 1, Pn);
        if (stop_first && hit >= 0) { y[i] = 0; return; }
    }
    y[i] = 0;
    if (i > 0 && pbeg[i - 1] < i) pbeg[i - 1] = i;
}

static void reset(void) {
    memset(y, 0, sizeof y);
    for (int i = 0; i < n; i++) { for (int j = 0; j <= n; j++) pslo[i][j] = pshi[i][j] = 0.0; pbeg[i] = n - 1; }
    zero_above[n] = 1;
    nodes = leaves = found = prefixes = 0;
}

static void rd_ll(FILE *f, long long *v) { if (fscanf(f, "%lld", v) != 1) die("read integer"); }
static void rd_d(FILE *f, double *v) { if (fscanf(f, "%lf", v) != 1) die("read double"); }

int main(int argc, char **argv) {
    if (fegetround() != FE_TONEAREST) die("rounding mode is not round-to-nearest");
    if (argc < 3) die("usage: see the header");
    mode = argv[1][0];
    FILE *f = fopen(argv[2], "r"); if (!f) die("open input");
    char tag[8]; if (fscanf(f, "%7s %d %lld", tag, &n, &R) != 3 || n < 1 || n > MAXN) die("header");
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) rd_ll(f, &G[i][j]);
    for (int i = 0; i < n; i++) { double hi; rd_d(f, &Dlo[i]); rd_d(f, &hi); if (!(Dlo[i] > 0 && Dlo[i] <= hi)) die("D interval"); }
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) { rd_d(f, &Vlo[i][j]); rd_d(f, &Vhi[i][j]); if (!(Vlo[i][j] <= Vhi[i][j])) die("V interval"); }
    for (int i = 0; i < n; i++) clo[i] = chi[i] = 0.0;
    if (mode == 'T') { for (int i = 0; i < n; i++) for (int c = 0; c < 8; c++) rd_ll(f, &P8[i][c]); }
    if (mode == 'C') {
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) rd_ll(f, &NN[i][j]);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) rd_ll(f, &bB[i][j]);
    }
    fclose(f);
    if (mode == 'T') {
        if (argc != 7) die("T <in> <out.bin> <K> <j> <J>");
        out = fopen(argv[3], "wb"); if (!out) die("open output");
        K = atoi(argv[4]); jw = atoi(argv[5]); Jw = atoi(argv[6]);
        if (K < 1 || K >= n || Jw < 1 || jw < 0 || jw >= Jw) die("bad K j J");
        reset(); rec(n - 1, 0.0);
        if (fclose(out)) die("close output");
        printf("done T R=%lld K=%d j=%d J=%d nodes=%llu leaves=%llu found=%llu prefixes=%llu\n", R, K, jw, Jw, nodes, leaves, found, prefixes);
    } else if (mode == 'N') {
        if (argc != 6) die("N <in> <K> <j> <J>");
        K = atoi(argv[3]); jw = atoi(argv[4]); Jw = atoi(argv[5]);
        if (K < 1 || K >= n || Jw < 1 || jw < 0 || jw >= Jw) die("bad K j J");
        reset(); rec(n - 1, 0.0);
        printf("done N R=%lld K=%d j=%d J=%d nodes=%llu leaves=%llu found=%llu prefixes=%llu\n", R, K, jw, Jw, nodes, leaves, found, prefixes);
    } else if (mode == 'C') {
        if (argc != 5) die("C <in> <targets> <out.txt>");
        FILE *tf = fopen(argv[3], "r"); if (!tf) die("open targets");
        out = fopen(argv[4], "w"); if (!out) die("open output");
        halve = 0; stop_first = 1;
        char key[64]; long long cnt = 0, nhit = 0;
        while (fscanf(tf, "%63s", key) == 1) {
            rd_ll(tf, &R);
            for (int i = 0; i < n; i++) { rd_d(tf, &clo[i]); rd_d(tf, &chi[i]); if (!(clo[i] <= chi[i])) die("c interval"); }
            for (int i = 0; i < n; i++) rd_ll(tf, &tt[i]);
            reset(); hit = -1; rec(n - 1, 0.0);
            fprintf(out, "%s %lld %lld %llu\n", key, R, hit, nodes);
            cnt++; if (hit >= 0) nhit++;
        }
        if (fclose(out)) die("close output");
        printf("done C targets=%lld hits=%lld\n", cnt, nhit);
    } else die("unknown mode");
    return 0;
}
