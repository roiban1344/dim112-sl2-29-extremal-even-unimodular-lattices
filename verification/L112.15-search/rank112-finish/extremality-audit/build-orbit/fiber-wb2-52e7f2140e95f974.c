#define main enum_v2_main
/* enum-v2: unpruned Schnorr-Euchner enumeration with centres (zigzag order), independent of fplll.
 *
 * This is the corrected version of enum/2026-10-22-sl29-enum.c (the binary of the recorded runs). The search itself
 * (the visiting order, the floating-point operations and their order, the acceptance test) is the same; what changed
 * is listed in CHANGES.md (D1-D12): run identification in checkpoints, strict input parsing, a completion mark in
 * mode C, a checked restart of mode C, range checks, a prefix-sequence hash, comments.
 *
 * Search and acceptance.  The GSO (r_k, mu_jk) is computed in long double and rounded to double, or read from the
 * file named by EEUL_GSO.  A node at level k is accepted (the search descends below it) iff the computed partial sum
 * lk satisfies lk <= R + 1/2.  Every point that reaches a leaf is re-checked in exact integer arithmetic.
 *
 * What this does NOT claim.  The margin 1/2 alone does not imply that no point of true norm <= R is missed.  That a
 * run visits and tests every such point is the visiting theorem of the appendix (Theorem A.6): it needs the
 * floating-point error lemma (H < R + 1/2 along the path of each genuine point, Lemma A.2, checked for the specific
 * GSO, targets and radius), the lemmas on the search tree (lazy centre update, sibling order and monotonicity, sign
 * halving, prefix split, restart, leaf test) and the trust assumptions [A1]-[A4] (compiler, libc, OS, hardware).
 * For new inputs the bound H < R + 1/2 must be re-checked.
 *
 * Build (the flags matter: no contraction to FMA, no fast-math reordering):
 *   gcc -O3 -march=native -fno-fast-math -ffp-contract=off -o enum enum.c -lm
 *
 * Usage
 *   enum T <input> <out.bin> <progress.json> <restart.ckpt> <R> <K> <j> <J> <ignored>
 *       Enumerate the non-zero vectors of Z^n (Gram G) of norm <= R, one of each pair +-y: the one whose non-zero
 *       coordinate of largest index is positive.  For each y write the uint64 (code << 8 | norm), where
 *       code = sum_c ((y P)_c mod 29) 29^c.  The accepted nodes of level n-K ("prefixes") are numbered in DFS order;
 *       this worker descends only below the prefixes with number = j (mod J).  A checkpoint is written every
 *       EEUL_CKPT_INTERVAL seconds (default 600).  0 <= R <= 255, 1 <= K <= n-1, 0 <= j < J.
 *   enum C <input> <targets> <out.txt> <progress.json>
 *       For each target line "key r2 tau_0..tau_{n-1} t_0..t_{n-1}" (tau = t N^{-1} as decimal doubles, t integers),
 *       decide whether the coset t + Z^n N contains x with b(x) <= r2.  One output line per target:
 *       "key r2 hit nodes secs", hit = the integer norm b(x) of the first x found, or -1.  Stops after the first
 *       target with a hit.  At the end the progress file says "state": "finished".
 *   enum N <input> <R>
 *       Decide whether Z^n (Gram G) has a non-zero vector of norm <= R; prints "N: R=.. hit=.. nodes=.. secs=..".
 *   enum D <input>
 *       Print the GSO used for the search (n, then r_k, then mu_ij for j < i) in hexadecimal floating point.
 *
 * Input files (text): n, G (n x n integers), then
 *   T: P (n x 8 integers, residues mod 29)
 *   C: N (n x n integers) and b (n x n integers)
 *   N, D: nothing, or the rest of a T or C input (ignored).
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <unistd.h>
#include <errno.h>
#include <limits.h>
#include <fcntl.h>
#include <sys/stat.h>

#define MAXN 64
#define VERSION "enum-v2 2026-10-25"
typedef __int128 i128;

static int n;
static long long G[MAXN][MAXN], P8[MAXN][8], Nb[MAXN][MAXN], bB[MAXN][MAXN];
static double mu[MAXN][MAXN], rr[MAXN];
static double ps[MAXN][MAXN + 1];
static int Bst[MAXN + 1];
static double ctr[MAXN], ld[MAXN + 1], wt[MAXN];
static long long y[MAXN], dx[MAXN], ddx[MAXN];
static int onlyup[MAXN], zabove[MAXN];
static uint64_t nodes = 0;

static double now(void) { struct timespec t; clock_gettime(CLOCK_REALTIME, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static void die(const char *m) { fprintf(stderr, "error: %s\n", m); exit(2); }
static void dief(const char *m, long long v) { fprintf(stderr, "error: %s (%lld)\n", m, v); exit(2); }

/* ---------- SHA-256 (FIPS 180-4), for run identification only ---------- */
typedef struct { uint32_t h[8]; uint64_t len; unsigned char buf[64]; size_t nb; } sha_t;
static const uint32_t SK[64] = {
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01,
    0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc,
    0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147,
    0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116, 0x1e376c08,
    0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
    0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
#define ROR(x, k) (((x) >> (k)) | ((x) << (32 - (k))))
static void sha_block(sha_t *s, const unsigned char *p) {
    uint32_t w[64], a, b, c, d, e, f, g, h;
    for (int i = 0; i < 16; i++) w[i] = (uint32_t)p[4 * i] << 24 | (uint32_t)p[4 * i + 1] << 16 | (uint32_t)p[4 * i + 2] << 8 | p[4 * i + 3];
    for (int i = 16; i < 64; i++) {
        uint32_t s0 = ROR(w[i - 15], 7) ^ ROR(w[i - 15], 18) ^ (w[i - 15] >> 3);
        uint32_t s1 = ROR(w[i - 2], 17) ^ ROR(w[i - 2], 19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    a = s->h[0]; b = s->h[1]; c = s->h[2]; d = s->h[3]; e = s->h[4]; f = s->h[5]; g = s->h[6]; h = s->h[7];
    for (int i = 0; i < 64; i++) {
        uint32_t t1 = h + (ROR(e, 6) ^ ROR(e, 11) ^ ROR(e, 25)) + ((e & f) ^ (~e & g)) + SK[i] + w[i];
        uint32_t t2 = (ROR(a, 2) ^ ROR(a, 13) ^ ROR(a, 22)) + ((a & b) ^ (a & c) ^ (b & c));
        h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
    }
    s->h[0] += a; s->h[1] += b; s->h[2] += c; s->h[3] += d; s->h[4] += e; s->h[5] += f; s->h[6] += g; s->h[7] += h;
}
static void sha_init(sha_t *s) {
    static const uint32_t h0[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
    memcpy(s->h, h0, sizeof h0); s->len = 0; s->nb = 0;
}
static void sha_add(sha_t *s, const void *data, size_t len) {
    const unsigned char *p = data;
    s->len += len;
    while (len) {
        size_t k = 64 - s->nb; if (k > len) k = len;
        memcpy(s->buf + s->nb, p, k); s->nb += k; p += k; len -= k;
        if (s->nb == 64) { sha_block(s, s->buf); s->nb = 0; }
    }
}
static void sha_hex(sha_t *s, char out[65]) {
    uint64_t bits = s->len * 8; unsigned char pad = 0x80, z = 0, lb[8];
    sha_add(s, &pad, 1);
    while (s->nb != 56) sha_add(s, &z, 1);
    for (int i = 0; i < 8; i++) lb[i] = (unsigned char)(bits >> (56 - 8 * i));
    sha_add(s, lb, 8);
    for (int i = 0; i < 8; i++) sprintf(out + 8 * i, "%08x", s->h[i]);
    out[64] = 0;
}
static void sha_file(const char *fn, char out[65]) {
    FILE *f = fopen(fn, "rb"); if (!f) die("cannot open file to hash");
    sha_t s; sha_init(&s); unsigned char b[65536]; size_t k;
    while ((k = fread(b, 1, sizeof b, f)) > 0) sha_add(&s, b, k);
    if (ferror(f)) die("read error while hashing");
    fclose(f); sha_hex(&s, out);
}

/* ---------- strict parsing (D10) ---------- */
static long long parse_ll(const char *s, long long lo, long long hi, const char *what) {
    char *e; errno = 0;
    long long v = strtoll(s, &e, 10);
    if (errno || e == s || *e != 0 || v < lo || v > hi) { fprintf(stderr, "error: bad %s: '%s' (allowed %lld..%lld)\n", what, s, lo, hi); exit(2); }
    return v;
}

static void read_mat(FILE *f, long long A[MAXN][MAXN], int r, int c) {
    for (int i = 0; i < r; i++) for (int j = 0; j < c; j++) if (fscanf(f, "%lld", &A[i][j]) != 1) die("read matrix");
}

static void read_n(FILE *f) {
    if (fscanf(f, "%d", &n) != 1 || n < 1 || n > MAXN) die("n (need 1 <= n <= 64)");
}

/* number of whitespace-separated tokens left in f (the input must end exactly after the expected matrices) */
static long long tokens_left(FILE *f) {
    long long k = 0; int c, in = 0;
    while ((c = fgetc(f)) != EOF) {
        int sp = (c == ' ' || c == '\n' || c == '\t' || c == '\r' || c == '\v' || c == '\f');
        if (!sp && !in) k++;
        in = !sp;
    }
    return k;
}

static void check_symmetric(void) {
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) if (G[i][j] != G[j][i]) die("G is not symmetric");
}

/* ---------- GSO ---------- */
static void gso_compute(double rro[MAXN], double muo[MAXN][MAXN]) {
    /* G = sum r_k b*_k b*_k^T, mu[i][j] = <b_i, b*_j>/r_j (j < i); in long double, then rounded to double.
       Same operations in the same order as the recorded binary (compare `enum D` outputs). */
    static long double m[MAXN][MAXN], r[MAXN];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++) {
            long double s = (long double)G[i][j];
            for (int k = 0; k < j; k++) s -= m[j][k] * m[i][k] * r[k];
            m[i][j] = s / r[j];
        }
        long double s = (long double)G[i][i];
        for (int k = 0; k < i; k++) s -= m[i][k] * m[i][k] * r[k];
        if (!(s > 0)) die("Gram matrix is not positive definite");
        r[i] = s;
    }
    for (int i = 0; i < n; i++) { rro[i] = (double)r[i]; for (int j = 0; j < i; j++) muo[i][j] = (double)m[i][j]; }
}

/* canonical text of a GSO (the format of mode D); its sha256 identifies the GSO used */
static void gso_hash(const double r_[MAXN], double m_[MAXN][MAXN], char out[65]) {
    sha_t s; sha_init(&s); char b[64]; int k;
    k = snprintf(b, sizeof b, "%d\n", n); sha_add(&s, b, k);
    for (int i = 0; i < n; i++) { k = snprintf(b, sizeof b, "%a\n", r_[i]); sha_add(&s, b, k); }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++) { k = snprintf(b, sizeof b, "%a ", m_[i][j]); sha_add(&s, b, k); }
        sha_add(&s, "\n", 1);
    }
    sha_hex(&s, out);
}

static char gso_sha[65], input_sha[65];

static void gso(void) {
    static double rr2[MAXN], mu2[MAXN][MAXN];
    gso_compute(rr2, mu2);
    const char *fn = getenv("EEUL_GSO");
    if (!fn) {
        memcpy(rr, rr2, sizeof rr); memcpy(mu, mu2, sizeof mu);
        gso_hash(rr, mu, gso_sha);
        fprintf(stderr, "GSO computed from G: sha256 %s\n", gso_sha);
        return;
    }
    /* EEUL_GSO: read r, mu written by mode D (hexadecimal), so that the values are fixed and reproducible */
    FILE *f = fopen(fn, "r"); if (!f) die("cannot open EEUL_GSO");
    int m; if (fscanf(f, "%d", &m) != 1 || m != n) die("EEUL_GSO: dimension");
    for (int i = 0; i < n; i++) if (fscanf(f, "%la", &rr[i]) != 1 || !(rr[i] > 0) || !isfinite(rr[i])) die("EEUL_GSO: r");
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) if (fscanf(f, "%la", &mu[i][j]) != 1 || !isfinite(mu[i][j])) die("EEUL_GSO: mu");
    if (tokens_left(f) != 0) die("EEUL_GSO: trailing data");
    fclose(f);
    char fsha[65]; sha_file(fn, fsha);
    gso_hash(rr, mu, gso_sha);
    /* D9: the soundness of the file is carried by the exact check of E = G - M diag(r) M^T (error lemma); here
       only a gross mismatch (a GSO of another Gram matrix) is rejected, and equality with the GSO computed from G
       is reported. */
    long double emax = 0;
    for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
        long double s = 0;
        for (int k = 0; k <= j; k++) s += (long double)(k == i ? 1.0 : mu[i][k]) * (k == j ? 1.0 : mu[j][k]) * rr[k];
        long double e = fabsl((long double)G[i][j] - s);
        if (e > emax) emax = e;
    }
    long double gmax = 0;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (fabsl((long double)G[i][j]) > gmax) gmax = fabsl((long double)G[i][j]);
    if (!(emax <= 1e-6L * (1 + gmax))) { fprintf(stderr, "error: EEUL_GSO does not belong to G (max |G - M diag(r) M^T| = %Lg)\n", emax); exit(2); }
    int same = !memcmp(rr, rr2, n * sizeof(double));
    for (int i = 0; i < n && same; i++) same = !memcmp(mu[i], mu2[i], i * sizeof(double));
    fprintf(stderr, "GSO read from file: %s (file sha256 %s, canonical sha256 %s, max |G - M diag(r) M^T| = %.3Lg, "
                    "equal to the GSO computed from G: %s)\n", fn, fsha, gso_sha, emax, same ? "yes" : "no");
}

/* centre: minimizing the point sum (y_l + c_l) b_l <=> closest vector to w = -sum c_l b_l;
   GSO coordinates of w: wt_k = -(c_k + sum_{l>k} c_l mu[l][k]) */
static void set_target(const double *c) {
    for (int k = 0; k < n; k++) {
        long double s = c ? c[k] : 0;
        if (c) for (int l = k + 1; l < n; l++) s += (long double)c[l] * mu[l][k];
        wt[k] = c ? -(double)s : 0.0;
    }
}

/* enter level k: update the centre, choose the first value and the zigzag direction.
   D2: the sign halving is decided by the integer flag zabove[k] ("all coordinates above k are 0"), not by the
   floating-point test ld[k+1] == 0.0.  With target +0.0 (required when symm = 1, see run_enum) both are equivalent
   (appendix Lemma A.5); the old test is kept as a run-time check, so a disagreement stops the run instead of
   changing the visiting order. */
static inline void enter(int k, int symm) {
    if (k < n - 1) {
        for (int j = Bst[k + 1]; j > k; j--) ps[k][j] = ps[k][j + 1] - mu[j][k] * (double)y[j];
        if (k >= 1 && Bst[k + 1] > Bst[k]) Bst[k] = Bst[k + 1];
        Bst[k + 1] = k + 1;
        ctr[k] = ps[k][k + 1];
        zabove[k] = zabove[k + 1] && y[k + 1] == 0;
    } else {
        ctr[k] = wt[k];
        zabove[k] = 1;
    }
    y[k] = llround(ctr[k]);
    onlyup[k] = symm && zabove[k];
    if (symm && zabove[k] != (ld[k + 1] == 0.0)) die("sign-halving flag disagrees with ld == 0 (appendix Lemma A.5)");
    dx[k] = ddx[k] = (ctr[k] >= (double)y[k]) ? 1 : -1;
}

static inline void next_sib(int k) {
    if (onlyup[k]) { y[k]++; }
    else { y[k] += dx[k]; ddx[k] = -ddx[k]; dx[k] = ddx[k] - dx[k]; }
}

static void reset_state(void) {
    for (int k = 0; k < n; k++) { ps[k][n] = wt[k]; Bst[k + 1] = n - 1; }
    Bst[0] = n - 1;
    ld[n] = 0.0;
}

/* the enumeration.  visit(k) is called when the partial sum at level k is <= bound; it returns 0 (do not descend)
   or 1 (descend; at k == 0 a leaf).  Stops when stop_flag is set. */
static int stop_flag = 0;
static void (*heartbeat)(void) = NULL;  /* called every 2^26 nodes */
typedef int (*visit_fn)(int k, double lk);

static void run_enum(double bound, int symm, visit_fn visit) {
    if (symm) for (int k = 0; k < n; k++) if (!(wt[k] == 0.0) || signbit(wt[k])) die("symm = 1 needs target +0.0");
    reset_state();
    int k = n - 1;
    enter(k, symm);
    while (!stop_flag) {
        double d = (double)y[k] - ctr[k];
        double lk = ld[k + 1] + d * d * rr[k];
        nodes++;
        if ((nodes & 0x3FFFFFF) == 0 && heartbeat) heartbeat();
        if (lk <= bound) {
            if (k == 0) {
                ld[0] = lk;
                visit(0, lk);
                next_sib(0);
                continue;
            }
            if (!visit(k, lk)) { next_sib(k); continue; }
            ld[k] = lk;
            k--;
            enter(k, symm);
        } else {
            k++;
            if (k == n) break;
            next_sib(k);
        }
    }
}

/* ---------- durable files (D4) ---------- */
static void fsync_dir_of(const char *path) {
    char d[4096]; snprintf(d, sizeof d, "%s", path);
    char *sl = strrchr(d, '/');
    if (sl) { if (sl == d) sl[1] = 0; else *sl = 0; } else snprintf(d, sizeof d, ".");
    int fd = open(d, O_RDONLY | O_DIRECTORY);
    if (fd >= 0) { fsync(fd); close(fd); }
}

/* write text to path via path.tmp, fsync, rename, fsync of the directory */
static void write_atomic(const char *path, const char *text, int must) {
    char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *f = fopen(tmp, "w");
    if (!f) { if (must) die("cannot write temporary file"); return; }
    if (fputs(text, f) == EOF || fflush(f) != 0 || fsync(fileno(f)) != 0) { if (must) die("write temporary file"); }
    if (fclose(f) != 0 && must) die("close temporary file");
    if (rename(tmp, path) != 0) { if (must) die("rename"); return; }
    fsync_dir_of(path);
}

static void timestamp(char ts[64]) {
    time_t tt = time(NULL); struct tm lt; localtime_r(&tt, &lt); strftime(ts, 64, "%Y-%m-%dT%H:%M:%S%z", &lt);
}

/* ---------- T: table of classes of short vectors ---------- */
static long long Rbound;
static int Ksplit, Jw, jw;
static long long pidx = 0, resume_idx = 0, nsol = 0, nfloat = 0;
static FILE *fout;
static const char *progf, *ckptf, *outfn;
static double t0, last_prog = 0, last_ckpt = 0, ckpt_interval = 600;
static long long ntotal_pref = -1;
static int counting = 0;
static sha_t pref_sha;            /* D12: hash of the sequence of prefixes (y_{n-1}, ..., y_{n-K}) */
static char pref_sha_count[65] = "", run_id[1024];

static void write_json_progress(const char *state) {
    char ts[64]; timestamp(ts);
    char b[4096];
    snprintf(b, sizeof b, "{\"job\": \"enum T %d/%d\", \"version\": \"%s\", \"stage\": \"enumerate subtrees\", \"state\": \"%s\", "
                          "\"done_prefix_index\": %lld, \"total_prefixes\": %lld, \"unit\": \"prefix index (all workers, this worker "
                          "takes index = %d mod %d)\", \"solutions\": %lld, \"float_only\": %lld, \"nodes\": %llu, "
                          "\"prefix_sha256\": \"%s\", \"input_sha256\": \"%s\", \"gso_sha256\": \"%s\", \"updated\": \"%s\", \"elapsed_s\": %.0f}\n",
             jw, Jw, VERSION, state, pidx, ntotal_pref, jw, Jw, nsol, nfloat, (unsigned long long)nodes, pref_sha_count,
             input_sha, gso_sha, ts, now() - t0);
    write_atomic(progf, b, 0);
}

/* checkpoint: line 1 as in the recorded binary ("pidx off nsol nfloat nodes total"), line 2 the run identifier */
static void write_ckpt(void) {
    if (fflush(fout) != 0 || fsync(fileno(fout)) != 0) die("flush output");
    long off = ftell(fout);
    if (off < 0 || off != 8 * nsol) die("output offset does not match the number of records");
    char b[2048];
    /* the subtree of prefix pidx has not been started: all prefixes with number < pidx are done */
    snprintf(b, sizeof b, "%lld %ld %lld %lld %llu %lld\n%s\n", pidx, off, nsol, nfloat, (unsigned long long)nodes, ntotal_pref, run_id);
    write_atomic(ckptf, b, 1);
}

static void hb_T(void) {
    double t = now();
    if (t - last_prog > 60) { write_json_progress("running (heartbeat inside a subtree)"); last_prog = t; }
}

static int visit_T(int k, double lk) {
    (void)lk;
    if (k == n - Ksplit) {
        long long me = pidx++;
        int64_t pre[MAXN]; for (int i = n - 1; i >= k; i--) pre[n - 1 - i] = y[i];
        sha_add(&pref_sha, pre, (size_t)Ksplit * sizeof(int64_t));
        if (counting) return 0;
        if (me < resume_idx) return 0;  /* while skipping, no checkpoint is written */
        double t = now();
        if (t - last_prog > 60) { write_json_progress("running"); last_prog = t; }
        if (t - last_ckpt > ckpt_interval) { pidx = me; write_ckpt(); pidx = me + 1; last_ckpt = t; }
        if (me % Jw != jw) return 0;
        return 1;
    }
    if (k > 0) return 1;
    /* leaf: drop the zero vector, check the norm in integer arithmetic */
    int nz = 0; for (int i = 0; i < n; i++) if (y[i]) { nz = 1; break; }
    if (!nz) return 0;
    i128 s = 0;
    for (int i = 0; i < n; i++) if (y[i]) {
        i128 row = 0;
        for (int j = 0; j < n; j++) row += (i128)G[i][j] * y[j];
        s += row * y[i];
    }
    if (s > Rbound) { nfloat++; return 0; }
    if (s < 1) die("non-positive norm at a leaf (G not positive definite?)");
    uint64_t code = 0, pw = 1;
    for (int c = 0; c < 8; c++) {
        long long a = 0;
        for (int i = 0; i < n; i++) a += P8[i][c] * y[i];
        a %= 29; if (a < 0) a += 29;
        code += (uint64_t)a * pw; pw *= 29;
    }
    uint64_t w = (code << 8) | (uint64_t)s;
    if (fwrite(&w, 8, 1, fout) != 1) die("write output");
    nsol++;
    return 0;
}

/* read the checkpoint of this job (D3): both lines must parse, the identifier must match, the totals must agree */
static void read_ckpt(FILE *c, long *off) {
    char l1[512], l2[2048];
    if (!fgets(l1, sizeof l1, c) || !strchr(l1, '\n')) die("checkpoint: line 1 missing or truncated");
    if (!fgets(l2, sizeof l2, c) || !strchr(l2, '\n')) die("checkpoint: line 2 (run identifier) missing; not an enum-v2 checkpoint of this job");
    int ch = fgetc(c); if (ch != EOF) die("checkpoint: trailing data");
    l2[strcspn(l2, "\n")] = 0;
    long long tot; unsigned long long nd; int used = -1;
    if (sscanf(l1, "%lld %ld %lld %lld %llu %lld%n", &resume_idx, off, &nsol, &nfloat, &nd, &tot, &used) != 6 || l1[used] != '\n')
        die("checkpoint: line 1 does not have 6 integer fields");
    if (strcmp(l2, run_id) != 0) {
        fprintf(stderr, "error: checkpoint belongs to another job\n  checkpoint: %s\n  this job:   %s\n", l2, run_id);
        exit(2);
    }
    if (tot != ntotal_pref) die("checkpoint: prefix total differs from the counting run");
    if (resume_idx < 0 || resume_idx > ntotal_pref || nsol < 0 || nfloat < 0 || *off != 8 * nsol) die("checkpoint: inconsistent fields");
    struct stat st;
    if (stat(outfn, &st) != 0) die("checkpoint exists but the output file does not");
    if (st.st_size < *off) die("output file is shorter than the checkpoint offset");
    nodes = nd;
}

static int mode_T(int argc, char **argv) {
    if (argc != 11) die("usage: enum T <input> <out.bin> <progress.json> <restart.ckpt> <R> <K> <j> <J> <ignored>");
    FILE *f = fopen(argv[2], "r"); if (!f) die("input");
    read_n(f);
    read_mat(f, G, n, n);
    for (int i = 0; i < n; i++) for (int c = 0; c < 8; c++) if (fscanf(f, "%lld", &P8[i][c]) != 1) die("P");
    if (tokens_left(f) != 0) die("input: trailing data after P");
    fclose(f);
    check_symmetric();
    for (int i = 0; i < n; i++) for (int c = 0; c < 8; c++) if (P8[i][c] < 0 || P8[i][c] > 28) die("P: entries must be in 0..28");
    sha_file(argv[2], input_sha);
    outfn = argv[3]; progf = argv[4]; ckptf = argv[5];
    Rbound = parse_ll(argv[6], 0, 255, "R (8 bits in the record)");
    Ksplit = (int)parse_ll(argv[7], 1, n - 1, "K");
    Jw = (int)parse_ll(argv[9], 1, 1 << 30, "J");
    jw = (int)parse_ll(argv[8], 0, Jw - 1, "j");
    (void)argv[10];
    const char *ci = getenv("EEUL_CKPT_INTERVAL");
    if (ci) ckpt_interval = (double)parse_ll(ci, 1, 1 << 30, "EEUL_CKPT_INTERVAL");
    gso(); set_target(NULL);
    t0 = now();
    /* number of prefixes (enumeration of the top K levels only) and the hash of their sequence */
    counting = 1; pidx = 0; sha_init(&pref_sha);
    run_enum((double)Rbound + 0.5, 1, visit_T);
    ntotal_pref = pidx; counting = 0; sha_hex(&pref_sha, pref_sha_count);
    uint64_t nodes_count = nodes; nodes = 0;
    snprintf(run_id, sizeof run_id, "id %s mode=T n=%d R=%lld K=%d j=%d J=%d input_sha256=%s gso_sha256=%s prefixes=%lld prefix_sha256=%s",
             VERSION, n, Rbound, Ksplit, jw, Jw, input_sha, gso_sha, ntotal_pref, pref_sha_count);
    /* restart */
    long off = 0;
    FILE *c = fopen(ckptf, "r");
    if (c) {
        read_ckpt(c, &off); fclose(c);
        if (truncate(outfn, off) != 0) die("truncate");
        fout = fopen(outfn, "ab");
        if (fout) fseek(fout, 0, SEEK_END);
    } else {
        if (errno != ENOENT) die("cannot open checkpoint");
        fout = fopen(outfn, "wb");
    }
    if (!fout) die("output");
    fprintf(stderr, "T: %s n=%d R=%lld K=%d part %d/%d prefixes %lld (%llu nodes to count) prefix_sha256 %s resume %lld\n",
            VERSION, n, Rbound, Ksplit, jw, Jw, ntotal_pref, (unsigned long long)nodes_count, pref_sha_count, resume_idx);
    fprintf(stderr, "T: input sha256 %s\n", input_sha);
    last_prog = last_ckpt = now();
    pidx = 0; heartbeat = hb_T; sha_init(&pref_sha);
    run_enum((double)Rbound + 0.5, 1, visit_T);
    if (pidx != ntotal_pref) die("number of prefixes differs from the counting run");
    char pref_sha_prod[65]; sha_hex(&pref_sha, pref_sha_prod);
    if (strcmp(pref_sha_prod, pref_sha_count) != 0) die("prefix sequence differs from the counting run (D12)");
    write_ckpt(); if (fclose(fout) != 0) die("close output");
    write_json_progress("finished");
    fprintf(stderr, "done: solutions %lld (passed in floating point only %lld) nodes %llu prefixes %lld prefix_sha256 %s  %.0f s\n",
            nsol, nfloat, (unsigned long long)nodes, pidx, pref_sha_prod, now() - t0);
    return 0;
}

/* ---------- C: closest vector in a coset (existence) ---------- */
static long long tvec[MAXN], r2cur, hitnorm;

static int visit_C(int k, double lk) {
    (void)lk;
    if (k > 0) return 1;
    long long x[MAXN];
    for (int j = 0; j < n; j++) {
        i128 s = tvec[j];
        for (int i = 0; i < n; i++) if (y[i]) s += (i128)y[i] * Nb[i][j];
        if (s > (i128)LLONG_MAX || s < (i128)LLONG_MIN) die("coordinate out of 64-bit range (D8)");
        x[j] = (long long)s;
    }
    i128 s = 0;
    for (int i = 0; i < n; i++) if (x[i]) {
        i128 row = 0;
        for (int j = 0; j < n; j++) row += (i128)bB[i][j] * x[j];
        s += row * x[i];
    }
    if (s <= r2cur) { hitnorm = (long long)s; stop_flag = 1; }
    return 0;
}

typedef struct { char key[128]; long long r2; double *tau; long long *t; } target_t;

/* strict reading of the target file (D6): every line must have exactly 2 + 2n tokens and end with a newline */
static target_t *read_targets(const char *fn, long long *nt, char sha[65]) {
    FILE *tg = fopen(fn, "r"); if (!tg) die("targets");
    target_t *T = NULL; long long cap = 0, k = 0;
    char *line = NULL; size_t lcap = 0; ssize_t len;
    while ((len = getline(&line, &lcap, tg)) != -1) {
        if (len == 0 || line[len - 1] != '\n') dief("targets: last line not terminated by a newline, line", k + 1);
        if (k == cap) { cap = cap ? 2 * cap : 1024; T = realloc(T, cap * sizeof *T); if (!T) die("memory"); }
        target_t *e = &T[k];
        e->tau = malloc(n * sizeof(double)); e->t = malloc(n * sizeof(long long));
        if (!e->tau || !e->t) die("memory");
        char *save = NULL, *tok = strtok_r(line, " \t\r\n", &save);
        if (!tok || strlen(tok) > 127) dief("targets: missing or too long key, line", k + 1);
        strcpy(e->key, tok);
        tok = strtok_r(NULL, " \t\r\n", &save);
        if (!tok) dief("targets: missing radius, line", k + 1);
        { char *q; errno = 0; e->r2 = strtoll(tok, &q, 10); if (errno || q == tok || *q || e->r2 < 0) dief("targets: bad radius, line", k + 1); }
        for (int i = 0; i < n; i++) {
            tok = strtok_r(NULL, " \t\r\n", &save);
            char *q; errno = 0;
            if (!tok) dief("targets: too few tau, line", k + 1);
            e->tau[i] = strtod(tok, &q);  /* the conversion fscanf("%lf") uses: correctly rounded in glibc */
            if (errno || q == tok || *q || !isfinite(e->tau[i])) dief("targets: bad tau, line", k + 1);
        }
        for (int i = 0; i < n; i++) {
            tok = strtok_r(NULL, " \t\r\n", &save);
            char *q; errno = 0;
            if (!tok) dief("targets: too few t, line", k + 1);
            e->t[i] = strtoll(tok, &q, 10);
            if (errno || q == tok || *q) dief("targets: bad t, line", k + 1);
        }
        if (strtok_r(NULL, " \t\r\n", &save)) dief("targets: too many tokens, line", k + 1);
        k++;
    }
    if (ferror(tg)) die("targets: read error");
    free(line); fclose(tg);
    *nt = k; sha_file(fn, sha);
    return T;
}

static int mode_C(int argc, char **argv) {
    if (argc != 6) die("usage: enum C <input> <targets> <out.txt> <progress.json>");
    FILE *f = fopen(argv[2], "r"); if (!f) die("input");
    read_n(f);
    read_mat(f, G, n, n); read_mat(f, Nb, n, n); read_mat(f, bB, n, n);
    if (tokens_left(f) != 0) die("input: trailing data after b");
    fclose(f);
    check_symmetric();
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) if (bB[i][j] != bB[j][i]) die("b is not symmetric");
    sha_file(argv[2], input_sha);
    gso();
    long long nt; char tg_sha[65];
    target_t *T = read_targets(argv[3], &nt, tg_sha);
    const char *outf = argv[4]; progf = argv[5];
    char idf[4096], id[1024]; snprintf(idf, sizeof idf, "%s.id", outf);
    snprintf(id, sizeof id, "id %s mode=C n=%d input_sha256=%s targets_sha256=%s targets=%lld gso_sha256=%s",
             VERSION, n, input_sha, tg_sha, nt, gso_sha);
    /* restart (D5): count only complete lines that match the targets line by line; drop a truncated last line */
    long long ndone = 0; int decided = 0; long good_off = 0;
    FILE *o = fopen(outf, "r");
    if (o) {
        char *line = NULL; size_t lcap = 0; ssize_t len; long pos = 0;
        while ((len = getline(&line, &lcap, o)) != -1) {
            if (line[len - 1] != '\n') { fprintf(stderr, "C: dropping a truncated last output line (%zd bytes)\n", len); break; }
            if (decided) die("output: lines after a hit");
            if (ndone >= nt) die("output: more lines than targets");
            char k[128]; long long r2, hit; unsigned long long nd; double secs; int used = -1;
            if (len > 1000 || sscanf(line, "%127s %lld %lld %llu %lf%n", k, &r2, &hit, &nd, &secs, &used) != 5 || line[used] != '\n')
                dief("output: malformed line", ndone + 1);
            if (strcmp(k, T[ndone].key) || r2 != T[ndone].r2) dief("output: line does not match the target of the same line", ndone + 1);
            if (hit < -1 || (hit >= 0 && hit > r2)) dief("output: bad hit value, line", ndone + 1);
            if (hit >= 0) decided = 1;
            ndone++; pos += len; good_off = pos;
        }
        free(line); fclose(o);
        if (ndone > 0 || good_off > 0) {
            FILE *fi = fopen(idf, "r"); char got[1024] = "";
            if (!fi || !fgets(got, sizeof got, fi)) die("output exists but its .id file is missing: not an enum-v2 output of this job");
            fclose(fi); got[strcspn(got, "\n")] = 0;
            if (strcmp(got, id)) { fprintf(stderr, "error: output belongs to another job\n  output: %s\n  this job: %s\n", got, id); exit(2); }
        }
        if (truncate(outf, good_off) != 0) die("truncate output");
    }
    if (ndone == 0) { char b[1100]; snprintf(b, sizeof b, "%s\n", id); write_atomic(idf, b, 1); }
    FILE *out = fopen(outf, "a"); if (!out) die("out");
    fprintf(stderr, "C: %s n=%d targets %lld (sha256 %s) input sha256 %s, already done %lld%s\n", VERSION, n, nt, tg_sha, input_sha, ndone,
            decided ? " (decided by a hit)" : "");
    t0 = now();
    long long it = ndone, last_hit = -1; char tsb[64], b[4096];
    const char *last_key = ndone ? T[ndone - 1].key : "";
    for (; it < nt && !decided; it++) {
        target_t *e = &T[it];
        memcpy(tvec, e->t, n * sizeof(long long)); r2cur = e->r2;
        double ts = now(); uint64_t n0 = nodes;
        set_target(e->tau);
        stop_flag = 0; hitnorm = -1;
        run_enum((double)r2cur + 0.5, 0, visit_C);
        if (fprintf(out, "%s %lld %lld %llu %.2f\n", e->key, r2cur, hitnorm, (unsigned long long)(nodes - n0), now() - ts) < 0 ||
            fflush(out) != 0 || fsync(fileno(out)) != 0) die("write output");
        last_key = e->key; last_hit = hitnorm;
        timestamp(tsb);
        snprintf(b, sizeof b, "{\"job\": \"enum C %s\", \"version\": \"%s\", \"stage\": \"coset CVP\", \"state\": \"running\", \"done\": %lld, "
                              "\"targets\": %lld, \"unit\": \"targets\", \"last_key\": \"%s\", \"last_hit\": %lld, \"updated\": \"%s\", \"elapsed_s\": %.0f}\n",
                 argv[3], VERSION, it + 1, nt, e->key, hitnorm, tsb, now() - t0);
        write_atomic(progf, b, 0);
        if (hitnorm >= 0) decided = 1;  /* one hit decides the question for this lattice (by design, D7) */
    }
    if (fclose(out) != 0) die("close output");
    /* completion mark (D6) */
    timestamp(tsb);
    snprintf(b, sizeof b, "{\"job\": \"enum C %s\", \"version\": \"%s\", \"stage\": \"coset CVP\", \"state\": \"finished\", \"done\": %lld, "
                          "\"targets\": %lld, \"unit\": \"targets\", \"stopped_at_hit\": %s, \"last_key\": \"%s\", \"last_hit\": %lld, "
                          "\"targets_sha256\": \"%s\", \"input_sha256\": \"%s\", \"gso_sha256\": \"%s\", \"updated\": \"%s\", \"elapsed_s\": %.0f}\n",
             argv[3], VERSION, it, nt, decided ? "true" : "false", last_key, last_hit, tg_sha, input_sha, gso_sha, tsb, now() - t0);
    write_atomic(progf, b, 1);
    fprintf(stderr, "C: finished: %lld of %lld targets, %s\n", it, nt, decided ? "stopped at a hit" : "no hit");
    return 0;
}

/* ---------- N: is there a non-zero vector of norm <= R (to check min >= R + 1) ---------- */
static long long nhit = -1;
static int visit_N(int k, double lk) {
    (void)lk;
    if (k > 0) return 1;
    int nz = 0; for (int i = 0; i < n; i++) if (y[i]) { nz = 1; break; }
    if (!nz) return 0;
    i128 s = 0;
    for (int i = 0; i < n; i++) if (y[i]) {
        i128 row = 0;
        for (int j = 0; j < n; j++) row += (i128)G[i][j] * y[j];
        s += row * y[i];
    }
    if (s <= Rbound) { nhit = (long long)s; stop_flag = 1; }
    return 0;
}

/* N and D accept a file with G only, or a T or C input (the rest is ignored) */
static void read_G_only(const char *fn) {
    FILE *f = fopen(fn, "r"); if (!f) die("input");
    read_n(f);
    read_mat(f, G, n, n);
    long long rest = tokens_left(f);
    if (rest != 0 && rest != 8LL * n && rest != 2LL * n * n) die("input: not of the form n, G [, P | , N, b]");
    fclose(f);
    check_symmetric();
    sha_file(fn, input_sha);
}

static int mode_N(int argc, char **argv) {
    if (argc != 4) die("usage: enum N <input (n and G)> <R>");
    read_G_only(argv[2]);
    Rbound = parse_ll(argv[3], 0, (long long)1 << 40, "R");
    gso(); set_target(NULL);
    fprintf(stderr, "N: %s n=%d R=%lld input sha256 %s\n", VERSION, n, Rbound, input_sha);
    t0 = now(); stop_flag = 0;
    run_enum((double)Rbound + 0.5, 1, visit_N);
    printf("N: R=%lld hit=%lld nodes=%llu secs=%.0f\n", Rbound, nhit, (unsigned long long)nodes, now() - t0);
    if (fflush(stdout) != 0) die("stdout");
    return 0;
}

/* ---------- D: print the GSO used by the search (double r, mu) in hexadecimal floating point ---------- */
static int mode_D(int argc, char **argv) {
    if (argc != 3) die("usage: enum D <input (T or C format, starting with n and G)>");
    read_G_only(argv[2]);
    gso();
    printf("%d\n", n);
    for (int i = 0; i < n; i++) printf("%a\n", rr[i]);
    for (int i = 0; i < n; i++) { for (int j = 0; j < i; j++) printf("%a ", mu[i][j]); printf("\n"); }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) die("mode (T, C, N or D)");
    if (!strcmp(argv[1], "D")) return mode_D(argc, argv);
    if (!strcmp(argv[1], "N")) return mode_N(argc, argv);
    if (!strcmp(argv[1], "T")) return mode_T(argc, argv);
    if (!strcmp(argv[1], "C")) return mode_C(argc, argv);
    die("mode (T, C, N or D)");
    return 1;
}

#undef main

static unsigned long long count[65];
static long long limit;
static int visit_fiber(int k, double lk) {
    (void)lk;
    if (k == n-1) return y[k] == 1;
    if (y[k] < -64 || y[k] > 64) return 0;
    if (k > 0) return 1;
    i128 q = 0;
    for (int i=0; i<n; i++) {
        i128 row = 0;
        for (int j=0; j<n; j++) row += (i128)G[i][j]*y[j];
        q += row*y[i];
    }
    if (q < 1 || q > limit) return 0;
    count[q]++;
    printf("vector of norm %lld:",(long long)q);
    for (int i=0; i<n; i++) printf(" %lld",y[i]);
    printf("\n");
    return 0;
}
static void report_fiber(void) {
    nodes = 0;
    memset(count,0,sizeof(count));
    run_enum((double)limit+0.5,0,visit_fiber);
    printf("nodes %llu leaves 0\n",(unsigned long long)nodes);
    for (int q=1; q<=limit; q++)
        if (count[q]) printf("nonzero vectors of norm %d: %llu\n",q,2*count[q]);
    printf("untabulated vectors of norm >= 65: 0\ndone\n");
    if (fflush(stdout) != 0) die("fiber output");
}
int main(void) {
    n = 41;
    read_mat(stdin,G,n-1,n-1);
    rr[n-1] = 1;
    for (int i=0; i<n-1; i++)
        if (scanf("%la",&rr[i])!=1 || !(0<rr[i] && rr[i]<=4096)) die("fiber diagonal");
    for (int i=0; i<n-1; i++)
        for (int j=i+1; j<n-1; j++)
            if (scanf("%la",&mu[j][i])!=1 || !(fabs(mu[j][i])<=64)) die("fiber coefficient");
    int parsed;
    while ((parsed=scanf("%lld",&limit))==1) {
        if (limit<1 || limit>64) die("fiber bound");
        for (int i=0; i<n; i++) {
            if (scanf("%lld",&G[n-1][i])!=1) die("fiber last Gram row");
            G[i][n-1]=G[n-1][i];
        }
        for (int i=0; i<n-1; i++)
            if (scanf("%la",&mu[n-1][i])!=1 || !(fabs(mu[n-1][i])<=64)) die("fiber last coefficient");
        report_fiber();
    }
    if (parsed!=EOF || ferror(stdin)) die("fiber input");
    return 0;
}
