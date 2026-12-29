/* sl29-classify 経路 (a): fplll に依らない枝刈りなしの全列挙（Schnorr–Euchner のジグザグ、中心つき）。
 *
 * 浮動小数点（GSO は long double で作って double に落とす）で探し、見つけたベクトルはすべて整数演算でノルムを確かめる。
 * 枝の打ち切りは「部分和 ≤ 上限 + 0.5」。ノルムは整数なので、浮動小数点の誤差（1e-9 程度）が 0.5 に届かない限り、
 * 真のノルム ≤ 上限 のベクトルを落とさない。
 *
 * 使い方
 *   enum T <入力> <出力.bin> <進捗.json> <再開.ckpt> <R> <K> <j> <J>
 *       格子 Z^n（Gram G）のノルム ≤ R の 0 でないベクトルを ± の片方だけ（最上位の 0 でない係数を正）列挙し、
 *       各ベクトル y について (類の符号 << 8 | ノルム) を uint64 で書く。類 = Σ_c ((y·P)_c mod 29)·29^c。
 *       上 K 段の接頭辞に番号を振り、番号 ≡ j (mod J) の部分木だけを担当する。10 分ごとに再開点を保存。
 *   enum C <入力> <目標> <出力.txt> <進捗.json>
 *       剰余類 t + Z^n·N（N は B0 の座標の基底）の中で b(x) ≤ r2 の x を探す。目標ファイルの各行:
 *       鍵 r2 τ_0..τ_{n-1}（x = t + y·N に対し τ は t·N^{-1}、double）t_0..t_{n-1}（整数）。
 *       見つかれば最初の 1 個のノルム（整数演算）を、無ければ -1 を書く。
 *
 * 入力ファイル（テキスト）: n、G（n×n の整数）、そのあと
 *   T: P（n×8 の整数、法 29）
 *   C: N（n×n の整数）と b（n×n の整数）
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <unistd.h>

#define MAXN 64
typedef __int128 i128;

static int n;
static long long G[MAXN][MAXN], P8[MAXN][8], Nb[MAXN][MAXN], bB[MAXN][MAXN];
static double mu[MAXN][MAXN], rr[MAXN];
static double ps[MAXN][MAXN + 1];
static int Bst[MAXN + 1];
static double ctr[MAXN], ld[MAXN + 1], wt[MAXN];
static long long y[MAXN], dx[MAXN], ddx[MAXN];
static int onlyup[MAXN];
static uint64_t nodes = 0;

static double now(void) { struct timespec t; clock_gettime(CLOCK_REALTIME, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static void die(const char *m) { fprintf(stderr, "error: %s\n", m); exit(2); }

static void read_mat(FILE *f, long long A[MAXN][MAXN], int r, int c) {
    for (int i = 0; i < r; i++) for (int j = 0; j < c; j++) if (fscanf(f, "%lld", &A[i][j]) != 1) die("read");
}

static int gso_from_file(void) {
    /* 環境変数 EEUL_GSO があれば、D モードで書き出した rr, mu（16 進）を読む（証明書の実行用。値を固定して再現性を持たせる） */
    const char *fn = getenv("EEUL_GSO");
    if (!fn) return 0;
    FILE *f = fopen(fn, "r"); if (!f) die("EEUL_GSO");
    int m; if (fscanf(f, "%d", &m) != 1 || m != n) die("EEUL_GSO の次元");
    for (int i = 0; i < n; i++) if (fscanf(f, "%la", &rr[i]) != 1 || !(rr[i] > 0)) die("EEUL_GSO rr");
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) if (fscanf(f, "%la", &mu[i][j]) != 1) die("EEUL_GSO mu");
    fclose(f);
    fprintf(stderr, "GSO をファイルから読んだ: %s\n", fn);
    return 1;
}

static void gso(void) {
    if (gso_from_file()) return;
    /* G = Σ r_k b*_k b*_k^T、mu[i][j] = <b_i, b*_j>/r_j（j < i）。long double で計算 */
    static long double m[MAXN][MAXN], r[MAXN];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++) {
            long double s = (long double)G[i][j];
            for (int k = 0; k < j; k++) s -= m[j][k] * m[i][k] * r[k];
            m[i][j] = s / r[j];
        }
        long double s = (long double)G[i][i];
        for (int k = 0; k < i; k++) s -= m[i][k] * m[i][k] * r[k];
        if (!(s > 0)) die("Gram が正定値でない");
        r[i] = s;
    }
    for (int i = 0; i < n; i++) { rr[i] = (double)r[i]; for (int j = 0; j < i; j++) mu[i][j] = (double)m[i][j]; }
}

/* 中心: 点 Σ (y_l + c_l) b_l を最小化 ⇔ 目標 w = −Σ c_l b_l の最近ベクトル。w の GSO 座標 wt_k = −(c_k + Σ_{l>k} c_l mu[l][k]) */
static void set_target(const double *c) {
    for (int k = 0; k < n; k++) {
        long double s = c ? c[k] : 0;
        if (c) for (int l = k + 1; l < n; l++) s += (long double)c[l] * mu[l][k];
        wt[k] = c ? -(double)s : 0.0;
    }
}

/* 段 k に入る: 中心を更新して最初の値とジグザグの向きを決める */
static inline void enter(int k, int symm) {
    if (k < n - 1) {
        for (int j = Bst[k + 1]; j > k; j--) ps[k][j] = ps[k][j + 1] - mu[j][k] * (double)y[j];
        if (k >= 1 && Bst[k + 1] > Bst[k]) Bst[k] = Bst[k + 1];
        Bst[k + 1] = k + 1;
        ctr[k] = ps[k][k + 1];
    } else {
        ctr[k] = wt[k];
    }
    y[k] = llround(ctr[k]);
    onlyup[k] = symm && ld[k + 1] == 0.0;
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

/* 列挙本体。visit(k) は段 k で部分和が上限以下になったとき呼ばれ、0 なら下に降りない、1 なら降りる（k == 0 では葉）。
   stop が立てば終わる。 */
static int stop_flag = 0;
static void (*heartbeat)(void) = NULL;  /* 約 6700 万節点ごとに呼ぶ（進捗の心拍） */
typedef int (*visit_fn)(int k, double lk);

static void run_enum(double bound, int symm, visit_fn visit) {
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

/* ---------- T: 短いベクトルの類の表 ---------- */
static long long Rbound;
static int Ksplit, Jw, jw;
static long long pidx = 0, resume_idx = 0, nsol = 0, nfloat = 0;
static FILE *fout;
static const char *progf, *ckptf, *outfn;
static double t0, last_prog = 0, last_ckpt = 0;
static long long ntotal_pref = -1;
static int counting = 0;

static void write_json_progress(const char *state) {
    char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.tmp", progf);
    FILE *f = fopen(tmp, "w"); if (!f) return;
    time_t tt = time(NULL); struct tm lt; localtime_r(&tt, &lt); char ts[64]; strftime(ts, sizeof ts, "%Y-%m-%dT%H:%M:%S%z", &lt);
    fprintf(f, "{\"job\": \"enum T %d/%d\", \"stage\": \"enumerate subtrees\", \"state\": \"%s\", \"done_prefix_index\": %lld, "
               "\"total_prefixes\": %lld, \"unit\": \"prefix index (all workers, this worker takes index = %d mod %d)\", "
               "\"solutions\": %lld, \"float_only\": %lld, \"nodes\": %llu, \"updated\": \"%s\", \"elapsed_s\": %.0f}\n",
            jw, Jw, state, pidx, ntotal_pref, jw, Jw, nsol, nfloat, (unsigned long long)nodes, ts, now() - t0);
    fclose(f); rename(tmp, progf);
}

static void write_ckpt(void) {
    fflush(fout); fsync(fileno(fout));
    long off = ftell(fout);
    char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.tmp", ckptf);
    FILE *f = fopen(tmp, "w"); if (!f) die("ckpt");
    /* pidx の部分木はまだ始めていない: 番号 < pidx は済み */
    fprintf(f, "%lld %ld %lld %lld %llu %lld\n", pidx, off, nsol, nfloat, (unsigned long long)nodes, ntotal_pref);
    fclose(f); rename(tmp, ckptf);
}

static void hb_T(void) {
    double t = now();
    if (t - last_prog > 60) { write_json_progress("running (heartbeat inside a subtree)"); last_prog = t; }
}

static int visit_T(int k, double lk) {
    (void)lk;
    if (k == n - Ksplit) {
        long long me = pidx++;
        if (counting) return 0;
        if (me < resume_idx) return 0;  /* 点検の指摘 6: 飛ばしている間は再開点を書かない */
        double t = now();
        if (t - last_prog > 60) { write_json_progress("running"); last_prog = t; }
        if (t - last_ckpt > 600) { pidx = me; write_ckpt(); pidx = me + 1; last_ckpt = t; }
        if (me % Jw != jw) return 0;
        return 1;
    }
    if (k > 0) return 1;
    /* 葉: 0 ベクトルを除き、整数演算でノルムを確かめる */
    int nz = 0; for (int i = 0; i < n; i++) if (y[i]) { nz = 1; break; }
    if (!nz) return 0;
    i128 s = 0;
    for (int i = 0; i < n; i++) if (y[i]) {
        i128 row = 0;
        for (int j = 0; j < n; j++) row += (i128)G[i][j] * y[j];
        s += row * y[i];
    }
    if (s > Rbound) { nfloat++; return 0; }
    uint64_t code = 0, pw = 1;
    for (int c = 0; c < 8; c++) {
        long long a = 0;
        for (int i = 0; i < n; i++) a += P8[i][c] * y[i];
        a %= 29; if (a < 0) a += 29;
        code += (uint64_t)a * pw; pw *= 29;
    }
    uint64_t w = (code << 8) | (uint64_t)s;
    fwrite(&w, 8, 1, fout);
    nsol++;
    return 0;
}

static int mode_T(int argc, char **argv) {
    if (argc != 11) die("usage T");
    FILE *f = fopen(argv[2], "r"); if (!f) die("input");
    if (fscanf(f, "%d", &n) != 1 || n > MAXN) die("n");
    read_mat(f, G, n, n);
    for (int i = 0; i < n; i++) for (int c = 0; c < 8; c++) if (fscanf(f, "%lld", &P8[i][c]) != 1) die("P");
    fclose(f);
    outfn = argv[3]; progf = argv[4]; ckptf = argv[5];
    Rbound = atoll(argv[6]); Ksplit = atoi(argv[7]); jw = atoi(argv[8]); Jw = atoi(argv[9]);
    (void)argv[10];
    if (Rbound > 255) die("R は 255 以下（符号に 8 ビット）");
    if (n < 1 || Ksplit < 1 || Ksplit > n - 1 || Jw < 1 || jw < 0 || jw >= Jw) die("K, J, j の範囲");
    gso(); set_target(NULL);
    t0 = now();
    /* 接頭辞の総数（上 K 段だけの列挙） */
    counting = 1; pidx = 0; run_enum((double)Rbound + 0.5, 1, visit_T); ntotal_pref = pidx; counting = 0;
    uint64_t nodes_count = nodes; nodes = 0;
    /* 再開 */
    long off = 0;
    FILE *c = fopen(ckptf, "r");
    if (c) {
        unsigned long long nd;
        if (fscanf(c, "%lld %ld %lld %lld %llu", &resume_idx, &off, &nsol, &nfloat, &nd) != 5) die("ckpt read");
        nodes = nd; fclose(c);
        if (truncate(outfn, off) != 0) die("truncate");
        fout = fopen(outfn, "ab");
        if (fout) fseek(fout, 0, SEEK_END);
    } else {
        fout = fopen(outfn, "wb");
    }
    if (!fout) die("output");
    fprintf(stderr, "T: n=%d R=%lld K=%d 担当 %d/%d 接頭辞 %lld（数えるのに %llu 節点）再開 %lld\n",
            n, Rbound, Ksplit, jw, Jw, ntotal_pref, (unsigned long long)nodes_count, resume_idx);
    last_prog = last_ckpt = now();
    pidx = 0; heartbeat = hb_T;
    run_enum((double)Rbound + 0.5, 1, visit_T);
    if (pidx != ntotal_pref) die("接頭辞の数が数える実行と合わない");
    write_ckpt(); fclose(fout);
    write_json_progress("finished");
    fprintf(stderr, "done: 解 %lld（浮動小数点だけ通ったもの %lld）節点 %llu  %.0f s\n", nsol, nfloat, (unsigned long long)nodes, now() - t0);
    return 0;
}

/* ---------- C: 剰余類の最近ベクトル（有無） ---------- */
static long long tvec[MAXN], r2cur, hitnorm;

static int visit_C(int k, double lk) {
    (void)lk;
    if (k > 0) return 1;
    long long x[MAXN];
    for (int j = 0; j < n; j++) {
        i128 s = tvec[j];
        for (int i = 0; i < n; i++) if (y[i]) s += (i128)y[i] * Nb[i][j];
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

static int mode_C(int argc, char **argv) {
    if (argc != 6) die("usage C");
    FILE *f = fopen(argv[2], "r"); if (!f) die("input");
    if (fscanf(f, "%d", &n) != 1 || n > MAXN) die("n");
    read_mat(f, G, n, n); read_mat(f, Nb, n, n); read_mat(f, bB, n, n);
    fclose(f);
    gso();
    FILE *tg = fopen(argv[3], "r"); if (!tg) die("targets");
    progf = argv[5];
    /* 再開: 出力に書けた鍵は飛ばす */
    FILE *o = fopen(argv[4], "r");
    long long ndone = 0; char line[256];
    if (o) { while (fgets(line, sizeof line, o)) ndone++; fclose(o); }
    FILE *out = fopen(argv[4], "a"); if (!out) die("out");
    t0 = now();
    long long it = 0; char key[128];
    double c[MAXN];
    while (fscanf(tg, "%127s %lld", key, &r2cur) == 2) {
        for (int i = 0; i < n; i++) if (fscanf(tg, "%lf", &c[i]) != 1) die("tau");
        for (int i = 0; i < n; i++) if (fscanf(tg, "%lld", &tvec[i]) != 1) die("t");
        if (it++ < ndone) continue;
        double ts = now(); uint64_t n0 = nodes;
        set_target(c);
        stop_flag = 0; hitnorm = -1;
        run_enum((double)r2cur + 0.5, 0, visit_C);
        fprintf(out, "%s %lld %lld %llu %.2f\n", key, r2cur, hitnorm, (unsigned long long)(nodes - n0), now() - ts);
        fflush(out);
        char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.tmp", progf);
        FILE *p = fopen(tmp, "w");
        if (p) {
            time_t tt = time(NULL); struct tm lt; localtime_r(&tt, &lt); char tsb[64]; strftime(tsb, sizeof tsb, "%Y-%m-%dT%H:%M:%S%z", &lt);
            fprintf(p, "{\"job\": \"enum C %s\", \"stage\": \"coset CVP\", \"state\": \"running\", \"done\": %lld, \"unit\": \"targets\", "
                       "\"last_key\": \"%s\", \"last_hit\": %lld, \"updated\": \"%s\", \"elapsed_s\": %.0f}\n",
                    argv[3], it, key, hitnorm, tsb, now() - t0);
            fclose(p); rename(tmp, progf);
        }
        if (hitnorm >= 0) break;  /* 1 つ見つかればこの組の判定は済む */
    }
    fclose(out); fclose(tg);
    return 0;
}

/* ---------- N: 0 でないベクトルでノルム ≤ R のものの有無（M' の最小 ≥ R + 1 の確認用） ---------- */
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

static int mode_N(int argc, char **argv) {
    if (argc != 4) die("usage N <入力（n と G）> <R>");
    FILE *f = fopen(argv[2], "r"); if (!f) die("input");
    if (fscanf(f, "%d", &n) != 1 || n < 1 || n > MAXN) die("n");
    read_mat(f, G, n, n); fclose(f);
    Rbound = atoll(argv[3]);
    gso(); set_target(NULL);
    t0 = now(); stop_flag = 0;
    run_enum((double)Rbound + 0.5, 1, visit_N);
    printf("N: R=%lld hit=%lld nodes=%llu secs=%.0f\n", Rbound, nhit, (unsigned long long)nodes, now() - t0);
    return 0;
}

/* ---------- D: 列挙に使う GSO（double の rr, mu）を 16 進の浮動小数点で書き出す（誤差の評価用） ---------- */
static int mode_D(int argc, char **argv) {
    if (argc != 3) die("usage D <入力（T か C の形式、先頭は n と G）>");
    FILE *f = fopen(argv[2], "r"); if (!f) die("input");
    if (fscanf(f, "%d", &n) != 1 || n > MAXN) die("n");
    read_mat(f, G, n, n); fclose(f);
    gso();
    printf("%d\n", n);
    for (int i = 0; i < n; i++) printf("%a\n", rr[i]);
    for (int i = 0; i < n; i++) { for (int j = 0; j < i; j++) printf("%a ", mu[i][j]); printf("\n"); }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) die("mode");
    if (!strcmp(argv[1], "D")) return mode_D(argc, argv);
    if (!strcmp(argv[1], "N")) return mode_N(argc, argv);
    if (!strcmp(argv[1], "T")) return mode_T(argc, argv);
    if (!strcmp(argv[1], "C")) return mode_C(argc, argv);
    die("mode");
    return 1;
}
