/* L112b verification kernels (lattice-collection/lattices/L112b/verification).
 * L112b の検証用の核。
 *
 * canon_*: the canonical form of a class c in F_2^56 (a 56-bit integer, bit i = coordinate i) under the group
 *   S/{+-1} (order 12180): the minimum of c h over all h, and the number of h with c h = c (the stabilizer).
 *   Every element is visited by walking an Euler tour of a spanning tree of the Cayley graph (moves: the two
 *   generators and their inverses), computed by verify.py. Each move acts by 7 byte-table lookups.
 *   F_2^56 の類 c（56 ビット整数）の S/{±1}（位数 12180）軌道の標準形（c h の最小）と固定群の位数。全元を Cayley グラフの
 *   全域木の Euler 巡回路で一度ずつ訪れる（巡回路は verify.py が作る）。
 * maxip_batch: for each w (int16, 64 lanes, zero padded) the maximum of |(w, u)| = |w G u^T| over all u in U
 *   (int8, 64 lanes), in exact integer arithmetic. Also returns max |w G| (the caller checks it is < 2^15).
 *   各 w について、U の全ベクトル u にわたる |(w,u)| の最大を整数演算で。|wG| の最大も返す（< 2^15 を呼び出し側が確かめる）。
 * Compile / コンパイル:  cc -O3 -fopenmp -shared -fPIC -o kernels.so kernels.c   (OpenMP optional / 無くてもよい)
 */
#include <stdint.h>
#include <stdlib.h>

static uint64_t (*TAB)[7][256];
static const uint8_t *TOUR, *FIRST;
static long TL;

void canon_setup(int nmoves, const uint64_t *rows, long tour_len, const uint8_t *tour, const uint8_t *first) {
    TAB = malloc(sizeof(uint64_t) * 7 * 256 * nmoves);
    for (int m = 0; m < nmoves; m++)
        for (int b = 0; b < 7; b++)
            for (int v = 0; v < 256; v++) {
                uint64_t acc = 0;
                for (int k = 0; k < 8; k++)
                    if (v >> k & 1) acc ^= rows[m * 56 + b * 8 + k];
                TAB[m][b][v] = acc;
            }
    TL = tour_len; TOUR = tour; FIRST = first;
}

static inline uint64_t act(int m, uint64_t x) {
    uint64_t (*T)[256] = TAB[m];
    return T[0][x & 255] ^ T[1][(x >> 8) & 255] ^ T[2][(x >> 16) & 255] ^ T[3][(x >> 24) & 255]
         ^ T[4][(x >> 32) & 255] ^ T[5][(x >> 40) & 255] ^ T[6][(x >> 48) & 255];
}

void canon_batch(long n, const uint64_t *in, uint64_t *out_min, uint32_t *out_stab) {
    #pragma omp parallel for schedule(dynamic, 64)
    for (long i = 0; i < n; i++) {
        uint64_t c = in[i], cur = c, best = c;
        uint32_t stab = 1;
        for (long t = 0; t < TL; t++) {
            cur = act(TOUR[t], cur);
            if (cur < best) best = cur;
            if (FIRST[t] && cur == c) stab++;
        }
        if (cur != c) { out_min[i] = 0; out_stab[i] = 0; continue; }   /* tour not closed: error / 巡回路が閉じない: 誤り */
        out_min[i] = best; out_stab[i] = stab;
    }
}

void maxip_batch(const int64_t *G, long m, const int8_t *U, long k, const int16_t *W, int64_t *out_max, int64_t *out_maxwg) {
    #pragma omp parallel for schedule(dynamic, 1)
    for (long t = 0; t < k; t++) {
        int16_t g[64];
        int64_t mwg = 0;
        for (int j = 0; j < 64; j++) g[j] = 0;
        for (int j = 0; j < 56; j++) {
            int64_t s = 0;
            for (int i = 0; i < 56; i++) s += (int64_t)W[t * 64 + i] * G[i * 56 + j];
            if (llabs(s) > mwg) mwg = llabs(s);
            g[j] = (int16_t)s;
        }
        int32_t mx = 0;
        for (long p = 0; p < m; p++) {
            const int8_t *u = U + p * 64;
            int32_t s = 0;
            for (int i = 0; i < 64; i++) s += (int32_t)g[i] * (int32_t)u[i];
            if (s < 0) s = -s;
            if (s > mx) mx = s;
        }
        out_max[t] = mx;
        out_maxwg[t] = mwg;
    }
}
