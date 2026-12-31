// max_u |<a_w, v_u>| over all v_u, for int16 rows a_w (pairs packed in int32) and v_u packed in blocks of 16 lanes x 28
// int16 pairs; exact in int32 (AVX-512 VNNI vpdpwssd). The product matrix is never formed; V is tiled to stay in L2.
#include <immintrin.h>
#include <stdint.h>
#define P 28
#define WB 12
#define VCH 512      /* blocks of 16 vectors per V chunk: 512*28*64 B = 896 KiB */
#define WT 1200      /* rows per task (multiple of WB) */
void maxinner(const int32_t *a, int64_t m, const int32_t *vp, int64_t nblk, int32_t *out) {
  #pragma omp parallel for schedule(dynamic,1)
  for (int64_t t0 = 0; t0 < m; t0 += WT) {
    int64_t t1 = t0 + WT < m ? t0 + WT : m;
    __m512i mxs[WT];
    for (int64_t i = 0; i < t1 - t0; i++) mxs[i] = _mm512_setzero_si512();
    for (int64_t c0 = 0; c0 < nblk; c0 += VCH) {
      int64_t c1 = c0 + VCH < nblk ? c0 + VCH : nblk;
      for (int64_t w0 = t0; w0 < t1; w0 += WB) {
        __m512i mx[WB];
        for (int j = 0; j < WB; j++) mx[j] = mxs[w0 - t0 + j];
        for (int64_t b = c0; b < c1; b++) {
          const __m512i *V = (const __m512i *)(vp + b * P * 16);
          __m512i acc[WB];
          for (int j = 0; j < WB; j++) acc[j] = _mm512_setzero_si512();
          for (int p = 0; p < P; p++) {
            __m512i v = _mm512_load_si512(V + p);
            for (int j = 0; j < WB; j++)
              acc[j] = _mm512_dpwssd_epi32(acc[j], v, _mm512_set1_epi32(a[(w0 + j) * P + p]));
          }
          for (int j = 0; j < WB; j++) mx[j] = _mm512_max_epi32(mx[j], _mm512_abs_epi32(acc[j]));
        }
        for (int j = 0; j < WB; j++) mxs[w0 - t0 + j] = mx[j];
      }
    }
    for (int64_t i = 0; i < t1 - t0; i++) out[t0 + i] = _mm512_reduce_max_epi32(mxs[i]);
  }
}
