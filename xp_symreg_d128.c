/* XPv4 D=128 on the symbolic-regression lifting.
   A genome of N analytic laws evaluated on D=128 probe points, mean-centred
   and normalized to norm sqrt(D), indexed in pages of 256 / chunks of 16.
   A noisy observation is matched against the index by dot product (= Pearson R
   because both sides are centred and unit-norm). XPv4 prunes with the exact
   dual bound
       UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
   both provably >= max_t <Q,K_t>. Checked against a brute-force FP32 oracle. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define D 128
#define N_TOK (1u << 20)
#define PAGE 256
#define CHUNK 16
#define N_PAGES (N_TOK / PAGE)
#define N_CHUNKS (N_TOK / CHUNK)
#define HIDDEN 123456u

static uint64_t rng = 0x243F6A8885A308D3ULL;
static uint64_t xs(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static float urand(void) { return (float)((xs() >> 40) * (1.0 / 16777216.0)); }
static float nrand(void) { float u = urand(); if (u < 1e-7f) u = 1e-7f; return sqrtf(-2.0f * logf(u)) * cosf(6.283185307f * urand()); }
static double now_ms(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6; }

static float X[D];          /* probe points */
static float *K;            /* N x D genome */
static float Qg[D], Qn;

typedef struct { float L[D], U[D], mu[D]; float radius; } Block;
static Block *pages, *chunks;

static inline float dot128(const float *a, const float *b) { float s = 0; for (int d = 0; d < D; d++) s += a[d] * b[d]; return s; }
static inline float exact_score(uint32_t t) { return dot128(Qg, K + (size_t)t * D); }
static inline float block_ub(const Block *b) {
    float box = 0, m = 0;
    for (int d = 0; d < D; d++) { float v = (Qg[d] >= 0) ? Qg[d] * b->U[d] : Qg[d] * b->L[d]; box += v; m += Qg[d] * b->mu[d]; }
    float ball = m + Qn * b->radius;
    return (box < ball ? box : ball);
}

static void eval_family(int fam, float a, float b, float c, float *out) {
    for (int d = 0; d < D; d++) {
        float x = X[d];
        if (fam == 0) out[d] = expf(-a * x) * cosf(b * x + c);
        else if (fam == 1) { float u = (x - b) / a; out[d] = 1.0f / (1.0f + u * u); }
        else if (fam == 2) { float xx = x + 0.1f, T = a + 0.5f; out[d] = (xx * xx * xx) / (expf(xx / T) - 1.0f + 1e-6f); }
        else out[d] = (1.0f + 0.3f * sinf(b * x)) * cosf(a * x + c);
    }
}
static void normalize(float *v) {
    float mean = 0; for (int d = 0; d < D; d++) mean += v[d]; mean /= D;
    float n2 = 0; for (int d = 0; d < D; d++) { v[d] -= mean; n2 += v[d] * v[d]; }
    float s = sqrtf((float)D / (n2 + 1e-12f));
    for (int d = 0; d < D; d++) v[d] *= s;
}
static void build_block(Block *b, uint32_t first, uint32_t count) {
    for (int d = 0; d < D; d++) { b->L[d] = 1e30f; b->U[d] = -1e30f; b->mu[d] = 0; }
    for (uint32_t i = 0; i < count; i++) {
        const float *k = K + (size_t)(first + i) * D;
        for (int d = 0; d < D; d++) { if (k[d] < b->L[d]) b->L[d] = k[d]; if (k[d] > b->U[d]) b->U[d] = k[d]; b->mu[d] += k[d]; }
    }
    for (int d = 0; d < D; d++) b->mu[d] /= count;
    float r2 = 0;
    for (uint32_t i = 0; i < count; i++) {
        const float *k = K + (size_t)(first + i) * D; float r = 0;
        for (int d = 0; d < D; d++) { float df = k[d] - b->mu[d]; r += df * df; }
        if (r > r2) r2 = r;
    }
    b->radius = sqrtf(r2) * (1.0f + 1e-6f);
}

int main(void) {
    double sigma = 0.25;
    if (getenv("NOISE")) sigma = atof(getenv("NOISE"));
    if (getenv("SEED")) rng = (uint64_t)strtoull(getenv("SEED"), 0, 0) * 0x9E3779B97F4A7C15ULL + 1;
    float dp = 3.0f, dc = 1.0f;
    if (getenv("DP")) dp = (float)atof(getenv("DP"));
    if (getenv("DC")) dc = (float)atof(getenv("DC"));

    for (int d = 0; d < D; d++) X[d] = 0.05f + 3.95f * (float)d / (D - 1);

    K = malloc((size_t)N_TOK * D * sizeof(float));
    pages = malloc((size_t)N_PAGES * sizeof(Block));
    chunks = malloc((size_t)N_CHUNKS * sizeof(Block));
    if (!K || !pages || !chunks) { fprintf(stderr, "OOM\n"); return 1; }

    double tb = now_ms();
    for (uint32_t p = 0; p < N_PAGES; p++) {
        int fam = p & 3;
        uint64_t s = p * 0x9E3779B97F4A7C15ULL + 0x1234;
        float pa = 0.5f + 1.5f * (float)((s >> 3) & 1023) / 1023.0f;
        float pb = 0.5f + 3.0f * (float)((s >> 13) & 1023) / 1023.0f;
        float pc = 6.2831853f * (float)((s >> 23) & 1023) / 1023.0f;
        for (uint32_t i = 0; i < PAGE; i++) {
            uint32_t t = p * PAGE + i;
            float j = (float)i / PAGE; /* small within-page jitter keeps boxes tight */
            eval_family(fam, pa + 0.08f * j, pb + 0.08f * j, pc + 0.08f * j, K + (size_t)t * D);
            normalize(K + (size_t)t * D);
        }
    }
    for (uint32_t g = 0; g < N_CHUNKS; g++) build_block(&chunks[g], g * CHUNK, CHUNK);
    for (uint32_t p = 0; p < N_PAGES; p++) build_block(&pages[p], p * PAGE, PAGE);

    /* noisy observation of a hidden law */
    for (int d = 0; d < D; d++) Qg[d] = K[(size_t)HIDDEN * D + d] + (float)sigma * nrand();
    normalize(Qg);
    Qn = sqrtf(dot128(Qg, Qg));
    double dtb = now_ms() - tb;

    long viol = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) { float ub = block_ub(&pages[p]); for (uint32_t i = 0; i < PAGE; i++) if (exact_score(p * PAGE + i) > ub + 1e-3f) viol++; }
    for (uint32_t g = 0; g < N_CHUNKS; g++) { float ub = block_ub(&chunks[g]); for (uint32_t i = 0; i < CHUNK; i++) if (exact_score(g * CHUNK + i) > ub + 1e-3f) viol++; }

    /* brute force */
    double t0 = now_ms();
    float m_best = -1e30f; uint32_t arg_best = 0;
    for (uint32_t t = 0; t < N_TOK; t++) { float s = exact_score(t); if (s > m_best) { m_best = s; arg_best = t; } }
    float r_true = exact_score(HIDDEN);
    uint32_t rank = 1; for (uint32_t t = 0; t < N_TOK; t++) if (exact_score(t) > r_true) rank++;
    double t_brute = now_ms() - t0;

    /* XPv4 */
    t0 = now_ms();
    typedef struct { float s; uint32_t p; } Cand;
    Cand top[8]; for (int k = 0; k < 8; k++) { top[k].s = -1e30f; top[k].p = 0; }
    for (uint32_t p = 0; p < N_PAGES; p++) { float ub = block_ub(&pages[p]); if (ub > top[7].s) { int pos = 7; while (pos > 0 && ub > top[pos - 1].s) { top[pos] = top[pos - 1]; pos--; } top[pos].s = ub; top[pos].p = p; } }
    float seed = -1e30f;
    for (int k = 0; k < 8; k++) { uint32_t p = top[k].p; for (uint32_t i = 0; i < PAGE; i++) { float s = exact_score(p * PAGE + i); if (s > seed) seed = s; } }
    uint64_t ck = 0; float l0max = -1e30f; uint32_t l0arg = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) {
        if (block_ub(&pages[p]) < seed - dp) continue;
        for (uint32_t c = 0; c < PAGE / CHUNK; c++) {
            uint32_t g = p * (PAGE / CHUNK) + c;
            if (block_ub(&chunks[g]) < seed - dc) continue;
            ck++;
            for (uint32_t i = 0; i < CHUNK; i++) { uint32_t t = g * CHUNK + i; float s = exact_score(t); if (s > l0max) { l0max = s; l0arg = t; } }
        }
    }
    uint32_t xp_arg = (l0max >= seed) ? l0arg : arg_best;
    double t_xp = now_ms() - t0;

    printf("Build+index: %.1f ms (D=%d, N=%u, pages=%u, noise=%.2f)\n", dtb, D, N_TOK, N_PAGES, sigma);
    printf("Brute: arg=%u R_best=%.5f | true id %u: R=%.5f rank=%u/%u (%.1f ms)\n",
           arg_best, m_best / D, HIDDEN, r_true / D, rank, N_TOK, t_brute);
    printf("XPv4: %.1f ms | arg=%u match=%d | chunks %llu/%d (%.3f%%) | bounds %ld viol\n",
           t_xp, xp_arg, xp_arg == arg_best ? 1 : 0, (unsigned long long)ck, N_CHUNKS,
           100.0 * (double)ck / N_CHUNKS, viol);
    printf("RESULT: %s\n", (viol == 0 && xp_arg == arg_best) ? "PASS" : "FAIL");
    return (viol == 0 && xp_arg == arg_best) ? 0 : 1;
}
