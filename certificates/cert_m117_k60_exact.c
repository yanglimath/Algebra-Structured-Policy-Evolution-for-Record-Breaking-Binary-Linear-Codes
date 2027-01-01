/*
 * 100% EXACT, ZERO-GAP, MULTI-CORE DETERMINISTIC CERTIFIER for [234, 60, >=60]_2
 * (F_{r,2}(117), doubly-even, T-invariant, all 18 T^9-orbits even-parity,
 *  all 4-tuples rank 48, all 5-tuples rank 60).
 *
 * Proof theorem:
 *   Let 0 != c in C have wt(c) <= target (default 56; since 4 | wt(c), no wt<=56 => d >= 60).
 *   Let w_i = wt(c|_{O_i}) in {0,2,...,12}, z=#{w_i=0}, t=#{w_i=2}, f=#{w_i>=4}.
 *   z+t+f = 18 and 2t+4f <= 56  ==>  2z + t >= 8.
 *   Therefore at least one exact case holds:
 *     Case 0 (z >= 4)      : 4 zeros (340 Z_9-orbit reps, 4095 nonzero nullspace words each)
 *     Case 1 (z=3, t >= 2) : 3 zeros + 2 twos (952 Z_9-orbit reps x 10 x 6 x 78)
 *     Case 2 (z=2, t >= 4) : 2 zeros (17 Z_9-orbit reps) x C(16,4,3)=270 x 6 x 78^2
 *     Case 3 (z=1, t >= 6) : 1 zero  (2  Z_9-orbit reps: 0,9) x C(17,6,4)=400 x 6 x 78^3
 *     Case 4 (z=0, t >= 8) : 8 twos  => Z_9 C(18,8,5)=53 x 6 x 78^4
 *   (When testing target=56, ANY codeword of wt <= 56 triggers FAIL immediately with witness!)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <time.h>

static int m_len = 117;
static int ORBS[18][13];
static uint64_t G0[60][4];

static int n_r4, R4[400][4];
static int n_r5, R5[1000][5];
static int n_r2, R2[20][2];
static int n_c16, C16[400][3];
static int n_c17, C17[600][4];
static int n_c8, C8[100][5];

// Pair table for 78 weight-2 patterns in Z_13
static uint8_t PAIR_P[78], PAIR_Q[78];
static int TARGET = 56;
static int NTHREADS = 8;

static inline int wt234(const uint64_t v[4]) {
    return __builtin_popcountll(v[0]) + __builtin_popcountll(v[1])
         + __builtin_popcountll(v[2]) + __builtin_popcountll(v[3]);
}
static inline void xor4(uint64_t out[4], const uint64_t a[4], const uint64_t b[4]) {
    out[0] = a[0]^b[0]; out[1] = a[1]^b[1]; out[2] = a[2]^b[2]; out[3] = a[3]^b[3];
}
static inline int get_bit(const uint64_t v[4], int c) {
    return (int)((v[c >> 6] >> (c & 63)) & 1ULL);
}

// Compute unique even-parity basis B[5][12][4] for a 5-tuple S (asserts rank == 60!).
// B[bi][p] has bit p=1 and bit 12=1 in block S[bi], and 0 at all other 63 cols of S!
static int build_B5(const int S[5], uint64_t B[5][12][4]) {
    uint64_t mat[60][4];
    int cols[60];
    for (int bi = 0; bi < 5; bi++) {
        for (int p = 0; p < 12; p++) cols[bi*12 + p] = ORBS[S[bi]][p];
    }
    for (int r = 0; r < 60; r++) {
        for (int w = 0; w < 4; w++) mat[r][w] = G0[r][w];
    }
    for (int i = 0; i < 60; i++) {
        int col = cols[i];
        int piv = -1;
        for (int p = i; p < 60; p++) if (get_bit(mat[p], col)) { piv = p; break; }
        if (piv < 0) return -1;
        if (piv != i) {
            for (int w = 0; w < 4; w++) { uint64_t t = mat[i][w]; mat[i][w] = mat[piv][w]; mat[piv][w] = t; }
        }
        for (int p = 0; p < 60; p++) {
            if (p != i && get_bit(mat[p], col)) xor4(mat[p], mat[p], mat[i]);
        }
    }
    for (int bi = 0; bi < 5; bi++) {
        for (int p = 0; p < 12; p++) {
            for (int w = 0; w < 4; w++) B[bi][p][w] = mat[bi*12 + p][w];
        }
    }
    return 0;
}

// Build W[5][78][4] from B[5][12][4]: weight-2 codeword with support {p, q} in block bi
static void build_W5(const uint64_t B[5][12][4], uint64_t W[5][78][4]) {
    for (int bi = 0; bi < 5; bi++) {
        for (int idx = 0; idx < 78; idx++) {
            int p = PAIR_P[idx], q = PAIR_Q[idx];
            if (q < 12) xor4(W[bi][idx], B[bi][p], B[bi][q]);
            else { for (int w = 0; w < 4; w++) W[bi][idx][w] = B[bi][p][w]; }
        }
    }
}

// Global atomic-ish result state
static volatile int g_found = 0;
static int g_minw_all = 234;
static pthread_mutex_t g_mtx = PTHREAD_MUTEX_INITIALIZER;
static char g_witness[256];

static void record_hit(int w, const uint64_t v[4], const char *tag) {
    pthread_mutex_lock(&g_mtx);
    if (w < g_minw_all) g_minw_all = w;
    if (w <= TARGET && !g_found) {
        g_found = 1;
        snprintf(g_witness, sizeof(g_witness), "HIT %s wt=%d", tag, w);
        (void)v;
    }
    pthread_mutex_unlock(&g_mtx);
}

static void update_min(int w) {
    pthread_mutex_lock(&g_mtx);
    if (w < g_minw_all) g_minw_all = w;
    pthread_mutex_unlock(&g_mtx);
}

// Case 0: 4-tuple zeros (rank 48, nullity 12 -> 4095 nonzero words!)
static uint64_t run_case0(void) {
    uint64_t leaves = 0;
    for (int ti = 0; ti < n_r4; ti++) {
        uint64_t mat[60][4];
        for (int r = 0; r < 60; r++) for (int w = 0; w < 4; w++) mat[r][w] = G0[r][w];
        int used = 0;
        for (int bi = 0; bi < 4; bi++) {
            for (int p = 0; p < 12; p++) {
                int col = ORBS[R4[ti][bi]][p];
                int piv = -1;
                for (int r = used; r < 60; r++) if (get_bit(mat[r], col)) { piv = r; break; }
                if (piv < 0) { fprintf(stderr, "RANK ERR case0 ti=%d\n", ti); exit(2); }
                if (piv != used) { for (int w = 0; w < 4; w++) { uint64_t t = mat[used][w]; mat[used][w] = mat[piv][w]; mat[piv][w] = t; } }
                for (int r = 0; r < 60; r++) if (r != used && get_bit(mat[r], col)) xor4(mat[r], mat[r], mat[used]);
                used++;
            }
        }
        if (used != 48) { fprintf(stderr, "RANK!=48 case0\n"); exit(2); }
        uint64_t nullb[12][4];
        for (int i = 0; i < 12; i++) for (int w = 0; w < 4; w++) nullb[i][w] = mat[48 + i][w];
        int loc_min = 234;
        uint64_t cur[4] = {0,0,0,0};
        uint32_t prev_g = 0;
        for (uint32_t m = 1; m < 4096; m++) {
            uint32_t g = m ^ (m >> 1);
            int bit = __builtin_ctz(g ^ prev_g);
            prev_g = g;
            cur[0]^=nullb[bit][0]; cur[1]^=nullb[bit][1]; cur[2]^=nullb[bit][2]; cur[3]^=nullb[bit][3];
            int w = wt234(cur);
            if (w < loc_min) loc_min = w;
            if (w <= TARGET) record_hit(w, cur, "CASE0");
            leaves++;
        }
        update_min(loc_min);
    }
    return leaves;
}

// Case 1: 952 x 10 x 6 x 78
static uint64_t run_case1(void) {
    uint64_t leaves = 0;
    int loc_min = 234;
    for (int ti = 0; ti < n_r5; ti++) {
        uint64_t B[5][12][4], W[5][78][4];
        if (build_B5(R5[ti], B) != 0) { fprintf(stderr, "RANK ERR case1 ti=%d\n", ti); exit(2); }
        build_W5(B, W);
        for (int a = 0; a < 5; a++) {
            for (int b = a + 1; b < 5; b++) {
                for (int d = 0; d < 6; d++) { // indices 0..5 correspond to {0,1}..{0,6}
                    const uint64_t *va = W[a][d];
                    for (int ib = 0; ib < 78; ib++) {
                        uint64_t c0=va[0]^W[b][ib][0], c1=va[1]^W[b][ib][1], c2=va[2]^W[b][ib][2], c3=va[3]^W[b][ib][3];
                        int w = __builtin_popcountll(c0)+__builtin_popcountll(c1)+__builtin_popcountll(c2)+__builtin_popcountll(c3);
                        if (w < loc_min) loc_min = w;
                        if (w <= TARGET) { uint64_t cv[4]={c0,c1,c2,c3}; record_hit(w, cv, "CASE1"); }
                        leaves++;
                    }
                }
            }
        }
    }
    update_min(loc_min);
    return leaves;
}

// Case 2: 17 zero-pairs x 270 x 6 x 78^2
static uint64_t run_case2(void) {
    uint64_t leaves = 0;
    int loc_min = 234;
    for (int zi = 0; zi < n_r2; zi++) {
        int z0 = R2[zi][0], z1 = R2[zi][1];
        int rem[16], rp = 0;
        for (int x = 0; x < 18; x++) if (x != z0 && x != z1) rem[rp++] = x;
        for (int ci = 0; ci < n_c16; ci++) {
            int S[5] = {rem[C16[ci][0]], rem[C16[ci][1]], rem[C16[ci][2]], z0, z1};
            uint64_t B[5][12][4], W[5][78][4];
            if (build_B5(S, B) != 0) { fprintf(stderr, "RANK ERR case2\n"); exit(2); }
            build_W5(B, W);
            for (int d = 0; d < 6; d++) {
                uint64_t a0=W[0][d][0], a1=W[0][d][1], a2=W[0][d][2], a3=W[0][d][3];
                for (int i1 = 0; i1 < 78; i1++) {
                    uint64_t b0=a0^W[1][i1][0], b1=a1^W[1][i1][1], b2=a2^W[1][i1][2], b3=a3^W[1][i1][3];
                    for (int i2 = 0; i2 < 78; i2++) {
                        int w = __builtin_popcountll(b0^W[2][i2][0]) + __builtin_popcountll(b1^W[2][i2][1])
                              + __builtin_popcountll(b2^W[2][i2][2]) + __builtin_popcountll(b3^W[2][i2][3]);
                        if (w < loc_min) loc_min = w;
                        if (w <= TARGET) { uint64_t cv[4]={b0^W[2][i2][0],b1^W[2][i2][1],b2^W[2][i2][2],b3^W[2][i2][3]}; record_hit(w, cv, "CASE2"); }
                    }
                    leaves += 78;
                }
            }
        }
    }
    update_min(loc_min);
    return leaves;
}

// Worker for Case 3 (800 tasks = 2 single-zeros x 400 C(17,6,4))
typedef struct { int tid; uint64_t leaves; } WorkArg;
static void *worker_case3(void *arg) {
    WorkArg *wa = (WorkArg *)arg;
    uint64_t leaves = 0;
    int loc_min = 234;
    int total = 2 * n_c17;
    for (int job = wa->tid; job < total; job += NTHREADS) {
        if (g_found) break;
        int z0 = (job < n_c17) ? 0 : 9;
        int ci = job % n_c17;
        int rem[17], rp = 0;
        for (int x = 0; x < 18; x++) if (x != z0) rem[rp++] = x;
        int S[5] = {rem[C17[ci][0]], rem[C17[ci][1]], rem[C17[ci][2]], rem[C17[ci][3]], z0};
        uint64_t B[5][12][4], W[5][78][4];
        if (build_B5(S, B) != 0) { fprintf(stderr, "RANK ERR case3\n"); exit(2); }
        build_W5(B, W);
        for (int d = 0; d < 6; d++) {
            uint64_t a0=W[0][d][0], a1=W[0][d][1], a2=W[0][d][2], a3=W[0][d][3];
            for (int i1 = 0; i1 < 78; i1++) {
                uint64_t b0=a0^W[1][i1][0], b1=a1^W[1][i1][1], b2=a2^W[1][i1][2], b3=a3^W[1][i1][3];
                for (int i2 = 0; i2 < 78; i2++) {
                    uint64_t c0=b0^W[2][i2][0], c1=b1^W[2][i2][1], c2=b2^W[2][i2][2], c3=b3^W[2][i2][3];
                    for (int i3 = 0; i3 < 78; i3++) {
                        int w = __builtin_popcountll(c0^W[3][i3][0]) + __builtin_popcountll(c1^W[3][i3][1])
                              + __builtin_popcountll(c2^W[3][i3][2]) + __builtin_popcountll(c3^W[3][i3][3]);
                        if (w < loc_min) loc_min = w;
                        if (w <= TARGET) {
                            uint64_t cv[4]={c0^W[3][i3][0],c1^W[3][i3][1],c2^W[3][i3][2],c3^W[3][i3][3]};
                            record_hit(w, cv, "CASE3");
                        }
                    }
                    leaves += 78;
                }
            }
        }
    }
    update_min(loc_min);
    wa->leaves = leaves;
    return NULL;
}

// Worker for Case 4 (n_c8 * 6 tasks!)
static void *worker_case4(void *arg) {
    WorkArg *wa = (WorkArg *)arg;
    uint64_t leaves = 0;
    int loc_min = 234;
    int total = n_c8 * 6;
    for (int job = wa->tid; job < total; job += NTHREADS) {
        if (g_found) break;
        int ci = job / 6;
        int d = job % 6;
        int S[5] = {C8[ci][0], C8[ci][1], C8[ci][2], C8[ci][3], C8[ci][4]};
        uint64_t B[5][12][4], W[5][78][4];
        if (build_B5(S, B) != 0) { fprintf(stderr, "RANK ERR case4\n"); exit(2); }
        build_W5(B, W);
        uint64_t a0=W[0][d][0], a1=W[0][d][1], a2=W[0][d][2], a3=W[0][d][3];
        for (int i1 = 0; i1 < 78; i1++) {
            uint64_t b0=a0^W[1][i1][0], b1=a1^W[1][i1][1], b2=a2^W[1][i1][2], b3=a3^W[1][i1][3];
            for (int i2 = 0; i2 < 78; i2++) {
                uint64_t c0=b0^W[2][i2][0], c1=b1^W[2][i2][1], c2=b2^W[2][i2][2], c3=b3^W[2][i2][3];
                for (int i3 = 0; i3 < 78; i3++) {
                    uint64_t e0=c0^W[3][i3][0], e1=c1^W[3][i3][1], e2=c2^W[3][i3][2], e3=c3^W[3][i3][3];
                    for (int i4 = 0; i4 < 78; i4++) {
                        int w = __builtin_popcountll(e0^W[4][i4][0]) + __builtin_popcountll(e1^W[4][i4][1])
                              + __builtin_popcountll(e2^W[4][i4][2]) + __builtin_popcountll(e3^W[4][i4][3]);
                        if (w < loc_min) loc_min = w;
                        if (w <= TARGET) {
                            uint64_t cv[4]={e0^W[4][i4][0],e1^W[4][i4][1],e2^W[4][i4][2],e3^W[4][i4][3]};
                            record_hit(w, cv, "CASE4");
                        }
                    }
                    leaves += 78;
                }
            }
        }
    }
    update_min(loc_min);
    wa->leaves = leaves;
    return NULL;
}

static double now_s(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec * 1e-9;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s covers.tbl G_60x234.txt [target=56] [threads=8]\n", argv[0]); return 1; }
    if (argc >= 4) TARGET = atoi(argv[3]);
    if (argc >= 5) NTHREADS = atoi(argv[4]);

    // Build T^9 orbits
    for (int r = 0; r < 9; r++) {
        for (int t = 0; t < 13; t++) {
            ORBS[r][t] = (r + 9*t) % 117;
            ORBS[9 + r][t] = 117 + (r + 9*t) % 117;
        }
    }
    // Build 78 pairs: PUT {0,1}..{0,6} FIRST (indices 0..5)!!
    int idx = 0;
    for (int d = 1; d <= 6; d++) { PAIR_P[idx] = 0; PAIR_Q[idx] = (uint8_t)d; idx++; }
    for (int p = 0; p < 13; p++) {
        for (int q = p + 1; q < 13; q++) {
            if (p == 0 && q <= 6) continue;
            PAIR_P[idx] = (uint8_t)p; PAIR_Q[idx] = (uint8_t)q; idx++;
        }
    }
    if (idx != 78) { fprintf(stderr, "pair idx=%d\n", idx); return 1; }

    // Load covering tables
    FILE *fc = fopen(argv[1], "r");
    if (!fc) { perror("covers"); return 1; }
    if (fscanf(fc, "%d", &n_r4) != 1) return 1;
    for (int i = 0; i < n_r4; i++) for (int j = 0; j < 4; j++) fscanf(fc, "%d", &R4[i][j]);
    if (fscanf(fc, "%d", &n_r5) != 1) return 1;
    for (int i = 0; i < n_r5; i++) for (int j = 0; j < 5; j++) fscanf(fc, "%d", &R5[i][j]);
    if (fscanf(fc, "%d", &n_r2) != 1) return 1;
    for (int i = 0; i < n_r2; i++) for (int j = 0; j < 2; j++) fscanf(fc, "%d", &R2[i][j]);
    if (fscanf(fc, "%d", &n_c16) != 1) return 1;
    for (int i = 0; i < n_c16; i++) for (int j = 0; j < 3; j++) fscanf(fc, "%d", &C16[i][j]);
    if (fscanf(fc, "%d", &n_c17) != 1) return 1;
    for (int i = 0; i < n_c17; i++) for (int j = 0; j < 4; j++) fscanf(fc, "%d", &C17[i][j]);
    if (fscanf(fc, "%d", &n_c8) != 1) return 1;
    for (int i = 0; i < n_c8; i++) for (int j = 0; j < 5; j++) fscanf(fc, "%d", &C8[i][j]);
    fclose(fc);

    // Load G (60 x 234)
    FILE *fg = fopen(argv[2], "r");
    if (!fg) { perror("G"); return 1; }
    char line[512];
    for (int r = 0; r < 60; r++) {
        if (!fgets(line, sizeof(line), fg) || strlen(line) < 234) { fprintf(stderr, "bad G line %d\n", r); return 1; }
        G0[r][0] = G0[r][1] = G0[r][2] = G0[r][3] = 0;
        for (int c = 0; c < 234; c++) if (line[c] == '1') G0[r][c >> 6] |= (1ULL << (c & 63));
    }
    fclose(fg);

    double t0 = now_s();
    uint64_t l0 = run_case0();
    printf("Case0 (z>=4):     leaves=%14llu minw=%d found=%d (%.2fs)\n", (unsigned long long)l0, g_minw_all, g_found, now_s()-t0);
    fflush(stdout);
    if (g_found) { printf("FAIL %s\n", g_witness); return 2; }

    double t1 = now_s();
    uint64_t l1 = run_case1();
    printf("Case1 (z=3,t>=2): leaves=%14llu minw=%d found=%d (%.2fs)\n", (unsigned long long)l1, g_minw_all, g_found, now_s()-t1);
    fflush(stdout);
    if (g_found) { printf("FAIL %s\n", g_witness); return 2; }

    double t2 = now_s();
    uint64_t l2 = run_case2();
    printf("Case2 (z=2,t>=4): leaves=%14llu minw=%d found=%d (%.2fs)\n", (unsigned long long)l2, g_minw_all, g_found, now_s()-t2);
    fflush(stdout);
    if (g_found) { printf("FAIL %s\n", g_witness); return 2; }

    pthread_t th[32]; WorkArg wa[32];
    double t3 = now_s();
    for (int i = 0; i < NTHREADS; i++) { wa[i].tid = i; wa[i].leaves = 0; pthread_create(&th[i], NULL, worker_case3, &wa[i]); }
    uint64_t l3 = 0;
    for (int i = 0; i < NTHREADS; i++) { pthread_join(th[i], NULL); l3 += wa[i].leaves; }
    printf("Case3 (z=1,t>=6): leaves=%14llu minw=%d found=%d (%.2fs)\n", (unsigned long long)l3, g_minw_all, g_found, now_s()-t3);
    fflush(stdout);
    if (g_found) { printf("FAIL %s\n", g_witness); return 2; }

    double t4 = now_s();
    for (int i = 0; i < NTHREADS; i++) { wa[i].tid = i; wa[i].leaves = 0; pthread_create(&th[i], NULL, worker_case4, &wa[i]); }
    uint64_t l4 = 0;
    for (int i = 0; i < NTHREADS; i++) { pthread_join(th[i], NULL); l4 += wa[i].leaves; }
    printf("Case4 (z=0,t>=8): leaves=%14llu minw=%d found=%d (%.2fs)\n", (unsigned long long)l4, g_minw_all, g_found, now_s()-t4);
    fflush(stdout);
    if (g_found) { printf("FAIL %s\n", g_witness); return 2; }

    uint64_t grand = l0 + l1 + l2 + l3 + l4;
    uint64_t expected = 1392300ULL + 4455360ULL + 167553360ULL + 2277849600ULL + 11770787808ULL;
    printf("DONE grand=%llu expected=%llu exact_match=%s minw_seen=%d elapsed=%.2fs\n",
           (unsigned long long)grand, (unsigned long long)expected,
           (grand == expected ? "YES" : "NO"), g_minw_all, now_s()-t0);
    if (grand != expected) return 3;
    printf("CERTIFIED: [234, 60, >=%d]_2 (EXACT ZERO-GAP!)\n", (TARGET + 4));
    return 0;
}
