/*
 * v3 100%-UNIFORM, ZERO-DIVERGENCE, 100%-EXACT, ZERO-GAP CUDA CERTIFIER
 * Target: M73_l3_t76 = [219, 63, 52]_2 (4,636,208,025,361 Burnside canonical patterns)
 *
 * Key algorithmic upgrade over v1/v2 (eliminates ALL tail imbalance!):
 *   By Vandermonde's identity, split tail [t0 .. 62] (rem bits) into:
 *     L = [t0 .. t0+nL-1] (nL = rem/2 <= 30)  and  R = [t0+nL .. 62] (nR = rem - nL <= 30).
 *   For every (wL, wR) with wL + wR = w_rem:
 *     C(rem, w_rem) = sum C(nL, wL) * C(nR, wR).
 *   We put the LARGER side on the GPU grid via exact lex-order combinatorial unranking
 *   (d_C[31][14] in __constant__ memory) and enumerate the SMALLER side inside every thread
 *   with ZERO divergence: ALL 32 threads in every warp run the EXACT same loop length!
 *   - ZERO branch and ZERO atomic inside the inner loop (branchless IMNMX local min).
 *   - Warp-level reduction (__shfl_down_sync) for leaf counting & min weight.
 *   - Chunked launches (<= 4,194,304 threads/launch) so even C(30,11)=54.6M never overflows.
 *   - Built-in CPU unranking bijection test + GPU SELF-TEST (j=5,v=1,p=0,wr=1 -> leaves=45,minw=60,found=1).
 *   - Verifies exact grand_leaves == 4,636,208,025,361!
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <cuda_runtime.h>

#define CHECK_CUDA(call) do { \
    cudaError_t _e = (call); \
    if (_e != cudaSuccess) { \
        fprintf(stderr, "CUDA ERROR at %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(_e)); \
        exit(9); \
    } \
} while (0)

__constant__ uint64_t d_P[63][3];
__constant__ uint64_t d_C7[21][3];
__constant__ uint64_t d_C[32][15];

static uint64_t h_C[32][15];
static uint64_t h_C64[64][15];

__device__ unsigned long long d_leaves = 0;
__device__ int d_minw = 219;
__device__ int d_found = 0;

static void init_binom() {
    memset(h_C, 0, sizeof(h_C));
    memset(h_C64, 0, sizeof(h_C64));
    for (int n = 0; n < 32; n++) {
        h_C[n][0] = 1ULL;
        for (int k = 1; k < 15 && k <= n; k++) {
            h_C[n][k] = h_C[n - 1][k - 1] + h_C[n - 1][k];
        }
    }
    for (int n = 0; n < 64; n++) {
        h_C64[n][0] = 1ULL;
        for (int k = 1; k < 15 && k <= n; k++) {
            h_C64[n][k] = h_C64[n - 1][k - 1] + h_C64[n - 1][k];
        }
    }
}

__device__ __forceinline__ void unrank_xor(
    uint64_t rank, int n, int k, int base_idx,
    uint64_t &b0, uint64_t &b1, uint64_t &b2
) {
    int x = 0;
    for (int i = 0; i < k; i++) {
        for (;;) {
            uint64_t cnt = d_C[n - 1 - x][k - 1 - i];
            if (rank < cnt) {
                int pos = base_idx + x;
                b0 ^= d_P[pos][0];
                b1 ^= d_P[pos][1];
                b2 ^= d_P[pos][2];
                x++;
                break;
            }
            rank -= cnt;
            x++;
        }
    }
}

__device__ __forceinline__ void upd_min(uint64_t b0, uint64_t b1, uint64_t b2, int bw, int &loc_min) {
    int w = __popcll(b0) + __popcll(b1) + __popcll(b2) + bw;
    loc_min = (w < loc_min) ? w : loc_min;
}

__device__ __forceinline__ void enum_range(
    int base_idx, int n, int k,
    uint64_t b0, uint64_t b1, uint64_t b2, int bw,
    unsigned long long &lc, int &loc_min
) {
    int end = base_idx + n;
    if (k == 0) {
        lc++;
        upd_min(b0, b1, b2, bw, loc_min);
        return;
    }
    if (k == 1) {
        lc += (unsigned long long)n;
        for (int i = base_idx; i < end; i++) {
            upd_min(b0 ^ d_P[i][0], b1 ^ d_P[i][1], b2 ^ d_P[i][2], bw, loc_min);
        }
        return;
    }
    int n_outer = k - 1;
    uint8_t idx[14];
    uint64_t s0[14], s1[14], s2[14];
    int d = 0;
    idx[0] = (uint8_t)base_idx;
    while (d >= 0) {
        if (idx[d] > end - (k - d)) {
            d--;
            if (d >= 0) idx[d]++;
            continue;
        }
        int cur = idx[d];
        uint64_t p0 = (d == 0 ? b0 : s0[d - 1]) ^ d_P[cur][0];
        uint64_t p1 = (d == 0 ? b1 : s1[d - 1]) ^ d_P[cur][1];
        uint64_t p2 = (d == 0 ? b2 : s2[d - 1]) ^ d_P[cur][2];
        if (d == n_outer - 1) {
            int j0 = cur + 1;
            lc += (unsigned long long)(end - j0);
            for (int j = j0; j < end; j++) {
                upd_min(p0 ^ d_P[j][0], p1 ^ d_P[j][1], p2 ^ d_P[j][2], bw, loc_min);
            }
            idx[d]++;
        } else {
            s0[d] = p0; s1[d] = p1; s2[d] = p2;
            idx[d + 1] = (uint8_t)(cur + 1);
            d++;
        }
    }
}

__device__ __forceinline__ void warp_reduce_commit(unsigned long long lc, int loc_min, int target) {
    unsigned mask = 0xffffffffU;
    for (int off = 16; off > 0; off >>= 1) {
        lc += __shfl_down_sync(mask, lc, off);
        int om = __shfl_down_sync(mask, loc_min, off);
        if (om < loc_min) loc_min = om;
    }
    if ((threadIdx.x & 31) == 0) {
        if (lc) atomicAdd(&d_leaves, lc);
        if (loc_min < 219) atomicMin(&d_minw, loc_min);
        if (loc_min <= target) atomicExch(&d_found, 1);
    }
}

// Uniform Vandermonde kernel: EVERY thread executes exact same (n_in, k_in) loop!
__global__ void kernel_vandermonde(
    const uint32_t *pref, int n_pref, int j, int v_kind, int p_cnt, int w_rem,
    int base_out, int n_out, int k_out, uint64_t c_out,
    int base_in, int n_in, int k_in,
    uint64_t tid_offset, uint64_t chunk_threads, int target
) {
    uint64_t ltid = (uint64_t)blockIdx.x * blockDim.x + threadIdx.x;
    unsigned long long lc = 0;
    int loc_min = 219;
    if (ltid < chunk_threads) {
        uint64_t gtid = tid_offset + ltid;
        int ip = (int)(gtid / c_out);
        uint64_t rk = gtid - (uint64_t)ip * c_out;

        uint32_t pm = pref[ip];
        uint64_t b0 = 0, b1 = 0, b2 = 0;
        while (pm) {
            int c = __ffs(pm) - 1;
            b0 ^= d_C7[c][0]; b1 ^= d_C7[c][1]; b2 ^= d_C7[c][2];
            pm &= pm - 1;
        }
        int base = 3 * j;
        if (v_kind == 1) {
            b0 ^= d_P[base][0]; b1 ^= d_P[base][1]; b2 ^= d_P[base][2];
        } else {
            b0 ^= d_P[base][0] ^ d_P[base + 1][0];
            b1 ^= d_P[base][1] ^ d_P[base + 1][1];
            b2 ^= d_P[base][2] ^ d_P[base + 1][2];
        }
        unrank_xor(rk, n_out, k_out, base_out, b0, b1, b2);
        int bw = 3 * p_cnt + v_kind + w_rem;
        enum_range(base_in, n_in, k_in, b0, b1, b2, bw, lc, loc_min);
    }
    warp_reduce_commit(lc, loc_min, target);
}

__global__ void kernel_fixed_only(const uint32_t *pref, int n_pref, int target) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    unsigned long long lc = 0;
    int loc_min = 219;
    if (tid < n_pref) {
        uint32_t pm = pref[tid];
        uint64_t b0 = 0, b1 = 0, b2 = 0;
        int pc = __popc(pm);
        while (pm) {
            int c = __ffs(pm) - 1;
            b0 ^= d_C7[c][0]; b1 ^= d_C7[c][1]; b2 ^= d_C7[c][2];
            pm &= pm - 1;
        }
        lc = 1ULL;
        upd_min(b0, b1, b2, 3 * pc, loc_min);
    }
    warp_reduce_commit(lc, loc_min, target);
}

static uint32_t next_comb(uint32_t x) {
    uint32_t c = x & (~x + 1);
    uint32_t r = x + c;
    return (((r ^ x) >> 2) / c) | r;
}

static int gen_combs(int n, int k, uint32_t *out) {
    if (k == 0) { out[0] = 0U; return 1; }
    int cnt = 0;
    uint32_t v = (1U << k) - 1;
    while (v < (1U << n)) { out[cnt++] = v; v = next_comb(v); }
    return cnt;
}

// Host-side check that unrank produces all C(n,k) distinct bitmasks
static int test_host_unrank(int n, int k) {
    uint64_t tot = h_C[n][k];
    int sz = (1 << n);
    uint8_t *seen = (uint8_t*)calloc(sz, 1);
    if (!seen) return 0;
    for (uint64_t r = 0; r < tot; r++) {
        uint64_t rk = r;
        int x = 0;
        uint32_t m = 0;
        for (int i = 0; i < k; i++) {
            for (;;) {
                uint64_t cnt = h_C[n - 1 - x][k - 1 - i];
                if (rk < cnt) { m |= (1U << x); x++; break; }
                rk -= cnt; x++;
            }
        }
        if (__builtin_popcount(m) != k || seen[m]) { free(seen); return 0; }
        seen[m] = 1;
    }
    free(seen);
    return 1;
}

static int launch_vandermonde_pair(
    uint32_t *d_pref, int np, int j, int vk, int p, int wr,
    int b_out, int n_out, int k_out, uint64_t c_out,
    int b_in, int n_in, int k_in, uint64_t c_in,
    int target, unsigned long long *out_leaves, int *out_min, int *out_found
) {
    uint64_t tot_threads = (uint64_t)np * c_out;
    uint64_t expected_l = tot_threads * c_in;
    // Choose chunk size so grid stays clean & responsive (4M threads if inner small, smaller if inner huge)
    uint64_t chunk_max = 4194304ULL;
    if (c_in > 50000ULL) chunk_max = 524288ULL;
    if (c_in > 300000ULL) chunk_max = 131072ULL;

    unsigned long long z = 0; int im = 219;
    CHECK_CUDA(cudaMemcpyToSymbol(d_leaves, &z, sizeof(z)));
    CHECK_CUDA(cudaMemcpyToSymbol(d_minw, &im, sizeof(im)));

    int bs = 128;
    for (uint64_t off = 0; off < tot_threads; off += chunk_max) {
        uint64_t ch = tot_threads - off;
        if (ch > chunk_max) ch = chunk_max;
        unsigned int gs = (unsigned int)((ch + (uint64_t)bs - 1ULL) / (uint64_t)bs);
        kernel_vandermonde<<<gs, bs>>>(
            d_pref, np, j, vk, p, wr,
            b_out, n_out, k_out, c_out,
            b_in, n_in, k_in,
            off, ch, target
        );
        CHECK_CUDA(cudaGetLastError());
    }
    CHECK_CUDA(cudaDeviceSynchronize());
    unsigned long long sl = 0; int sm = 219, fnd = 0;
    CHECK_CUDA(cudaMemcpyFromSymbol(&sl, d_leaves, sizeof(sl)));
    CHECK_CUDA(cudaMemcpyFromSymbol(&sm, d_minw, sizeof(sm)));
    CHECK_CUDA(cudaMemcpyFromSymbol(&fnd, d_found, sizeof(fnd)));
    if (sl != expected_l) {
        fprintf(stderr, "LEAF MISMATCH j=%d p=%d vk=%d wr=%d: got=%llu exp=%llu\n",
                j, p, vk, wr, sl, (unsigned long long)expected_l);
        return -1;
    }
    *out_leaves += sl;
    if (sm < *out_min) *out_min = sm;
    *out_found = fnd;
    return 0;
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    if (argc < 2) { fprintf(stderr, "usage: %s P63x156.txt [target=48]\n", argv[0]); return 1; }
    int target = (argc >= 3) ? atoi(argv[2]) : 48;
    init_binom();
    if (!test_host_unrank(10, 0) || !test_host_unrank(10, 1) || !test_host_unrank(10, 4) || !test_host_unrank(10, 6)) {
        fprintf(stderr, "HOST UNRANK SELF-TEST FAILED!\n");
        return 4;
    }
    printf("HOST UNRANK BIJECTION TEST: OK\n");

    FILE *f = fopen(argv[1], "r");
    if (!f) { perror("open"); return 1; }
    uint64_t h_P[63][3] = {0}, h_C7[21][3] = {0};
    char line[512];
    for (int r = 0; r < 63; r++) {
        if (!fgets(line, sizeof(line), f) || strlen(line) < 156) {
            fprintf(stderr, "bad line %d\n", r); return 2;
        }
        uint64_t v0 = 0, v1 = 0, v2 = 0;
        for (int c = 0; c < 156; c++) if (line[c] == '1') {
            if (c < 64) v0 |= 1ULL << c;
            else if (c < 128) v1 |= 1ULL << (c - 64);
            else v2 |= 1ULL << (c - 128);
        }
        h_P[r][0] = v0; h_P[r][1] = v1; h_P[r][2] = v2;
        h_C7[r / 3][0] ^= v0; h_C7[r / 3][1] ^= v1; h_C7[r / 3][2] ^= v2;
    }
    fclose(f);
    CHECK_CUDA(cudaMemcpyToSymbol(d_P, h_P, sizeof(h_P)));
    CHECK_CUDA(cudaMemcpyToSymbol(d_C7, h_C7, sizeof(h_C7)));
    CHECK_CUDA(cudaMemcpyToSymbol(d_C, h_C, sizeof(h_C)));

    uint32_t *h_pref = (uint32_t*)malloc(sizeof(uint32_t) * 10000);
    uint32_t *d_pref; CHECK_CUDA(cudaMalloc(&d_pref, sizeof(uint32_t) * 10000));

    // GPU SELF-TEST 1: j=5, vk=1, p=0, wr=1 includes codeword (15, 38) wt=60!
    {
        h_pref[0] = 0U;
        CHECK_CUDA(cudaMemcpy(d_pref, h_pref, sizeof(uint32_t), cudaMemcpyHostToDevice));
        int fz = 0; CHECK_CUDA(cudaMemcpyToSymbol(d_found, &fz, sizeof(fz)));
        unsigned long long sl = 0; int sm = 219, fnd = 0;
        // Split rem=45 into nL=22, nR=23 across wL=0,1
        for (int wL = 0; wL <= 1; wL++) {
            int wR = 1 - wL;
            if (launch_vandermonde_pair(d_pref, 1, 5, 1, 0, 1,
                    18, 22, wL, h_C[22][wL], 40, 23, wR, h_C[23][wR],
                    60, &sl, &sm, &fnd) != 0) return 5;
        }
        printf("SELF-TEST j=5 v=1 w_rem=1 target=60: leaves=%llu minw=%d found=%d\n", sl, sm, fnd);
        if (!fnd || sm > 60 || sl != 45ULL) { fprintf(stderr, "SELF-TEST FAILED!\n"); return 5; }
    }

    cudaEvent_t ev0, ev1;
    CHECK_CUDA(cudaEventCreate(&ev0)); CHECK_CUDA(cudaEventCreate(&ev1));
    CHECK_CUDA(cudaEventRecord(ev0));
    unsigned long long grand = 0; int g_min = 219, fz = 0;
    CHECK_CUDA(cudaMemcpyToSymbol(d_found, &fz, sizeof(fz)));

    // Branch A: all 21 cycles in {000, 111}, 1..4 cycles set to 111 (7,546 patterns)
    {
        int np = 0;
        for (int p = 1; p <= 4; p++) np += gen_combs(21, p, h_pref + np);
        CHECK_CUDA(cudaMemcpy(d_pref, h_pref, sizeof(uint32_t) * np, cudaMemcpyHostToDevice));
        unsigned long long z = 0; int im = 219;
        CHECK_CUDA(cudaMemcpyToSymbol(d_leaves, &z, sizeof(z)));
        CHECK_CUDA(cudaMemcpyToSymbol(d_minw, &im, sizeof(im)));
        kernel_fixed_only<<<(np + 127) / 128, 128>>>(d_pref, np, target);
        CHECK_CUDA(cudaGetLastError()); CHECK_CUDA(cudaDeviceSynchronize());
        unsigned long long sl = 0; int sm = 219, fnd = 0;
        CHECK_CUDA(cudaMemcpyFromSymbol(&sl, d_leaves, sizeof(sl)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&sm, d_minw, sizeof(sm)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&fnd, d_found, sizeof(fnd)));
        grand += sl; if (sm < g_min) g_min = sm;
        printf("BranchA fixed-only: np=%d leaves=%llu minw=%d found=%d\n", np, sl, sm, fnd);
        if (fnd) return 2;
    }

    // Branch B: 100%-uniform Vandermonde split!
    for (int j = 0; j < 21; j++) {
        cudaEvent_t ej0, ej1;
        CHECK_CUDA(cudaEventCreate(&ej0)); CHECK_CUDA(cudaEventCreate(&ej1));
        CHECK_CUDA(cudaEventRecord(ej0));
        unsigned long long j_leaves = 0; int j_min = 219;
        int t0 = 3 * (j + 1);
        int rem = 63 - t0;
        int nL = rem / 2;
        int nR = rem - nL;
        int bL = t0;
        int bR = t0 + nL;

        for (int p = 0; p <= (j < 4 ? j : 4); p++) {
            int np = gen_combs(j, p, h_pref);
            CHECK_CUDA(cudaMemcpy(d_pref, h_pref, sizeof(uint32_t) * np, cudaMemcpyHostToDevice));
            for (int vk = 1; vk <= 2; vk++) {
                int wlim = 13 - 3 * p - vk;
                if (wlim > rem) wlim = rem;
                for (int wr = 0; wr <= wlim; wr++) {
                    uint64_t tot_wr = (uint64_t)np * h_C64[rem][wr];
                    if (tot_wr == 0) continue;
                    // For small jobs, put 0 bits in L (n_out=0? no: just run with b_out=t0, n_out=0, k_out=0, c_out=1)
                    if (tot_wr <= 500000ULL && wr <= 3) {
                        int fnd = 0;
                        if (launch_vandermonde_pair(d_pref, np, j, vk, p, wr,
                                t0, 0, 0, 1ULL, t0, rem, wr, h_C64[rem][wr],
                                target, &j_leaves, &j_min, &fnd) != 0) return 6;
                        if (fnd) { printf("FAIL at j=%d p=%d vk=%d wr=%d minw=%d\n", j, p, vk, wr, j_min); return 2; }
                        continue;
                    }
                    int wL_min = (wr > nR) ? (wr - nR) : 0;
                    int wL_max = (wr < nL) ? wr : nL;
                    for (int wL = wL_min; wL <= wL_max; wL++) {
                        int wR = wr - wL;
                        uint64_t cL = h_C[nL][wL];
                        uint64_t cR = h_C[nR][wR];
                        int fnd = 0;
                        // Put the side giving LARGER grid on outer (unrank), SMALLER on inner (uniform loop)!
                        // Also keep inner <= 150,000 whenever the other side is larger.
                        int swap_lr = 0;
                        if (cR > cL) swap_lr = 1;
                        if (!swap_lr) {
                            if (launch_vandermonde_pair(d_pref, np, j, vk, p, wr,
                                    bL, nL, wL, cL, bR, nR, wR, cR,
                                    target, &j_leaves, &j_min, &fnd) != 0) return 6;
                        } else {
                            if (launch_vandermonde_pair(d_pref, np, j, vk, p, wr,
                                    bR, nR, wR, cR, bL, nL, wL, cL,
                                    target, &j_leaves, &j_min, &fnd) != 0) return 6;
                        }
                        if (fnd) {
                            printf("FAIL at j=%d p=%d vk=%d wr=%d wL=%d minw=%d\n", j, p, vk, wr, wL, j_min);
                            return 2;
                        }
                    }
                }
            }
        }
        CHECK_CUDA(cudaEventRecord(ej1)); CHECK_CUDA(cudaEventSynchronize(ej1));
        float jms = 0; CHECK_CUDA(cudaEventElapsedTime(&jms, ej0, ej1));
        CHECK_CUDA(cudaEventDestroy(ej0)); CHECK_CUDA(cudaEventDestroy(ej1));
        grand += j_leaves; if (j_min < g_min) g_min = j_min;
        printf("j=%2d leaves=%15llu minw=%d time=%.2fs\n", j, j_leaves, j_min, jms / 1000.0f);
    }

    CHECK_CUDA(cudaFree(d_pref)); free(h_pref);
    CHECK_CUDA(cudaEventRecord(ev1)); CHECK_CUDA(cudaEventSynchronize(ev1));
    float ms = 0; CHECK_CUDA(cudaEventElapsedTime(&ms, ev0, ev1));
    printf("DONE grand_leaves=%llu expected=4636208025361 exact_match=%s minw=%d elapsed=%.2fs\n",
           grand, (grand == 4636208025361ULL ? "YES" : "NO"), g_min, ms / 1000.0f);
    if (grand != 4636208025361ULL) return 3;
    printf("CERTIFIED: M73_l3_t76 has exact parameters [219, 63, %d]_2!\n", g_min);
    return 0;
}
