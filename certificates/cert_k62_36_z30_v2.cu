/*
 * 100% EXACT, ZERO-GAP, ZERO-RECURSION CUDA DETERMINISTIC CERTIFIER (v2)
 * Fixes v1 CUDA default-stack overflow on recursive dfs_B_gpu (depth 13):
 *   - Fully ITERATIVE stack-array combination DFS (zero recursion, zero stack risk!)
 *   - Explicit cudaGetLastError() / cudaDeviceSynchronize() check on every kernel launch
 *   - Splits (wA, wB) tasks directly so wA=1,2,3 also parallelize cleanly on GPU!
 *   - Exact built-in self-test (target=64 on wA=0 must catch wt=64 before running target=63!)
 *   - Asserts grand_leaves == 812,172,556,139 EXACT!
 *
 * Target: K62_36 in F_{15,2}(123), tau = [-1, -1, -1, -1, 3, 4, 13, 10] -> [246, 62, 64]_2
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <cuda_runtime.h>

#define CHECK_CUDA(call) do { \
    cudaError_t _e = (call); \
    if (_e != cudaSuccess) { \
        fprintf(stderr, "CUDA ERROR at %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(_e)); \
        exit(9); \
    } \
} while (0)

__constant__ uint64_t d_PA[30][3];
__constant__ uint64_t d_PB[30][3];
__constant__ uint64_t d_N4[4][3];

__device__ unsigned long long d_leaves = 0;
__device__ int d_minw = 246;
__device__ int d_found = 0;
__device__ uint32_t d_hitA = 0, d_hitB = 0;

__device__ __forceinline__ void check4(uint64_t b0, uint64_t b1, uint64_t b2, int bw, int target, uint32_t vA, uint32_t vB, int &loc_min) {
    int w0 = __popcll(b0) + __popcll(b1) + __popcll(b2) + bw;
    int w1 = __popcll(b0 ^ d_N4[1][0]) + __popcll(b1 ^ d_N4[1][1]) + __popcll(b2 ^ d_N4[1][2]) + bw;
    int w2 = __popcll(b0 ^ d_N4[2][0]) + __popcll(b1 ^ d_N4[2][1]) + __popcll(b2 ^ d_N4[2][2]) + bw;
    int w3 = __popcll(b0 ^ d_N4[3][0]) + __popcll(b1 ^ d_N4[3][1]) + __popcll(b2 ^ d_N4[3][2]) + bw;
    int mn = min(min(w0, w1), min(w2, w3));
    if (mn < loc_min) loc_min = mn;
    if (mn <= target) {
        if (atomicExch(&d_found, 1) == 0) {
            d_hitA = vA; d_hitB = vB;
        }
    }
}

// Iterative enumeration of all exact `k`-subsets of [start..29] (ZERO recursion!)
__device__ __forceinline__ void enum_B_iter(
    int k, int start, uint64_t base0, uint64_t base1, uint64_t base2,
    int bw, int target, uint32_t vA, uint32_t vB_init,
    unsigned long long &lc, int &loc_min
) {
    if (k == 0) {
        lc++;
        check4(base0, base1, base2, bw, target, vA, vB_init, loc_min);
        return;
    }
    if (k == 1) {
        lc += (unsigned long long)(30 - start);
        for (int i = start; i < 30; i++) {
            check4(base0 ^ d_PB[i][0], base1 ^ d_PB[i][1], base2 ^ d_PB[i][2], bw, target, vA, vB_init | (1U << i), loc_min);
        }
        return;
    }
    // Choose k-1 elements iteratively in stack arrays; innermost loop runs the last index j!
    int n_outer = k - 1;
    if (start + k > 30) return;
    uint8_t idx[15];
    uint64_t s0[15], s1[15], s2[15];
    uint32_t mv[15];
    int d = 0;
    idx[0] = (uint8_t)start;
    while (d >= 0) {
        // Need remaining (k - d) elements from [idx[d]..29] -> idx[d] <= 30 - (k - d)
        if (idx[d] > 30 - (k - d)) {
            d--;
            if (d >= 0) idx[d]++;
            continue;
        }
        int cur = idx[d];
        uint64_t p0 = (d == 0 ? base0 : s0[d - 1]) ^ d_PB[cur][0];
        uint64_t p1 = (d == 0 ? base1 : s1[d - 1]) ^ d_PB[cur][1];
        uint64_t p2 = (d == 0 ? base2 : s2[d - 1]) ^ d_PB[cur][2];
        uint32_t pm = (d == 0 ? vB_init : mv[d - 1]) | (1U << cur);
        if (d == n_outer - 1) {
            int j0 = cur + 1;
            lc += (unsigned long long)(30 - j0);
            for (int j = j0; j < 30; j++) {
                check4(p0 ^ d_PB[j][0], p1 ^ d_PB[j][1], p2 ^ d_PB[j][2], bw, target, vA, pm | (1U << j), loc_min);
            }
            idx[d]++;
        } else {
            s0[d] = p0; s1[d] = p1; s2[d] = p2; mv[d] = pm;
            idx[d + 1] = (uint8_t)(cur + 1);
            d++;
        }
    }
}

__global__ void kernel_wA0(const uint32_t *vB_list, int nB, int target) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= nB) return;
    uint32_t v = vB_list[tid];
    uint64_t a0 = 0, a1 = 0, a2 = 0;
    uint32_t tmp = v;
    while (tmp) {
        int b = __ffs(tmp) - 1;
        a0 ^= d_PB[b][0]; a1 ^= d_PB[b][1]; a2 ^= d_PB[b][2];
        tmp &= tmp - 1;
    }
    int loc_min = 246;
    check4(a0, a1, a2, __popc(v), target, 0, v, loc_min);
    atomicAdd(&d_leaves, 1ULL);
    atomicMin(&d_minw, loc_min);
}

// Each thread handles (vA_list[i], single wB, optional fixed first bit b0 in B if split_b0=1)
__global__ void kernel_slice_wB(const uint32_t *vA_list, int nA, int wA, int wB, int split_b0, int target) {
    unsigned long long tid = (unsigned long long)blockIdx.x * blockDim.x + threadIdx.x;
    int nb = split_b0 ? 30 : 1;
    unsigned long long total = (unsigned long long)nA * (unsigned long long)nb;
    if (tid >= total) return;
    int ia = (int)(tid / (unsigned long long)nb);
    int b0 = split_b0 ? (int)(tid % 30ULL) : -1;

    uint32_t v = vA_list[ia];
    uint64_t a0 = 0, a1 = 0, a2 = 0;
    uint32_t tmp = v;
    while (tmp) {
        int b = __ffs(tmp) - 1;
        a0 ^= d_PA[b][0]; a1 ^= d_PA[b][1]; a2 ^= d_PA[b][2];
        tmp &= tmp - 1;
    }
    unsigned long long lc = 0;
    int loc_min = 246;
    if (split_b0) {
        if (wB >= 1 && b0 <= 30 - wB) {
            enum_B_iter(wB - 1, b0 + 1, a0 ^ d_PB[b0][0], a1 ^ d_PB[b0][1], a2 ^ d_PB[b0][2],
                        wA + wB, target, v, (1U << b0), lc, loc_min);
        }
    } else {
        enum_B_iter(wB, 0, a0, a1, a2, wA + wB, target, v, 0, lc, loc_min);
    }
    if (lc) {
        atomicAdd(&d_leaves, lc);
        atomicMin(&d_minw, loc_min);
    }
}

static inline int is_min_rot30(uint32_t x) {
    for (int t = 1; t < 30; t++) {
        uint32_t r = ((x << t) | (x >> (30 - t))) & 0x3FFFFFFFU;
        if (r < x) return 0;
    }
    return 1;
}
static inline uint32_t next_comb(uint32_t x) {
    uint32_t c = x & (~x + 1);
    uint32_t r = x + c;
    return (((r ^ x) >> 2) / c) | r;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s P62x186.txt [target=63]\n", argv[0]); return 1; }
    int target = (argc >= 3) ? atoi(argv[2]) : 63;
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror("open"); return 1; }
    uint64_t h_PA[30][3], h_PB[30][3], h_N4[4][3] = {0};
    char line[512];
    for (int r = 0; r < 62; r++) {
        if (!fgets(line, sizeof(line), f)) return 2;
        uint64_t v0=0,v1=0,v2=0;
        for (int c = 0; c < 186; c++) if (line[c] == '1') {
            if (c < 64) v0 |= 1ULL << c;
            else if (c < 128) v1 |= 1ULL << (c - 64);
            else v2 |= 1ULL << (c - 128);
        }
        if (r < 30) { h_PA[r][0]=v0; h_PA[r][1]=v1; h_PA[r][2]=v2; }
        else if (r < 60) { h_PB[r-30][0]=v0; h_PB[r-30][1]=v1; h_PB[r-30][2]=v2; }
        else if (r == 60) { h_N4[1][0]=v0; h_N4[1][1]=v1; h_N4[1][2]=v2; }
        else { h_N4[2][0]=v0; h_N4[2][1]=v1; h_N4[2][2]=v2; }
    }
    fclose(f);
    for (int w = 0; w < 3; w++) h_N4[3][w] = h_N4[1][w] ^ h_N4[2][w];
    CHECK_CUDA(cudaMemcpyToSymbol(d_PA, h_PA, sizeof(h_PA)));
    CHECK_CUDA(cudaMemcpyToSymbol(d_PB, h_PB, sizeof(h_PB)));
    CHECK_CUDA(cudaMemcpyToSymbol(d_N4, h_N4, sizeof(h_N4)));

    uint32_t *h_list = (uint32_t*)malloc(sizeof(uint32_t) * 16000000);
    if (!h_list) { fprintf(stderr, "malloc failed\n"); return 4; }

    // === Built-in GPU self-test: wA=0 with target=64 MUST detect wt=64! ===
    {
        int nB = 0;
        for (int wB = 1; wB <= 14; wB++) {
            uint32_t v = (1U << wB) - 1;
            while (v < (1U << 30)) { if (is_min_rot30(v)) h_list[nB++] = v; v = next_comb(v); }
        }
        uint32_t *d_list = NULL;
        CHECK_CUDA(cudaMalloc(&d_list, sizeof(uint32_t) * nB));
        CHECK_CUDA(cudaMemcpy(d_list, h_list, sizeof(uint32_t) * nB, cudaMemcpyHostToDevice));
        unsigned long long z = 0; int im = 246; int fz = 0;
        CHECK_CUDA(cudaMemcpyToSymbol(d_leaves, &z, sizeof(z)));
        CHECK_CUDA(cudaMemcpyToSymbol(d_minw, &im, sizeof(im)));
        CHECK_CUDA(cudaMemcpyToSymbol(d_found, &fz, sizeof(fz)));
        int bs = 256, gs = (nB + bs - 1) / bs;
        kernel_wA0<<<gs, bs>>>(d_list, nB, 64);
        CHECK_CUDA(cudaGetLastError());
        CHECK_CUDA(cudaDeviceSynchronize());
        int fnd = 0, sm = 246; unsigned long long sl = 0; uint32_t hA=0, hB=0;
        CHECK_CUDA(cudaMemcpyFromSymbol(&fnd, d_found, sizeof(fnd)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&sm, d_minw, sizeof(sm)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&sl, d_leaves, sizeof(sl)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&hA, d_hitA, sizeof(hA)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&hB, d_hitB, sizeof(hB)));
        CHECK_CUDA(cudaFree(d_list));
        printf("SELF-TEST wA=0 target=64: nB=%d leaves=%llu minw=%d found=%d (hit=0x%x,0x%x)\n", nB, sl, sm, fnd, hA, hB);
        fflush(stdout);
        if (!fnd || sm != 64 || sl != 15310981ULL) {
            fprintf(stderr, "SELF-TEST FAILED!\n");
            return 5;
        }
    }

    // === FULL EXACT CERTIFICATION ===
    cudaEvent_t ev0, ev1; CHECK_CUDA(cudaEventCreate(&ev0)); CHECK_CUDA(cudaEventCreate(&ev1));
    CHECK_CUDA(cudaEventRecord(ev0));
    unsigned long long grand = 0;
    int g_min = 246;
    int fz = 0;
    CHECK_CUDA(cudaMemcpyToSymbol(d_found, &fz, sizeof(fz)));

    for (int wA = 0; wA <= 14; wA++) {
        int nA = 0;
        if (wA == 0) {
            for (int wB = 1; wB <= 14; wB++) {
                uint32_t v = (1U << wB) - 1;
                while (v < (1U << 30)) { if (is_min_rot30(v)) h_list[nA++] = v; v = next_comb(v); }
            }
        } else {
            uint32_t v = (1U << wA) - 1;
            while (v < (1U << 30)) { if (is_min_rot30(v)) h_list[nA++] = v; v = next_comb(v); }
        }
        uint32_t *d_list = NULL;
        CHECK_CUDA(cudaMalloc(&d_list, sizeof(uint32_t) * nA));
        CHECK_CUDA(cudaMemcpy(d_list, h_list, sizeof(uint32_t) * nA, cudaMemcpyHostToDevice));
        unsigned long long z = 0; int im = 246;
        CHECK_CUDA(cudaMemcpyToSymbol(d_leaves, &z, sizeof(z)));
        CHECK_CUDA(cudaMemcpyToSymbol(d_minw, &im, sizeof(im)));

        if (wA == 0) {
            int bs = 256, gs = (nA + bs - 1) / bs;
            kernel_wA0<<<gs, bs>>>(d_list, nA, target);
            CHECK_CUDA(cudaGetLastError());
            CHECK_CUDA(cudaDeviceSynchronize());
        } else {
            // Launch wB = 0..14-wA separately; split_b0=1 for small nA so GPU stays saturated!
            for (int wB = 0; wB <= 14 - wA; wB++) {
                int split = (nA < 2000 && wB >= 2) ? 1 : 0;
                unsigned long long total_t = (unsigned long long)nA * (split ? 30ULL : 1ULL);
                int bs = 128;
                unsigned long long gs = (total_t + bs - 1) / bs;
                kernel_slice_wB<<<(unsigned int)gs, bs>>>(d_list, nA, wA, wB, split, target);
                CHECK_CUDA(cudaGetLastError());
                CHECK_CUDA(cudaDeviceSynchronize());
            }
        }
        unsigned long long sl = 0; int sm = 246, fnd = 0; uint32_t hA=0, hB=0;
        CHECK_CUDA(cudaMemcpyFromSymbol(&sl, d_leaves, sizeof(sl)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&sm, d_minw, sizeof(sm)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&fnd, d_found, sizeof(fnd)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&hA, d_hitA, sizeof(hA)));
        CHECK_CUDA(cudaMemcpyFromSymbol(&hB, d_hitB, sizeof(hB)));
        CHECK_CUDA(cudaFree(d_list));
        grand += sl;
        if (sm < g_min) g_min = sm;
        printf("wA=%2d wB<=%2d nA=%9d leaves=%15llu minw=%d found=%d\n", wA, 14 - wA, nA, sl, sm, fnd);
        fflush(stdout);
        if (fnd) {
            printf("FAIL: found wt<=%d at vA=0x%x vB=0x%x!\n", target, hA, hB);
            return 2;
        }
    }
    CHECK_CUDA(cudaEventRecord(ev1)); CHECK_CUDA(cudaEventSynchronize(ev1));
    float ms = 0; CHECK_CUDA(cudaEventElapsedTime(&ms, ev0, ev1));
    printf("DONE grand_leaves=%llu expected=812172556139 exact_match=%s minw=%d elapsed=%.2fs\n",
           grand, (grand == 812172556139ULL ? "YES" : "NO"), g_min, ms / 1000.0f);
    if (grand != 812172556139ULL) return 3;
    printf("CERTIFIED: K62_36 has exact parameters [246, 62, %d]_2!\n", g_min);
    return 0;
}
