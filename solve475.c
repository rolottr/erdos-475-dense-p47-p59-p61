#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static int P, N, G;
static int pow_g[64];
static uint64_t ALL_N, ALL_P;
static int perm_out[64];
static int dfs_budget;
static int zigzag[64];

static inline uint64_t rot_right_p(uint64_t mask, int s) {
    if (s == 0) return mask;
    return ((mask >> s) | (mask << (P - s))) & ALL_P;
}

static int dfs_solve(int depth, int last_idx, int cur_sum, uint64_t avail, uint64_t used_sum) {
    if (depth == last_idx) {
        perm_out[depth] = __builtin_ctzll(avail);
        return 1;
    }
    if (dfs_budget <= 0) return 0;
    dfs_budget--;

    uint64_t valid = avail & ~rot_right_p(used_sum, cur_sum);
    if (!valid) return 0;

    if (depth + 1 == last_idx) {
        int a = __builtin_ctzll(valid);
        perm_out[depth] = a;
        perm_out[depth + 1] = __builtin_ctzll(avail ^ (1ULL << a));
        return 1;
    }

    while (valid) {
        int a = __builtin_ctzll(valid);
        valid &= valid - 1;
        int ns = cur_sum + a;
        if (ns >= P) ns -= P;
        perm_out[depth] = a;
        if (dfs_solve(depth + 1, last_idx, ns, avail ^ (1ULL << a), used_sum | (1ULL << ns))) {
            return 1;
        }
    }
    return 0;
}

static void init_zigzag(void) {
    int idx = 0;
    uint64_t seen = 0;
    for (int k = 1; k < P; k++) {
        int r = (k & 1) ? k : (P - k);
        if (!((seen >> r) & 1ULL)) { zigzag[idx++] = r; seen |= 1ULL << r; }
    }
    for (int r = 1; r < P; r++) {
        if (!((seen >> r) & 1ULL)) { zigzag[idx++] = r; seen |= 1ULL << r; }
    }
}

static int solve_fast(uint64_t avail_res, int target, int total_sum) {
    uint64_t used = 1ULL << total_sum;
    uint64_t avail = avail_res;
    int cur = 0, depth = 0, last_idx = target - 1;
    for (int i = 0; i < N && depth < last_idx; i++) {
        int a = zigzag[i];
        if ((avail >> a) & 1ULL) {
            int ns = cur + a;
            if (ns >= P) ns -= P;
            if (!((used >> ns) & 1ULL)) {
                perm_out[depth++] = a;
                avail ^= 1ULL << a;
                used |= 1ULL << ns;
                cur = ns;
            }
        }
    }
    dfs_budget = 256;
    if (dfs_solve(depth, last_idx, cur, avail, used)) return 1;

    int peel = (depth >= 6) ? (depth - 6) : 0;
    uint64_t av2 = avail_res, us2 = 1ULL << total_sum;
    int c2 = 0;
    for (int i = 0; i < peel; i++) {
        int a = perm_out[i];
        av2 ^= 1ULL << a;
        c2 += a; if (c2 >= P) c2 -= P;
        us2 |= 1ULL << c2;
    }
    dfs_budget = 4096;
    if (dfs_solve(peel, last_idx, c2, av2, us2)) return 1;

    uint64_t m = avail_res;
    while (m) {
        int a = __builtin_ctzll(m);
        m &= m - 1;
        if (a == total_sum) continue;
        perm_out[0] = a;
        dfs_budget = 4096;
        if (dfs_solve(1, last_idx, a, avail_res ^ (1ULL << a), (1ULL << total_sum) | (1ULL << a))) return 1;
    }
    dfs_budget = 2000000;
    return dfs_solve(0, last_idx, 0, avail_res, 1ULL << total_sum);
}

static int find_prim_root(int p) {
    for (int g = 2; g < p; g++) {
        uint64_t seen = 0;
        int x = 1, ok = 1;
        for (int i = 0; i < p - 1; i++) {
            if ((seen >> x) & 1ULL) { ok = 0; break; }
            seen |= 1ULL << x;
            x = (x * g) % p;
        }
        if (ok && x == 1) return g;
    }
    return -1;
}

static int K_cur, pos[16];
static uint64_t orb_count, raw_count, fail_count;
static int emit_bin = 1;
static uint8_t io_buf[1 << 20];
static size_t io_len = 0;

static inline void flush_buf(void) {
    if (io_len > 0) {
        if (fwrite(io_buf, 1, io_len, stdout) != io_len) {
            fprintf(stderr, "WRITE_ERROR\n");
            exit(2);
        }
        io_len = 0;
    }
}

static inline void emit_record(uint64_t M, int target) {
    size_t rec_sz = 8 + (size_t)target;
    if (io_len + rec_sz > sizeof(io_buf)) flush_buf();
    memcpy(io_buf + io_len, &M, 8);
    for (int i = 0; i < target; i++) io_buf[io_len + 8 + i] = (uint8_t)perm_out[i];
    io_len += rec_sz;
}

static inline void handle_mask(uint64_t M) {
    int period = N;
    // pos[0]=0 < pos[1] < ... < pos[K_cur-1]
    for (int j = 1; j < K_cur; j++) {
        int sh = pos[j];
        uint64_t rot = (M >> sh) | ((M << (N - sh)) & ALL_N);
        if (rot < M) return;
        if (rot == M) { period = sh; break; }
    }
    orb_count++;
    raw_count += (uint64_t)period;

    uint64_t comp_res = 0;
    int comp_sum = 0;
    for (int j = 0; j < K_cur; j++) {
        int r = pow_g[pos[j]];
        comp_res |= 1ULL << r;
        comp_sum += r;
    }
    int total_sum = (P - (comp_sum % P)) % P;
    int target = N - K_cur;
    uint64_t avail_res = (ALL_P ^ 1ULL) ^ comp_res;
    if (!solve_fast(avail_res, target, total_sum)) {
        fail_count++;
        fprintf(stderr, "FAIL p=%d k=%d M=0x%llx\n", P, K_cur, (unsigned long long)M);
        return;
    }
    if (emit_bin) emit_record(M, target);
}

// Generate pos[K_cur-1] > pos[K_cur-2] > ... > pos[1] > pos[0]=0 in STRICTLY INCREASING mask M order!
static void gen_inc(int idx, int max_e, uint64_t cur_M) {
    if (idx == 0) {
        pos[0] = 0;
        handle_mask(cur_M | 1ULL);
        return;
    }
    for (int e = idx; e <= max_e; e++) {
        pos[idx] = e;
        gen_inc(idx - 1, e - 1, cur_M | (1ULL << e));
    }
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s P K [emit_bin=1]\n", argv[0]);
        return 1;
    }
    P = atoi(argv[1]);
    K_cur = atoi(argv[2]);
    emit_bin = (argc >= 4) ? atoi(argv[3]) : 1;
    if (P < 5 || P >= 64 || K_cur < 0 || K_cur >= P - 1) return 1;
    N = P - 1; ALL_N = (1ULL << N) - 1; ALL_P = (1ULL << P) - 1;
    G = find_prim_root(P);
    int x = 1;
    for (int i = 0; i < N; i++) { pow_g[i] = x; x = (x * G) % P; }
    init_zigzag();

    if (emit_bin) {
        uint32_t hdr[4] = { 0x35373447U, (uint32_t)P, (uint32_t)G, (uint32_t)K_cur };
        fwrite(hdr, 4, 4, stdout);
    }

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    orb_count = 0; raw_count = 0; fail_count = 0;
    if (K_cur == 0) {
        orb_count = 1; raw_count = 1;
        if (!solve_fast(ALL_P ^ 1ULL, N, 0)) fail_count++;
        else if (emit_bin) emit_record(0ULL, N);
    } else {
        gen_inc(K_cur - 1, N - 1, 0ULL);
    }
    if (emit_bin) flush_buf();
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    fprintf(stderr, "SOLVE_DONE P=%d G=%d k=%d |A|=%d orbits=%llu raw=%llu fails=%llu t=%.2fs\n",
            P, G, K_cur, N - K_cur, (unsigned long long)orb_count, (unsigned long long)raw_count,
            (unsigned long long)fail_count, el);
    return fail_count ? 1 : 0;
}
