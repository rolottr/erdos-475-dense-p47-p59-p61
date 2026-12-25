#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static int is_prime(int p) {
    if (p < 2) return 0;
    for (int d = 2; d * d <= p; d++) if (p % d == 0) return 0;
    return 1;
}

static int gcd_int(int a, int b) {
    while (b) { int t = a % b; a = b; b = t; }
    return a;
}

static __uint128_t binom128(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    __uint128_t r = 1;
    for (int i = 1; i <= k; i++) r = r * (n - k + i) / i;
    return r;
}

static uint64_t burnside_orbits(int n, int k) {
    __uint128_t total = 0;
    for (int j = 0; j < n; j++) {
        int d = gcd_int(n, j);
        int cyc = n / d;
        if (k % cyc == 0) {
            total += binom128(d, k / cyc);
        }
    }
    return (uint64_t)(total / n);
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s expected_P expected_K\n", argv[0]);
        return 2;
    }
    int exp_P = atoi(argv[1]);
    int exp_K = atoi(argv[2]);
    if (!is_prime(exp_P) || exp_P >= 64) {
        fprintf(stderr, "VIOLATION: invalid prime P=%d\n", exp_P);
        return 10;
    }
    uint32_t hdr[4];
    if (fread(hdr, 4, 4, stdin) != 4) {
        fprintf(stderr, "VIOLATION: truncated stream header\n");
        return 10;
    }
    if (hdr[0] != 0x35373447U || (int)hdr[1] != exp_P || (int)hdr[3] != exp_K) {
        fprintf(stderr, "VIOLATION: header mismatch magic=0x%x P=%u K=%u\n", hdr[0], hdr[1], hdr[3]);
        return 10;
    }
    int P = exp_P, G = (int)hdr[2], K = exp_K, N = P - 1, T = N - K;
    uint64_t ALL_N = (1ULL << N) - 1;
    uint64_t ALL_NZ = ((1ULL << P) - 1) ^ 1ULL;

    // Independently verify G is a primitive root mod P
    int pow_g[64];
    uint64_t seen_g = 0;
    int x = 1;
    for (int i = 0; i < N; i++) {
        if (x <= 0 || x >= P || ((seen_g >> x) & 1ULL)) {
            fprintf(stderr, "VIOLATION: G=%d is not a primitive root mod %d\n", G, P);
            return 10;
        }
        seen_g |= 1ULL << x;
        pow_g[i] = x;
        x = (x * G) % P;
    }
    if (x != 1 || seen_g != ALL_NZ) {
        fprintf(stderr, "VIOLATION: G=%d order != %d\n", G, N);
        return 10;
    }

    // Precompute proper divisors of N for independent residue-space orbit size verification
    int divs[32], ndivs = 0;
    for (int d = 1; d <= N; d++) if (N % d == 0) divs[ndivs++] = d;

    // Large buffered stdin reader
    static uint8_t buf[1 << 20];
    size_t rec_sz = 8 + (size_t)T;
    size_t max_recs = sizeof(buf) / rec_sz;
    size_t chunk_bytes = max_recs * rec_sz;

    uint64_t prev_M = 0;
    int have_prev = 0;
    uint64_t rec_count = 0;
    __uint128_t sum_orbits = 0;

    while (1) {
        size_t got = fread(buf, 1, chunk_bytes, stdin);
        if (got == 0) break;
        if (got % rec_sz != 0) {
            // Read remainder of partial record
            size_t rem = rec_sz - (got % rec_sz);
            if (fread(buf + got, 1, rem, stdin) != rem) {
                fprintf(stderr, "VIOLATION: truncated witness record\n");
                return 10;
            }
            got += rem;
        }
        for (size_t off = 0; off < got; off += rec_sz) {
            uint64_t M;
            memcpy(&M, buf + off, 8);
            const uint8_t *perm = buf + off + 8;

            // 1. Check mask bounds, weight K, and STRICT increasing order (zero duplicates)
            if ((M & ~ALL_N) != 0ULL || __builtin_popcountll(M) != K) {
                fprintf(stderr, "VIOLATION: invalid mask M=0x%llx for K=%d\n", (unsigned long long)M, K);
                return 10;
            }
            if (have_prev && M <= prev_M) {
                fprintf(stderr, "VIOLATION: non-increasing mask 0x%llx <= 0x%llx\n",
                        (unsigned long long)M, (unsigned long long)prev_M);
                return 10;
            }
            prev_M = M;
            have_prev = 1;

            // 2. Check rotation minimality across ALL set bit shifts (and bit 0 set if K>0)
            if (K > 0 && !(M & 1ULL)) {
                fprintf(stderr, "VIOLATION: non-canonical mask (bit 0 clear) M=0x%llx\n", (unsigned long long)M);
                return 10;
            }
            uint64_t tmp = M >> 1;
            int sh = 1;
            while (tmp) {
                int tz = __builtin_ctzll(tmp);
                sh += tz;
                tmp >>= tz;
                uint64_t rot = (M >> sh) | ((M << (N - sh)) & ALL_N);
                if (rot < M) {
                    fprintf(stderr, "VIOLATION: non-minimal rotation M=0x%llx shift=%d\n", (unsigned long long)M, sh);
                    return 10;
                }
                tmp >>= 1;
                sh++;
            }

            // 3. Build complement residue set C directly from M and compute exact orbit size in RESIDUE SPACE!
            uint64_t comp_res = 0;
            int C_arr[16], ci = 0;
            uint64_t mm = M;
            while (mm) {
                int e = __builtin_ctzll(mm);
                mm &= mm - 1;
                int r = pow_g[e];
                comp_res |= 1ULL << r;
                C_arr[ci++] = r;
            }
            int orb_sz = N;
            if (K == 0) {
                orb_sz = 1;
            } else {
                // Independent residue-space stabilizer check: smallest divisor d of N with (g^d)*C == C (mod P)
                for (int di = 0; di < ndivs; di++) {
                    int d = divs[di];
                    if (d == N) { orb_sz = N; break; }
                    if (K % (N / d) != 0) continue;
                    int mult = pow_g[d];
                    uint64_t scaled = 0;
                    for (int j = 0; j < K; j++) scaled |= 1ULL << ((C_arr[j] * mult) % P);
                    if (scaled == comp_res) { orb_sz = d; break; }
                }
            }

            // 4. Verify explicit permutation perm[0..T-1] directly from Formal Conjectures definition!
            uint64_t expected_A = ALL_NZ ^ comp_res;
            uint64_t seen_A = 0;
            uint64_t seen_S = 0;
            int s = 0;
            for (int i = 0; i < T; i++) {
                int a = perm[i];
                if (a <= 0 || a >= P) {
                    fprintf(stderr, "VIOLATION: residue out of range a=%d at M=0x%llx\n", a, (unsigned long long)M);
                    return 10;
                }
                uint64_t ba = 1ULL << a;
                if (!(expected_A & ba) || (seen_A & ba)) {
                    fprintf(stderr, "VIOLATION: bad/duplicate element a=%d at M=0x%llx\n", a, (unsigned long long)M);
                    return 10;
                }
                seen_A |= ba;
                s += a;
                if (s >= P) s -= P;
                uint64_t bs = 1ULL << s;
                if (seen_S & bs) {
                    fprintf(stderr, "VIOLATION: duplicate partial sum s=%d at pos=%d M=0x%llx\n", s, i, (unsigned long long)M);
                    return 10;
                }
                seen_S |= bs;
            }
            if (seen_A != expected_A) {
                fprintf(stderr, "VIOLATION: permutation does not cover A at M=0x%llx\n", (unsigned long long)M);
                return 10;
            }

            rec_count++;
            sum_orbits += (uint64_t)orb_sz;
        }
    }

    __uint128_t exp_binom = binom128(N, K);
    uint64_t exp_orbits = burnside_orbits(N, K);
    if (sum_orbits != exp_binom || rec_count != exp_orbits) {
        fprintf(stderr, "VIOLATION: coverage mismatch P=%d K=%d recs=%llu (exp %llu) raw=%llu (exp %llu)\n",
                P, K, (unsigned long long)rec_count, (unsigned long long)exp_orbits,
                (unsigned long long)sum_orbits, (unsigned long long)exp_binom);
        return 10;
    }

    printf("VERIFY_STREAM_PASS P=%d K=%d |A|=%d orbits=%llu raw=%llu\n",
           P, K, T, (unsigned long long)rec_count, (unsigned long long)sum_orbits);
    return 0;
}
