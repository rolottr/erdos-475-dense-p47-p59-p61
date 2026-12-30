// Erdős #475 (Graham's Rearrangement Conjecture) High-Speed Solver & Adversarial Hardness Search
// Supports any prime p <= 127 using __uint128_t cyclic bitmasks.
// Definition check (Erdos475.IsValidOrdering):
//   A subset of (Z/pZ) \ {0}, t = |A|.
//   Permutation (a_1, ..., a_t) of A such that prefix sums s_m = sum_{k=1}^m a_k (mod p)
//   for 1 <= m <= t are pairwise distinct. Note s_0 = 0 is NOT included, so s_m = 0 is allowed once.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using u64 = uint64_t;
using u128 = unsigned __int128;

static inline int popcount128(u128 x) {
    return __builtin_popcountll(static_cast<u64>(x)) +
           __builtin_popcountll(static_cast<u64>(x >> 64));
}

static inline int ctz128(u128 x) {
    u64 lo = static_cast<u64>(x);
    if (lo) return __builtin_ctzll(lo);
    return 64 + __builtin_ctzll(static_cast<u64>(x >> 64));
}

static inline u128 bit128(int b) {
    return static_cast<u128>(1) << b;
}

static inline u128 make_p_mask(int p) {
    return (static_cast<u128>(1) << p) - 1;
}

// Shift bit r of m to bit (r - shift) mod p.
// So bit x of result is 1 iff bit (shift + x) mod p of m is 1.
static inline u128 rot_right_p(u128 m, int shift, int p, u128 p_mask) {
    if (shift == 0) return m;
    return ((m >> shift) | (m << (p - shift))) & p_mask;
}

// Extract kth set bit (0-indexed) from mask m (assumes 0 <= k < popcount128(m)).
static inline int kth_bit128(u128 m, int k) {
    u64 lo = static_cast<u64>(m);
    int c_lo = __builtin_popcountll(lo);
    if (k < c_lo) {
        while (k--) lo &= (lo - 1);
        return __builtin_ctzll(lo);
    }
    k -= c_lo;
    u64 hi = static_cast<u64>(m >> 64);
    while (k--) hi &= (hi - 1);
    return 64 + __builtin_ctzll(hi);
}

// Fast SplitMix64 RNG
struct Rng {
    u64 state;
    explicit Rng(u64 seed = 0x9e3779b97f4a7c15ULL) : state(seed) {}
    inline u64 next() {
        u64 z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    inline int uniform(int n) { return static_cast<int>(next() % static_cast<u64>(n)); }
    inline double uniform01() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

static inline std::vector<int> mask_to_vec(u128 mask, int p) {
    std::vector<int> out;
    out.reserve(popcount128(mask));
    u128 m = mask;
    while (m) {
        int b = ctz128(m);
        if (b >= p) break;
        out.push_back(b);
        m &= (m - 1);
    }
    return out;
}

static inline u128 vec_to_mask(const std::vector<int>& v) {
    u128 m = 0;
    for (int x : v) m |= bit128(x);
    return m;
}

static inline u128 neg_mask_p(u128 mask, int p) {
    u128 nm = 0;
    u128 m = mask;
    while (m) {
        int x = ctz128(m);
        m &= (m - 1);
        nm |= bit128((p - x) % p);
    }
    return nm;
}

static inline int sum_mask_p(u128 mask, int p) {
    int s = 0;
    u128 m = mask;
    while (m) {
        int x = ctz128(m);
        m &= (m - 1);
        s += x;
    }
    return s % p;
}

// Independent exact verifier for IsValidOrdering(p, A, order)
// extra_forbidden: bitmask of residues forbidden for s_1..s_{t-1} (always 0 for real Erdős #475;
// non-zero only for planted-UNSAT self-test calibration).
static bool verify_ordering(int p, u128 A_mask, const std::vector<int>& order, u128 extra_forbidden = 0) {
    if ((A_mask & 1) != 0) return false; // 0 not allowed in A
    int t = popcount128(A_mask);
    if (static_cast<int>(order.size()) != t) return false;
    u128 seen_elem = 0;
    u128 seen_sum = 0;
    int cur = 0;
    for (int i = 0; i < t; ++i) {
        int x = order[i];
        if (x <= 0 || x >= p) return false;
        u128 bx = bit128(x);
        if ((A_mask & bx) == 0) return false;
        if ((seen_elem & bx) != 0) return false;
        seen_elem |= bx;
        cur += x;
        if (cur >= p) cur -= p;
        u128 bs = bit128(cur);
        if ((seen_sum & bs) != 0) return false;
        if (i < t - 1 && (extra_forbidden & bs) != 0) return false;
        seen_sum |= bs;
    }
    return seen_elem == A_mask;
}

// ---------------------------------------------------------------------------
// Engine A: Fast Bidirectional MRV / Warnsdorff DFS
// ---------------------------------------------------------------------------
enum class SolveStatus { FOUND = 0, UNSAT = 1, BUDGET_EXCEEDED = 2 };

struct DfsResult {
    SolveStatus status = SolveStatus::BUDGET_EXCEEDED;
    u64 nodes = 0;
    u64 backtracks = 0;
    std::vector<int> order;
};

enum class HeuristicMode {
    LEX = 0,
    MAX_FREEDOM = 1,
    MIN_FREEDOM = 2,
    RANDOMIZED = 3,
    FWD_ONLY_LEX = 4
};

struct BidirDfsSolver {
    int p;
    u128 p_mask;
    int t;
    u64 max_nodes;
    HeuristicMode mode;
    bool use_usability_prune;
    Rng rng;

    u64 nodes = 0;
    u64 backtracks = 0;
    bool timed_out = false;
    std::vector<int> sol;

    BidirDfsSolver(int p_, int t_, u64 max_nodes_, HeuristicMode mode_, bool usability_prune_, u64 seed = 1)
        : p(p_), p_mask(make_p_mask(p_)), t(t_), max_nodes(max_nodes_), mode(mode_),
          use_usability_prune(usability_prune_), rng(seed), sol(t_, 0) {}

    bool check_usability(u128 rem_mask, u128 free_mask, int cur_fwd, int cur_bwd) const {
        u128 src_mask = free_mask | bit128(cur_fwd);
        u128 dst_mask = free_mask | bit128(cur_bwd);
        u128 m = rem_mask;
        while (m) {
            int x = ctz128(m);
            m &= (m - 1);
            // Valid source residue u satisfies u in src_mask and (u + x) % p in dst_mask
            if ((src_mask & rot_right_p(dst_mask, x, p, p_mask)) == 0) return false;
        }
        return true;
    }

    bool dfs(int l_idx, int r_idx, int cur_fwd, int cur_bwd,
             u128 rem_mask, u128 rem_neg_mask, u128 free_mask) {
        if (++nodes > max_nodes) {
            timed_out = true;
            return false;
        }
        int rem_cnt = r_idx - l_idx + 1;
        if (rem_cnt == 1) {
            int x = ctz128(rem_mask);
            sol[l_idx] = x;
            return true;
        }
        u128 fwd_moves = rem_mask & rot_right_p(free_mask, cur_fwd, p, p_mask);
        if (rem_cnt == 2) {
            if (fwd_moves == 0) {
                ++backtracks;
                return false;
            }
            int x = ctz128(fwd_moves);
            u128 other_mask = rem_mask ^ bit128(x);
            int y = ctz128(other_mask);
            sol[l_idx] = x;
            sol[r_idx] = y;
            return true;
        }

        int nf = popcount128(fwd_moves);
        if (nf == 0) {
            ++backtracks;
            return false;
        }
        u128 bwd_moves = rem_neg_mask & rot_right_p(free_mask, cur_bwd, p, p_mask);
        int nb = popcount128(bwd_moves);
        if (nb == 0) {
            ++backtracks;
            return false;
        }

        if (use_usability_prune && rem_cnt <= 16) {
            if (!check_usability(rem_mask, free_mask, cur_fwd, cur_bwd)) {
                ++backtracks;
                return false;
            }
        }

        // Forced move propagation: if nf == 1 or nb == 1, branch immediately with 0 branching overhead
        bool go_fwd = (mode == HeuristicMode::FWD_ONLY_LEX) ? true : (nf <= nb);

        if (go_fwd) {
            if (nf == 1) {
                int x = ctz128(fwd_moves);
                int nxt = cur_fwd + x;
                if (nxt >= p) nxt -= p;
                sol[l_idx] = x;
                if (dfs(l_idx + 1, r_idx, nxt, cur_bwd,
                        rem_mask ^ bit128(x), rem_neg_mask ^ bit128(p - x),
                        free_mask ^ bit128(nxt)))
                    return true;
                return false;
            }

            // Collect candidates
            int cands[128];
            int scores[128];
            int ncand = 0;
            u128 m = fwd_moves;
            while (m) {
                int x = ctz128(m);
                m &= (m - 1);
                cands[ncand++] = x;
            }

            if (mode == HeuristicMode::MAX_FREEDOM || mode == HeuristicMode::MIN_FREEDOM) {
                for (int i = 0; i < ncand; ++i) {
                    int x = cands[i];
                    int nxt = cur_fwd + x;
                    if (nxt >= p) nxt -= p;
                    u128 nrem = rem_mask ^ bit128(x);
                    u128 nrem_neg = rem_neg_mask ^ bit128(p - x);
                    u128 nfree = free_mask ^ bit128(nxt);
                    int d1 = popcount128(nrem & rot_right_p(nfree, nxt, p, p_mask));
                    int d2 = popcount128(nrem_neg & rot_right_p(nfree, cur_bwd, p, p_mask));
                    if (d1 == 0 || d2 == 0) {
                        scores[i] = -1; // dead move, skip!
                    } else {
                        int mn = (d1 < d2) ? d1 : d2;
                        scores[i] = (mn << 8) + (d1 + d2);
                    }
                }
                int idx_arr[128];
                int valid_n = 0;
                for (int i = 0; i < ncand; ++i) {
                    if (scores[i] >= 0) idx_arr[valid_n++] = i;
                }
                if (valid_n == 0) {
                    ++backtracks;
                    return false;
                }
                if (mode == HeuristicMode::MAX_FREEDOM) {
                    std::sort(idx_arr, idx_arr + valid_n, [&](int a, int b) {
                        return scores[a] > scores[b];
                    });
                } else {
                    std::sort(idx_arr, idx_arr + valid_n, [&](int a, int b) {
                        return scores[a] < scores[b];
                    });
                }
                for (int k = 0; k < valid_n; ++k) {
                    int x = cands[idx_arr[k]];
                    int nxt = cur_fwd + x;
                    if (nxt >= p) nxt -= p;
                    sol[l_idx] = x;
                    if (dfs(l_idx + 1, r_idx, nxt, cur_bwd,
                            rem_mask ^ bit128(x), rem_neg_mask ^ bit128(p - x),
                            free_mask ^ bit128(nxt)))
                        return true;
                    if (timed_out) return false;
                }
                return false;
            } else if (mode == HeuristicMode::RANDOMIZED) {
                for (int i = ncand - 1; i > 0; --i) {
                    int j = rng.uniform(i + 1);
                    std::swap(cands[i], cands[j]);
                }
            }

            for (int i = 0; i < ncand; ++i) {
                int x = cands[i];
                int nxt = cur_fwd + x;
                if (nxt >= p) nxt -= p;
                sol[l_idx] = x;
                if (dfs(l_idx + 1, r_idx, nxt, cur_bwd,
                        rem_mask ^ bit128(x), rem_neg_mask ^ bit128(p - x),
                        free_mask ^ bit128(nxt)))
                    return true;
                if (timed_out) return false;
            }
            return false;
        } else {
            // Backward step: bwd_moves has bit y = p - x where (cur_bwd + y) % p = (cur_bwd - x) % p is free
            if (nb == 1) {
                int y = ctz128(bwd_moves);
                int x = p - y;
                int prev = cur_bwd + y;
                if (prev >= p) prev -= p;
                sol[r_idx] = x;
                if (dfs(l_idx, r_idx - 1, cur_fwd, prev,
                        rem_mask ^ bit128(x), rem_neg_mask ^ bit128(y),
                        free_mask ^ bit128(prev)))
                    return true;
                return false;
            }

            int cands[128];
            int scores[128];
            int ncand = 0;
            u128 m = bwd_moves;
            while (m) {
                int y = ctz128(m);
                m &= (m - 1);
                cands[ncand++] = y;
            }

            if (mode == HeuristicMode::MAX_FREEDOM || mode == HeuristicMode::MIN_FREEDOM) {
                for (int i = 0; i < ncand; ++i) {
                    int y = cands[i];
                    int x = p - y;
                    int prev = cur_bwd + y;
                    if (prev >= p) prev -= p;
                    u128 nrem = rem_mask ^ bit128(x);
                    u128 nrem_neg = rem_neg_mask ^ bit128(y);
                    u128 nfree = free_mask ^ bit128(prev);
                    int d1 = popcount128(nrem & rot_right_p(nfree, cur_fwd, p, p_mask));
                    int d2 = popcount128(nrem_neg & rot_right_p(nfree, prev, p, p_mask));
                    if (d1 == 0 || d2 == 0) {
                        scores[i] = -1;
                    } else {
                        int mn = (d1 < d2) ? d1 : d2;
                        scores[i] = (mn << 8) + (d1 + d2);
                    }
                }
                int idx_arr[128];
                int valid_n = 0;
                for (int i = 0; i < ncand; ++i) {
                    if (scores[i] >= 0) idx_arr[valid_n++] = i;
                }
                if (valid_n == 0) {
                    ++backtracks;
                    return false;
                }
                if (mode == HeuristicMode::MAX_FREEDOM) {
                    std::sort(idx_arr, idx_arr + valid_n, [&](int a, int b) {
                        return scores[a] > scores[b];
                    });
                } else {
                    std::sort(idx_arr, idx_arr + valid_n, [&](int a, int b) {
                        return scores[a] < scores[b];
                    });
                }
                for (int k = 0; k < valid_n; ++k) {
                    int y = cands[idx_arr[k]];
                    int x = p - y;
                    int prev = cur_bwd + y;
                    if (prev >= p) prev -= p;
                    sol[r_idx] = x;
                    if (dfs(l_idx, r_idx - 1, cur_fwd, prev,
                            rem_mask ^ bit128(x), rem_neg_mask ^ bit128(y),
                            free_mask ^ bit128(prev)))
                        return true;
                    if (timed_out) return false;
                }
                return false;
            } else if (mode == HeuristicMode::RANDOMIZED) {
                for (int i = ncand - 1; i > 0; --i) {
                    int j = rng.uniform(i + 1);
                    std::swap(cands[i], cands[j]);
                }
            }

            for (int i = 0; i < ncand; ++i) {
                int y = cands[i];
                int x = p - y;
                int prev = cur_bwd + y;
                if (prev >= p) prev -= p;
                sol[r_idx] = x;
                if (dfs(l_idx, r_idx - 1, cur_fwd, prev,
                        rem_mask ^ bit128(x), rem_neg_mask ^ bit128(y),
                        free_mask ^ bit128(prev)))
                    return true;
                if (timed_out) return false;
            }
            return false;
        }
    }

    DfsResult solve(u128 A_mask, u128 extra_forbidden = 0, bool break_zero_sum_sym = false) {
        DfsResult res;
        if (t == 0) {
            res.status = SolveStatus::FOUND;
            return res;
        }
        if (t == 1) {
            res.status = SolveStatus::FOUND;
            res.order = {ctz128(A_mask)};
            return res;
        }
        int S = sum_mask_p(A_mask, p);
        u128 free_mask = (p_mask ^ bit128(S)) & (~extra_forbidden);
        u128 rem_neg = neg_mask_p(A_mask, p);

        bool found = false;
        if (break_zero_sum_sym && S == 0 && extra_forbidden == 0) {
            // Cyclic-shift invariance when S == 0: WLOG fix a_1 = smallest element of A
            int x1 = ctz128(A_mask);
            if ((free_mask & bit128(x1)) != 0) {
                sol[0] = x1;
                found = dfs(1, t - 1, x1, 0,
                            A_mask ^ bit128(x1), rem_neg ^ bit128(p - x1),
                            free_mask ^ bit128(x1));
            }
        } else {
            found = dfs(0, t - 1, 0, S, A_mask, rem_neg, free_mask);
        }

        res.nodes = nodes;
        res.backtracks = backtracks;
        if (found) {
            res.status = SolveStatus::FOUND;
            res.order = sol;
            if (!verify_ordering(p, A_mask, res.order, extra_forbidden)) {
                std::cerr << "FATAL BUG: solver produced invalid ordering!\n";
                std::exit(99);
            }
        } else if (timed_out) {
            res.status = SolveStatus::BUDGET_EXCEEDED;
        } else {
            res.status = SolveStatus::UNSAT;
        }
        return res;
    }
};

// Exact solution counter (for small calibration tests)
static u64 count_exact_rec(int p, u128 p_mask, int cur, u128 rem_mask, u128 free_mask, int rem_cnt) {
    if (rem_cnt == 1) return 1;
    u128 valid = rem_mask & rot_right_p(free_mask, cur, p, p_mask);
    if (rem_cnt == 2) return static_cast<u64>(popcount128(valid));
    u64 total = 0;
    while (valid) {
        int x = ctz128(valid);
        valid &= (valid - 1);
        int nxt = cur + x;
        if (nxt >= p) nxt -= p;
        total += count_exact_rec(p, p_mask, nxt, rem_mask ^ bit128(x), free_mask ^ bit128(nxt), rem_cnt - 1);
    }
    return total;
}

static u64 count_exact(int p, u128 A_mask, u128 extra_forbidden = 0) {
    int t = popcount128(A_mask);
    if (t <= 1) return 1;
    int S = sum_mask_p(A_mask, p);
    u128 p_mask = make_p_mask(p);
    u128 free_mask = (p_mask ^ bit128(S)) & (~extra_forbidden);
    return count_exact_rec(p, p_mask, 0, A_mask, free_mask, t);
}

// ---------------------------------------------------------------------------
// Engine B: Knuth Sequential Importance Sampling (SIS) Hardness Estimator
// ---------------------------------------------------------------------------
struct SisStats {
    int trials = 0;
    int deaths = 0;
    double mean_depth = 0.0;
    double logN_est = -1e9;
    double mean_log_branch = 0.0;
    int min_depth = 999;
};

static SisStats eval_hardness_sis(int p, u128 A_mask, int K, Rng& rng) {
    SisStats st;
    st.trials = K;
    int t = popcount128(A_mask);
    if (t <= 1) {
        st.mean_depth = t;
        st.logN_est = 0.0;
        st.min_depth = t;
        return st;
    }
    u128 p_mask = make_p_mask(p);
    int S = sum_mask_p(A_mask, p);
    u128 init_free = p_mask ^ bit128(S);

    double max_log_w = -1e30;
    double log_ws[256];
    int n_surv = 0;
    double sum_depth = 0.0;
    double sum_log_b = 0.0;

    for (int tr = 0; tr < K; ++tr) {
        u128 rem = A_mask;
        u128 free_m = init_free;
        int cur = 0;
        double log_w = 0.0;
        int step = 0;
        bool alive = true;
        for (; step < t - 1; ++step) {
            u128 valid = rem & rot_right_p(free_m, cur, p, p_mask);
            int d = popcount128(valid);
            if (d == 0) {
                alive = false;
                break;
            }
            log_w += std::log(static_cast<double>(d));
            int pick = (d == 1) ? 0 : rng.uniform(d);
            int x = kth_bit128(valid, pick);
            rem ^= bit128(x);
            cur += x;
            if (cur >= p) cur -= p;
            free_m ^= bit128(cur);
        }
        sum_depth += alive ? t : step;
        if (!alive) {
            ++st.deaths;
            if (step < st.min_depth) st.min_depth = step;
        } else {
            if (t < st.min_depth) st.min_depth = t;
            if (n_surv < 256) log_ws[n_surv++] = log_w;
            if (log_w > max_log_w) max_log_w = log_w;
        }
        sum_log_b += log_w;
    }

    st.mean_depth = sum_depth / K;
    st.mean_log_branch = sum_log_b / K;
    if (n_surv > 0) {
        double sum_exp = 0.0;
        for (int i = 0; i < n_surv; ++i) sum_exp += std::exp(log_ws[i] - max_log_w);
        st.logN_est = max_log_w + std::log(sum_exp / K);
    } else {
        st.logN_est = -1e9;
    }
    return st;
}

// ---------------------------------------------------------------------------
// Engine C: Exact O(1)-Delta Adjacent-Swap + General-Swap Local Search Repair
// ---------------------------------------------------------------------------
struct LocalSearchResult {
    bool found = false;
    int steps = 0;
    int min_collisions = 999;
    std::vector<int> order;
};

static LocalSearchResult solve_local_search(int p, u128 A_mask, int max_steps, u64 seed) {
    LocalSearchResult res;
    std::vector<int> a = mask_to_vec(A_mask, p);
    int t = static_cast<int>(a.size());
    if (t <= 1) {
        res.found = true;
        res.min_collisions = 0;
        res.order = a;
        return res;
    }
    Rng rng(seed);
    for (int i = t - 1; i > 0; --i) std::swap(a[i], a[rng.uniform(i + 1)]);

    std::vector<int> s(t);
    int cnt[128] = {0};
    int cur = 0;
    int collisions = 0;
    for (int i = 0; i < t; ++i) {
        cur += a[i];
        if (cur >= p) cur -= p;
        s[i] = cur;
        if (cnt[cur] > 0) ++collisions;
        ++cnt[cur];
    }
    res.min_collisions = collisions;
    if (collisions == 0) {
        res.found = true;
        res.order = a;
        return res;
    }

    int last_swap_step[128] = {0};
    for (int step = 1; step <= max_steps; ++step) {
        // Scan all t-1 adjacent swaps for best delta
        int best_i = -1;
        int best_delta = 999;
        int ties = 0;
        for (int i = 0; i < t - 1; ++i) {
            int old_s = s[i];
            int new_s = old_s - a[i] + a[i + 1];
            if (new_s < 0) new_s += p;
            if (new_s >= p) new_s -= p;
            if (new_s == old_s) continue;
            // delta = (cnt[new_s] > 0 ? 1 : 0) - (cnt[old_s] > 1 ? 1 : 0)
            int delta = (cnt[new_s] > 0 ? 1 : 0) - (cnt[old_s] > 1 ? 1 : 0);
            bool tabu = (step - last_swap_step[i] < 4) && (collisions + delta > 0);
            if (tabu && delta >= 0) continue;
            if (delta < best_delta) {
                best_delta = delta;
                best_i = i;
                ties = 1;
            } else if (delta == best_delta) {
                if (rng.uniform(++ties) == 0) best_i = i;
            }
        }

        if (best_i >= 0 && (best_delta < 0 || (best_delta == 0 && rng.uniform(4) != 0))) {
            int i = best_i;
            int old_s = s[i];
            int new_s = old_s - a[i] + a[i + 1];
            if (new_s < 0) new_s += p;
            if (new_s >= p) new_s -= p;
            --cnt[old_s];
            ++cnt[new_s];
            s[i] = new_s;
            std::swap(a[i], a[i + 1]);
            collisions += best_delta;
            last_swap_step[i] = step;
        } else {
            // General swap (i, j) to escape local minimum
            int i = rng.uniform(t);
            int j = rng.uniform(t - 1);
            if (j >= i) ++j;
            if (i > j) std::swap(i, j);
            int delta_val = a[j] - a[i];
            if (delta_val < 0) delta_val += p;
            std::swap(a[i], a[j]);
            for (int k = i; k < j; ++k) {
                int old_s = s[k];
                int new_s = old_s + delta_val;
                if (new_s >= p) new_s -= p;
                if (cnt[old_s] > 1) --collisions;
                --cnt[old_s];
                if (cnt[new_s] > 0) ++collisions;
                ++cnt[new_s];
                s[k] = new_s;
            }
        }

        if (collisions < res.min_collisions) res.min_collisions = collisions;
        if (collisions == 0) {
            res.found = true;
            res.steps = step;
            res.order = a;
            if (!verify_ordering(p, A_mask, res.order)) {
                std::cerr << "FATAL BUG: local search produced invalid ordering!\n";
                std::exit(99);
            }
            return res;
        }
    }
    res.steps = max_steps;
    return res;
}

// ---------------------------------------------------------------------------
// Combined Escalation Verifier for any candidate subset A
// ---------------------------------------------------------------------------
struct HardCandidate {
    int p = 0;
    int t = 0;
    int sum_mod_p = 0;
    u128 mask = 0;
    std::string family;
    u64 lex_nodes = 0;
    u64 lex_bt = 0;
    u64 maxf_nodes = 0;
    u64 maxf_bt = 0;
    u64 minf_nodes = 0;
    u64 minf_bt = 0;
    u64 rand_bt = 0;
    int ls_steps = 0;
    bool solved = false;
    int sis_deaths = 0;
    int sis_trials = 0;
    double sis_logN = 0.0;
    double sis_mean_depth = 0.0;
    std::vector<int> witness_order;
};

static std::string format_set(int p, u128 mask) {
    auto v = mask_to_vec(mask, p);
    std::ostringstream oss;
    oss << "[";
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) oss << ",";
        oss << v[i];
    }
    oss << "]";
    return oss.str();
}

static HardCandidate full_evaluate_candidate(int p, u128 A_mask, const std::string& family, u64 budget = 500000) {
    HardCandidate hc;
    hc.p = p;
    hc.t = popcount128(A_mask);
    hc.sum_mod_p = sum_mask_p(A_mask, p);
    hc.mask = A_mask;
    hc.family = family;

    Rng rng(static_cast<u64>(p) * 1315423911ULL ^ static_cast<u64>(A_mask) ^ static_cast<u64>(A_mask >> 64));
    SisStats sis = eval_hardness_sis(p, A_mask, 128, rng);
    hc.sis_deaths = sis.deaths;
    hc.sis_trials = sis.trials;
    hc.sis_logN = sis.logN_est;
    hc.sis_mean_depth = sis.mean_depth;

    BidirDfsSolver s_lex(p, hc.t, budget, HeuristicMode::LEX, false, 1);
    auto r_lex = s_lex.solve(A_mask);
    hc.lex_nodes = r_lex.nodes;
    hc.lex_bt = r_lex.backtracks;

    BidirDfsSolver s_maxf(p, hc.t, budget, HeuristicMode::MAX_FREEDOM, false, 2);
    auto r_maxf = s_maxf.solve(A_mask);
    hc.maxf_nodes = r_maxf.nodes;
    hc.maxf_bt = r_maxf.backtracks;

    BidirDfsSolver s_minf(p, hc.t, budget, HeuristicMode::MIN_FREEDOM, false, 3);
    auto r_minf = s_minf.solve(A_mask);
    hc.minf_nodes = r_minf.nodes;
    hc.minf_bt = r_minf.backtracks;

    // Best of 4 randomized bidirectional MRV-DFS restarts (eliminates deterministic tie-breaking artifacts!)
    u64 best_rbt = budget;
    DfsResult r_rand_best;
    for (int rr = 0; rr < 4; ++rr) {
        BidirDfsSolver sr(p, hc.t, std::min<u64>(budget, 50000), HeuristicMode::RANDOMIZED, false, 100 + rr);
        auto r = sr.solve(A_mask);
        if (r.status == SolveStatus::FOUND && r.backtracks < best_rbt) {
            best_rbt = r.backtracks;
            r_rand_best = r;
            if (best_rbt == 0) break;
        }
    }
    hc.rand_bt = (r_rand_best.status == SolveStatus::FOUND) ? best_rbt : budget;

    auto r_ls = solve_local_search(p, A_mask, 20000, 42);
    hc.ls_steps = r_ls.steps;

    hc.solved = (r_lex.status == SolveStatus::FOUND) ||
                (r_maxf.status == SolveStatus::FOUND) ||
                (r_minf.status == SolveStatus::FOUND) ||
                (r_rand_best.status == SolveStatus::FOUND) ||
                r_ls.found;
    if (r_rand_best.status == SolveStatus::FOUND) hc.witness_order = r_rand_best.order;
    else if (r_minf.status == SolveStatus::FOUND) hc.witness_order = r_minf.order;
    else if (r_maxf.status == SolveStatus::FOUND) hc.witness_order = r_maxf.order;
    else if (r_lex.status == SolveStatus::FOUND) hc.witness_order = r_lex.order;
    else if (r_ls.found) hc.witness_order = r_ls.order;

    // If NONE of the four solved it, escalate aggressively!
    if (!hc.solved) {
        std::cerr << "\n!!! ESCALATION ALERT: candidate resisted fast solvers! p=" << p
                  << " t=" << hc.t << " sum=" << hc.sum_mod_p << " family=" << family
                  << " A=" << format_set(p, A_mask) << "\n";
        // Try 20 randomized DFS restarts with usability pruning + 500k local search
        for (int r = 0; r < 20 && !hc.solved; ++r) {
            BidirDfsSolver sr(p, hc.t, 2000000, HeuristicMode::RANDOMIZED, true, 1000 + r);
            auto rr = sr.solve(A_mask);
            if (rr.status == SolveStatus::FOUND) {
                hc.solved = true;
                std::cerr << "    -> Resolved by randomized DFS restart " << r << " in " << rr.nodes << " nodes.\n";
            } else if (rr.status == SolveStatus::UNSAT) {
                std::cerr << "    *** PROVED UNSAT BY EXACT DFS! p=" << p << " A=" << format_set(p, A_mask) << " ***\n";
                break;
            }
        }
        if (!hc.solved) {
            auto rls2 = solve_local_search(p, A_mask, 500000, 9999);
            if (rls2.found) {
                hc.solved = true;
                std::cerr << "    -> Resolved by extended local search in " << rls2.steps << " steps.\n";
            }
        }
        if (!hc.solved) {
            // Run exact B&B UNSAT prover (with symmetry breaking if sum == 0)
            BidirDfsSolver exact_s(p, hc.t, 50000000ULL, HeuristicMode::MIN_FREEDOM, true, 777);
            auto re = exact_s.solve(A_mask, 0, true);
            if (re.status == SolveStatus::FOUND) {
                hc.solved = true;
                std::cerr << "    -> Resolved by exact B&B in " << re.nodes << " nodes.\n";
            } else if (re.status == SolveStatus::UNSAT) {
                std::cerr << "    *** CONFIRMED EXACT UNSAT COUNTEREXAMPLE! p=" << p
                          << " A=" << format_set(p, A_mask) << " nodes=" << re.nodes << " ***\n";
            } else {
                std::cerr << "    *** STILL UNRESOLVED AFTER 50M NODES! p=" << p
                          << " A=" << format_set(p, A_mask) << " ***\n";
            }
        }
    }
    return hc;
}

// ---------------------------------------------------------------------------
// Calibration & Planted-Failure Self-Test
// ---------------------------------------------------------------------------
static int run_self_test() {
    std::cout << "[SELF-TEST] Calibrating bitmask solver against brute-force next_permutation...\n";
    int primes[] = {5, 7, 11, 13};
    Rng rng(20261229ULL);
    int checked = 0;
    for (int p : primes) {
        int max_t = std::min(p - 1, 8);
        for (int t = 2; t <= max_t; ++t) {
            for (int trial = 0; trial < 12; ++trial) {
                std::vector<int> pool(p - 1);
                std::iota(pool.begin(), pool.end(), 1);
                for (int i = p - 2; i > 0; --i) std::swap(pool[i], pool[rng.uniform(i + 1)]);
                std::vector<int> A(pool.begin(), pool.begin() + t);
                std::sort(A.begin(), A.end());
                u128 A_mask = vec_to_mask(A);

                // Brute force count
                u64 bf_count = 0;
                std::vector<int> perm = A;
                do {
                    if (verify_ordering(p, A_mask, perm)) ++bf_count;
                } while (std::next_permutation(perm.begin(), perm.end()));

                // Exact bitmask count
                u64 fast_count = count_exact(p, A_mask);
                if (bf_count != fast_count) {
                    std::cerr << "VIOLATION: count mismatch p=" << p << " A=" << format_set(p, A_mask)
                              << " bf=" << bf_count << " fast=" << fast_count << "\n";
                    return 10;
                }

                // Check all 4 DFS modes + local search find valid ordering whenever bf_count > 0
                if (bf_count > 0) {
                    for (int m = 0; m < 4; ++m) {
                        BidirDfsSolver s(p, t, 100000, static_cast<HeuristicMode>(m), true, 17 + m);
                        auto r = s.solve(A_mask, 0, true);
                        if (r.status != SolveStatus::FOUND || !verify_ordering(p, A_mask, r.order)) {
                            std::cerr << "VIOLATION: DFS mode " << m << " missed valid ordering!\n";
                            return 10;
                        }
                    }
                    auto ls = solve_local_search(p, A_mask, 5000, 123);
                    if (!ls.found || !verify_ordering(p, A_mask, ls.order)) {
                        std::cerr << "VIOLATION: local search failed small valid instance!\n";
                        return 10;
                    }
                }
                ++checked;
            }
        }
    }
    std::cout << "[SELF-TEST] Exact brute-force count cross-check PASSED on " << checked << " instances.\n";

    // Planted UNSAT test: p=11, A={1,2,3,4,5,6,7,8,9,10} (t=10, sum=0) with 2 extra forbidden residues {3, 7}.
    // Since t=10 requires 9 distinct intermediate prefix sums in {1..10}, forbidding 2 residues leaves only 8 -> UNSAT!
    {
        int p = 11;
        u128 A_mask = make_p_mask(p) ^ 1;
        u128 forb = bit128(3) | bit128(7);
        u64 cnt_forb = count_exact(p, A_mask, forb);
        BidirDfsSolver s(p, 10, 1000000, HeuristicMode::MIN_FREEDOM, true, 1);
        auto r = s.solve(A_mask, forb, false);
        if (cnt_forb != 0 || r.status != SolveStatus::UNSAT) {
            std::cerr << "VIOLATION: planted UNSAT pigeonhole case was NOT detected as UNSAT!\n";
            return 10;
        }
        // Non-trivial planted UNSAT: p=7, A={1,2,3,4} (sum=3), forbid {1,2,4} -> s_1 must be in {1,2,3,4} but 3=S and 1,2,4 forbidden -> UNSAT!
        u128 A2 = bit128(1) | bit128(2) | bit128(3) | bit128(4);
        u128 forb2 = bit128(1) | bit128(2) | bit128(4);
        BidirDfsSolver s2(7, 4, 10000, HeuristicMode::LEX, true, 1);
        auto r2 = s2.solve(A2, forb2, false);
        if (r2.status != SolveStatus::UNSAT) {
            std::cerr << "VIOLATION: planted UNSAT step-1 case was NOT detected as UNSAT!\n";
            return 10;
        }
        // Non-trivial deep planted UNSAT: p=11, A={1,2,4,8,9} (t=5, sum=2), forbid {1,5,6,7,8,9,10} -> only 4 free residues {0,3,4} (3 free, need 4) -> wait let's forbid 6 residues so 4 free residues exist:
        // Verify against brute force on p=11, t=6 with 4 forbidden residues until we find a non-trivial UNSAT with valid step-1 moves!
        int found_nontriv_unsat = 0;
        for (int trial = 0; trial < 200; ++trial) {
            u128 Am = 0;
            while (popcount128(Am) < 6) Am |= bit128(1 + rng.uniform(10));
            int S = sum_mask_p(Am, 11);
            u128 F = 0;
            while (popcount128(F) < 4) {
                int r0 = rng.uniform(11);
                if (r0 != S) F |= bit128(r0);
            }
            u64 c = count_exact(11, Am, F);
            BidirDfsSolver stest(11, 6, 100000, HeuristicMode::MIN_FREEDOM, true, 5);
            auto rtest = stest.solve(Am, F, false);
            if (c == 0) {
                if (rtest.status != SolveStatus::UNSAT) {
                    std::cerr << "VIOLATION: missed non-trivial UNSAT!\n";
                    return 10;
                }
                ++found_nontriv_unsat;
            } else {
                if (rtest.status != SolveStatus::FOUND || !verify_ordering(11, Am, rtest.order, F)) {
                    std::cerr << "VIOLATION: missed non-trivial SAT with forbidden set!\n";
                    return 10;
                }
            }
        }
        std::cout << "[SELF-TEST] Non-trivial forbidden-residue cross-check PASSED (detected "
                  << found_nontriv_unsat << " UNSAT + " << (200 - found_nontriv_unsat) << " SAT).\n";
    }

    // Verify Knuth SIS unbiasedness on p=11, t=7
    {
        int p = 11;
        u128 Am = vec_to_mask({1, 2, 3, 4, 7, 8, 9}); // zero-sum symmetric-ish
        u64 exact_N = count_exact(p, Am);
        double sum_N = 0.0;
        int reps = 200;
        for (int r = 0; r < reps; ++r) {
            auto st = eval_hardness_sis(p, Am, 64, rng);
            if (st.logN_est > -1e8) sum_N += std::exp(st.logN_est);
        }
        double est_N = sum_N / reps;
        double rel_err = std::abs(est_N - static_cast<double>(exact_N)) / static_cast<double>(exact_N);
        std::cout << "[SELF-TEST] Knuth SIS check (p=11, t=7): exact=" << exact_N
                  << " est=" << std::fixed << std::setprecision(1) << est_N
                  << " rel_err=" << std::setprecision(4) << rel_err << "\n";
        if (rel_err > 0.15) {
            std::cerr << "VIOLATION: SIS estimator drifted > 15% from exact count!\n";
            return 10;
        }
    }

    std::cout << "CONTROL_OK\n";
    return 0;
}

// ---------------------------------------------------------------------------
// Structured Adversarial Family Generators
// ---------------------------------------------------------------------------
static int mod_pow(int base, int exp, int mod) {
    int res = 1;
    base %= mod;
    while (exp > 0) {
        if (exp & 1) res = (res * base) % mod;
        base = (base * base) % mod;
        exp >>= 1;
    }
    return res;
}

static int primitive_root(int p) {
    std::vector<int> fac;
    int phi = p - 1, n = phi;
    for (int i = 2; i * i <= n; ++i) {
        if (n % i == 0) {
            fac.push_back(i);
            while (n % i == 0) n /= i;
        }
    }
    if (n > 1) fac.push_back(n);
    for (int g = 2; g < p; ++g) {
        bool ok = true;
        for (int f : fac) {
            if (mod_pow(g, phi / f, p) == 1) { ok = false; break; }
        }
        if (ok) return g;
    }
    return 2;
}

struct FamilyInstance {
    u128 mask;
    std::string label;
};

static std::vector<FamilyInstance> generate_structured_families(int p, u64 seed) {
    std::vector<FamilyInstance> out;
    Rng rng(seed);
    int min_t = 21;
    int max_t = p - 6;
    if (max_t < min_t) return out;

    // 1. Symmetric intervals {-k..-1, 1..k} for 2k in [min_t, max_t]
    for (int k = (min_t + 1) / 2; 2 * k <= max_t; ++k) {
        u128 m = 0;
        for (int x = 1; x <= k; ++x) m |= bit128(x) | bit128(p - x);
        out.push_back({m, "sym_interval_2k=" + std::to_string(2 * k)});
    }

    // 2. Shifted symmetric intervals / middle intervals {a..a+k-1} U {-a..-a-k+1}
    for (int k = 11; 2 * k <= max_t; k += 2) {
        for (int start : {2, 3, p / 6, p / 4, (p - 1) / 2 - k + 1}) {
            if (start < 1 || start + k - 1 > (p - 1) / 2) continue;
            u128 m = 0;
            for (int x = start; x < start + k; ++x) m |= bit128(x) | bit128(p - x);
            if (popcount128(m) >= min_t && popcount128(m) <= max_t)
                out.push_back({m, "sym_band_s" + std::to_string(start) + "_2k=" + std::to_string(2 * k)});
        }
    }

    // 3. Unions of 2-3 APs / intervals (both zero-sum adjusted and raw)
    for (int trial = 0; trial < 40; ++trial) {
        int n_aps = 2 + (trial % 2);
        int target_t = min_t + rng.uniform(max_t - min_t + 1);
        u128 m = 0;
        int each = std::max(5, target_t / n_aps);
        for (int j = 0; j < n_aps; ++j) {
            int d = 1 + rng.uniform(4);
            int s0 = 1 + rng.uniform(p - 1);
            for (int step = 0; step < each; ++step) {
                int v = (s0 + step * d) % p;
                if (v != 0) m |= bit128(v);
            }
        }
        int sz = popcount128(m);
        if (sz >= min_t && sz <= max_t) {
            out.push_back({m, "union_AP_raw_t=" + std::to_string(sz)});
            // Adjust one element to make sum == 0 mod p
            int S = sum_mask_p(m, p);
            if (S != 0) {
                // Find x in m such that y = (x - S) mod p is nonzero and not in m
                u128 mm = m;
                while (mm) {
                    int x = ctz128(mm);
                    mm &= (mm - 1);
                    int y = (x - S + p) % p;
                    if (y != 0 && (m & bit128(y)) == 0) {
                        u128 m0 = (m ^ bit128(x)) | bit128(y);
                        out.push_back({m0, "union_AP_zsum_t=" + std::to_string(sz)});
                        break;
                    }
                }
            }
        }
    }

    // 4. Quadratic residues (QR_p) & multiplicative subgroup cosets + perturbations
    int g = primitive_root(p);
    std::vector<int> powg(p - 1);
    powg[0] = 1;
    for (int i = 1; i < p - 1; ++i) powg[i] = (powg[i - 1] * g) % p;

    for (int idx : {2, 3, 4, 6}) {
        if ((p - 1) % idx != 0) continue;
        int ord = (p - 1) / idx;
        // Take union of c cosets
        for (int c = 1; c < idx; ++c) {
            int sz = c * ord;
            if (sz < min_t - 3 || sz > max_t + 3) continue;
            u128 base = 0;
            for (int r = 0; r < c; ++r) {
                for (int k = 0; k < ord; ++k) base |= bit128(powg[k * idx + r]);
            }
            if (popcount128(base) >= min_t && popcount128(base) <= max_t) {
                out.push_back({base, "coset_idx" + std::to_string(idx) + "_c" + std::to_string(c)});
            }
            // Perturbations: add/remove 1..3 elements
            for (int pt = 0; pt < 15; ++pt) {
                u128 m = base;
                int swaps = 1 + (pt % 3);
                for (int s = 0; s < swaps; ++s) {
                    int x = 1 + rng.uniform(p - 1);
                    m ^= bit128(x);
                }
                int msz = popcount128(m);
                if (msz >= min_t && msz <= max_t) {
                    out.push_back({m, "coset_pert_idx" + std::to_string(idx) + "_t=" + std::to_string(msz)});
                }
            }
        }
    }

    // 5. Dense symmetric sets (t near p-7) & random symmetric sets
    for (int k = (min_t + 1) / 2; 2 * k <= max_t; k += std::max(1, (max_t - min_t) / 16)) {
        for (int rep = 0; rep < 3; ++rep) {
            std::vector<int> pairs((p - 1) / 2);
            std::iota(pairs.begin(), pairs.end(), 1);
            for (int i = (int)pairs.size() - 1; i > 0; --i) std::swap(pairs[i], pairs[rng.uniform(i + 1)]);
            u128 m = 0;
            for (int i = 0; i < k; ++i) m |= bit128(pairs[i]) | bit128(p - pairs[i]);
            out.push_back({m, "rand_sym_2k=" + std::to_string(2 * k)});
        }
    }

    // 6. Dense sets near upper danger boundary t = p - 6, p - 7, p - 8 (both zero-sum and arbitrary)
    for (int miss = 6; miss <= std::min(12, p - min_t); ++miss) {
        for (int rep = 0; rep < 8; ++rep) {
            u128 m = make_p_mask(p) ^ 1;
            // Remove `miss` elements: either contiguous interval, symmetric pairs, or random
            if (rep == 0) {
                for (int x = 1; x <= miss; ++x) m ^= bit128(x);
            } else if (rep == 1 && miss % 2 == 0) {
                for (int x = 1; x <= miss / 2; ++x) m ^= bit128(x) | bit128(p - x);
            } else {
                int removed = 0;
                while (removed < miss) {
                    int x = 1 + rng.uniform(p - 1);
                    if (m & bit128(x)) { m ^= bit128(x); ++removed; }
                }
            }
            if (popcount128(m) >= min_t && popcount128(m) <= max_t) {
                out.push_back({m, "dense_miss" + std::to_string(miss) + "_r" + std::to_string(rep)});
            }
        }
    }

    // 7. Exact High-Obstruction Family A: Opposite-free zero-sum holes H = F_p^* \ A
    //    (6 <= |H| <= (p-1)/2, sum(H) = 0 mod p, H cap (-H) = empty)
    int half = (p - 1) / 2;
    u128 full_star = make_p_mask(p) ^ 1;
    // 7a. Canonical arithmetic hole H = {1, ..., h-1, -h(h-1)/2 mod p} (and dilated/shifted variants)
    for (int h = 6; h <= half; ++h) {
        int s = (h * (h - 1) / 2) % p;
        int last = (p - s) % p;
        if (last != 0 && last > h - 1 && (p - last) > h - 1) {
            u128 H = bit128(last);
            bool ok = true;
            for (int x = 1; x <= h - 1; ++x) {
                if ((H & bit128(x)) || (H & bit128(p - x))) { ok = false; break; }
                H |= bit128(x);
            }
            if (ok && popcount128(H) == h) {
                u128 A = full_star ^ H;
                if (popcount128(A) >= min_t && popcount128(A) <= max_t)
                    out.push_back({A, "oppfree_arith_hole_h=" + std::to_string(h)});
            }
        }
        // Also try shifted opposite-free arithmetic holes {d+1..d+h-1, last}
        for (int shift : {2, 3, 5, p / 6}) {
            if (shift + h - 1 > half) continue;
            int sh_s = 0;
            u128 H = 0;
            for (int x = shift; x < shift + h - 1; ++x) { H |= bit128(x); sh_s += x; }
            int need = (p - (sh_s % p)) % p;
            if (need != 0 && !(H & bit128(need)) && !(H & bit128(p - need))) {
                H |= bit128(need);
                u128 A = full_star ^ H;
                if (popcount128(A) >= min_t && popcount128(A) <= max_t)
                    out.push_back({A, "oppfree_shift_hole_h=" + std::to_string(h)});
            }
        }
    }

    // 7b. Unions of disjoint zero triples {u, v, -(u+v)} in H with H cap (-H) = empty, plus sum-preserving perturbations
    for (int n_triples = 2; 3 * n_triples <= half; ++n_triples) {
        for (int rep = 0; rep < 8; ++rep) {
            u128 H = 0;
            u128 forb = 0; // elements in H or -H
            int built = 0;
            for (int tries = 0; tries < 400 && built < n_triples; ++tries) {
                int u = 1 + rng.uniform(p - 1);
                if (forb & bit128(u)) continue;
                int v = 1 + rng.uniform(p - 1);
                if (v == u || v == p - u || (forb & bit128(v))) continue;
                int w = (p - ((u + v) % p)) % p;
                if (w == 0 || w == u || w == v || w == p - u || w == p - v || (forb & bit128(w))) continue;
                H |= bit128(u) | bit128(v) | bit128(w);
                forb |= bit128(u) | bit128(p - u) | bit128(v) | bit128(p - v) | bit128(w) | bit128(p - w);
                ++built;
            }
            if (built == n_triples) {
                u128 A = full_star ^ H;
                if (popcount128(A) >= min_t && popcount128(A) <= max_t) {
                    out.push_back({A, "oppfree_triples_h=" + std::to_string(3 * n_triples)});
                    // Perturb H preserving sum=0 and H cap (-H) = empty via 2-for-2 swaps
                    u128 Hp = H;
                    for (int ps = 0; ps < 10; ++ps) {
                        int szH = popcount128(Hp);
                        int i1 = rng.uniform(szH), i2 = rng.uniform(szH - 1);
                        if (i2 >= i1) ++i2;
                        int x1 = kth_bit128(Hp, i1), x2 = kth_bit128(Hp, i2);
                        u128 Hw = Hp ^ bit128(x1) ^ bit128(x2);
                        u128 Hneg = neg_mask_p(Hw, p);
                        int tsum = (x1 + x2) % p;
                        for (int tr = 0; tr < 32; ++tr) {
                            int y1 = 1 + rng.uniform(p - 1);
                            if ((Hw | Hneg) & bit128(y1)) continue;
                            int y2 = (tsum - y1 + p) % p;
                            if (y2 == 0 || y2 == y1 || y2 == p - y1 || ((Hw | Hneg) & bit128(y2))) continue;
                            Hp = Hw | bit128(y1) | bit128(y2);
                            break;
                        }
                    }
                    u128 Ap = full_star ^ Hp;
                    if (popcount128(Ap) >= min_t && popcount128(Ap) <= max_t)
                        out.push_back({Ap, "oppfree_triples_pert_h=" + std::to_string(3 * n_triples)});
                }
            }
        }
    }

    // 7c. General random opposite-free zero-sum holes across h = 6..half (including maximally skew |A| = (p-1)/2!)
    for (int h : {6, 7, 8, 9, 10, 12, half / 2, half - 2, half - 1, half}) {
        if (h < 6 || h > half) continue;
        for (int rep = 0; rep < 6; ++rep) {
            u128 H = 0;
            for (int tries = 0; tries < 80 && popcount128(H) != h; ++tries) {
                H = 0;
                std::vector<int> pairs(half);
                std::iota(pairs.begin(), pairs.end(), 1);
                for (int i = half - 1; i > 0; --i) std::swap(pairs[i], pairs[rng.uniform(i + 1)]);
                int s = 0;
                for (int i = 0; i < h - 1; ++i) {
                    int v = rng.uniform(2) ? pairs[i] : (p - pairs[i]);
                    H |= bit128(v);
                    s = (s + v) % p;
                }
                int need = (p - s) % p;
                if (need != 0 && !(H & bit128(need)) && !(H & bit128(p - need))) {
                    H |= bit128(need);
                }
            }
            if (popcount128(H) == h) {
                u128 A = full_star ^ H;
                if (popcount128(A) >= min_t && popcount128(A) <= max_t) {
                    std::string tag = (h == half) ? "skew_zsum_half" : ("oppfree_rand_hole_h=" + std::to_string(h));
                    out.push_back({A, tag});
                }
            }
        }
    }

    // 8. Exact High-Obstruction Family B: Nonzero T = sum(A) with T in -A, T in A, and T in A cap (-A)
    for (int t_target : {min_t, (min_t + max_t) / 2, half, max_t - 2, max_t}) {
        if (t_target < min_t || t_target > max_t) continue;
        for (int variant = 0; variant < 3; ++variant) {
            // variant 0: T in -A (and T not in A); variant 1: T in A (and -T not in A); variant 2: BOTH T and -T in A
            for (int rep = 0; rep < 6; ++rep) {
                int T = 1 + rng.uniform(p - 1);
                u128 m = 0;
                int s = 0;
                if (variant == 0) {
                    m |= bit128(p - T); s = p - T;
                } else if (variant == 1) {
                    m |= bit128(T); s = T;
                } else {
                    m |= bit128(T) | bit128(p - T); s = 0;
                }
                u128 forbid_elem = 0;
                if (variant == 0) forbid_elem = bit128(T);
                else if (variant == 1) forbid_elem = bit128(p - T);

                bool ok = false;
                for (int tries = 0; tries < 100 && !ok; ++tries) {
                    u128 cur = m;
                    int cs = s;
                    while (popcount128(cur) < t_target - 1) {
                        int x = 1 + rng.uniform(p - 1);
                        if ((cur | forbid_elem) & bit128(x)) continue;
                        cur |= bit128(x);
                        cs = (cs + x) % p;
                    }
                    int need = (T - cs + p) % p;
                    if (need != 0 && !((cur | forbid_elem) & bit128(need))) {
                        cur |= bit128(need);
                        if (popcount128(cur) == t_target && sum_mask_p(cur, p) == T) {
                            std::string vtag = (variant == 0) ? "T_in_negA" : (variant == 1 ? "T_in_posA" : "T_in_bothA");
                            out.push_back({cur, vtag + "_t=" + std::to_string(t_target)});
                            ok = true;
                        }
                    }
                }
            }
        }
    }

    return out;
}

// ---------------------------------------------------------------------------
// Direct Simulated Annealing / Evolutionary Hardness Maximizer
// ---------------------------------------------------------------------------
// Two modes:
//   Mode 0 ("SYMMETRIC"): maintain A = -A of size 2k (automatically sum == 0!)
//   Mode 1 ("ZEROSUM"):   maintain arbitrary A of size t with sum(A) == 0 mod p
//   Mode 2 ("FREE"):      maintain arbitrary A of size t in [min_t, max_t]
//   Mode 3 ("OPPFREE_H"): maintain H = F_p^* \ A opposite-free (H cap -H = empty) with sum(H) == 0 mod p
//   Mode 4 ("T_IN_BOTH"): maintain nonzero-sum A with T = sum(A) in A cap (-A)

struct SaConfig {
    int p;
    int t_init;
    int min_t;
    int max_t;
    int mode; // 0 = SYMMETRIC, 1 = ZEROSUM, 2 = FREE, 3 = OPPFREE_H, 4 = T_IN_BOTH
    int steps;
    u64 seed;
};

struct SaResult {
    HardCandidate best;
    u64 evals = 0;
    u64 max_min_bt = 0; // max over visited sets of min(lex_bt, maxf_bt)
    u64 max_lex_bt = 0;
    double max_death_rate = 0.0;
    double min_logN = 1e9;
    bool unsat_found = false;
};

static double score_subset(int p, u128 mask, Rng& rng,
                           u64& out_lex_bt, u64& out_maxf_bt, u64& out_minf_bt, u64& out_rand_bt,
                           int& out_deaths, double& out_logN, bool& out_hard_trigger) {
    int t = popcount128(mask);
    // 1. Fast Knuth SIS (32 rollouts)
    SisStats sis = eval_hardness_sis(p, mask, 32, rng);
    out_deaths = sis.deaths;
    out_logN = sis.logN_est;

    // 2. Fast bidirectional MRV-DFS: MIN_FREEDOM Warnsdorff + 2 randomized MRV restarts (defeats deterministic tie-break overfitting!)
    BidirDfsSolver s3(p, t, 800, HeuristicMode::MIN_FREEDOM, false, 3);
    auto r3 = s3.solve(mask);
    out_minf_bt = r3.backtracks;
    out_lex_bt = r3.backtracks;
    out_maxf_bt = r3.backtracks;

    BidirDfsSolver sr1(p, t, 800, HeuristicMode::RANDOMIZED, false, rng.next());
    auto rr1 = sr1.solve(mask);
    BidirDfsSolver sr2(p, t, 800, HeuristicMode::RANDOMIZED, false, rng.next());
    auto rr2 = sr2.solve(mask);
    u64 rbt = std::min<u64>(rr1.status == SolveStatus::FOUND ? rr1.backtracks : u64(800),
                            rr2.status == SolveStatus::FOUND ? rr2.backtracks : u64(800));
    out_rand_bt = rbt;

    // Escalate ONLY when Warnsdorff AND BOTH randomized restarts fail or take >= 50 backtracks!
    bool all_unsolved = (r3.status != SolveStatus::FOUND) &&
                        (rr1.status != SolveStatus::FOUND) &&
                        (rr2.status != SolveStatus::FOUND);
    u64 min_true_bt = std::min<u64>(r3.status == SolveStatus::FOUND ? r3.backtracks : u64(800), rbt);
    out_hard_trigger = all_unsolved || (min_true_bt >= 50);

    // Smooth composite hardness score: heavily rewards TRUE multi-restart hardness + SIS death rate + low logN
    double death_rate = static_cast<double>(sis.deaths) / 32.0;
    double depth_penalty = (static_cast<double>(t) - sis.mean_depth) / static_cast<double>(t);
    double logN_term = (sis.logN_est > -1e8) ? (-0.05 * sis.logN_est) : 4.0;
    double bt_term = 6.0 * std::log1p(static_cast<double>(min_true_bt)) +
                     2.0 * std::log1p(static_cast<double>(rbt)) +
                     1.0 * std::log1p(static_cast<double>(r3.backtracks));
    double unsolved_bonus = all_unsolved ? 100.0 : 0.0;

    return 8.0 * death_rate + 6.0 * depth_penalty + logN_term + bt_term + unsolved_bonus;
}

static SaResult run_sa_chain(const SaConfig& cfg) {
    Rng rng(cfg.seed);
    int p = cfg.p;
    int half = (p - 1) / 2;

    // Initialize mask
    u128 cur = 0;
    if (cfg.mode == 0) {
        // Symmetric A = -A of size 2k
        int k = cfg.t_init / 2;
        while (popcount128(cur) < 2 * k) {
            int x = 1 + rng.uniform(half);
            cur |= bit128(x) | bit128(p - x);
        }
    } else if (cfg.mode == 1) {
        // Zero-sum A of size t_init
        while (popcount128(cur) < cfg.t_init - 1) {
            cur |= bit128(1 + rng.uniform(p - 1));
        }
        int S = sum_mask_p(cur, p);
        int need = (p - S) % p;
        if (need != 0 && (cur & bit128(need)) == 0) {
            cur |= bit128(need);
        } else {
            // Adjust by replacing one element
            while (popcount128(cur) < cfg.t_init) cur |= bit128(1 + rng.uniform(p - 1));
            for (int tries = 0; tries < 200; ++tries) {
                int S2 = sum_mask_p(cur, p);
                if (S2 == 0) break;
                int x = kth_bit128(cur, rng.uniform(cfg.t_init));
                int y = (x - S2 + p) % p;
                if (y != 0 && (cur & bit128(y)) == 0) {
                    cur = (cur ^ bit128(x)) | bit128(y);
                    break;
                }
                // random swap to escape
                int z = 1 + rng.uniform(p - 1);
                if ((cur & bit128(z)) == 0) cur = (cur ^ bit128(x)) | bit128(z);
            }
        }
    } else if (cfg.mode == 3) {
        // Opposite-free zero-sum hole H of size h = (p - 1) - t_init (with h <= half)
        int h = (p - 1) - cfg.t_init;
        if (h < 6) h = 6;
        if (h > half) h = half;
        u128 full_star = make_p_mask(p) ^ 1;
        u128 H = 0;
        for (int tries = 0; tries < 200 && popcount128(H) != h; ++tries) {
            H = 0;
            std::vector<int> pairs(half);
            std::iota(pairs.begin(), pairs.end(), 1);
            for (int i = half - 1; i > 0; --i) std::swap(pairs[i], pairs[rng.uniform(i + 1)]);
            int s = 0;
            for (int i = 0; i < h - 1; ++i) {
                int v = rng.uniform(2) ? pairs[i] : (p - pairs[i]);
                H |= bit128(v);
                s = (s + v) % p;
            }
            int need = (p - s) % p;
            if (need != 0 && !(H & bit128(need)) && !(H & bit128(p - need))) {
                H |= bit128(need);
            }
        }
        if (popcount128(H) == h) cur = full_star ^ H;
        else {
            while (popcount128(cur) < cfg.t_init) cur |= bit128(1 + rng.uniform(p - 1));
        }
    } else if (cfg.mode == 4) {
        // Nonzero T = sum(A) with BOTH T and -T in A (fixed T = 1 WLOG by dilation!)
        int T = 1;
        cur = bit128(T) | bit128(p - T);
        for (int tries = 0; tries < 200; ++tries) {
            u128 m = cur;
            int s = 0;
            while (popcount128(m) < cfg.t_init - 1) {
                int x = 1 + rng.uniform(p - 1);
                if (m & bit128(x)) continue;
                m |= bit128(x);
                s = (s + x) % p;
            }
            int need = (T - s + p) % p;
            if (need != 0 && !(m & bit128(need))) {
                cur = m | bit128(need);
                break;
            }
        }
    } else {
        // Free subset of size t_init
        while (popcount128(cur) < cfg.t_init) {
            cur |= bit128(1 + rng.uniform(p - 1));
        }
    }

    u64 lex_bt = 0, maxf_bt = 0, minf_bt = 0, rand_bt = 0;
    int deaths = 0;
    double logN = 0.0;
    bool hard_trig = false;
    double cur_score = score_subset(p, cur, rng, lex_bt, maxf_bt, minf_bt, rand_bt, deaths, logN, hard_trig);

    u128 best_mask = cur;
    double best_score = cur_score;
    SaResult res;
    res.evals = 1;
    res.max_lex_bt = lex_bt;
    res.max_min_bt = std::min(minf_bt, rand_bt);
    res.max_death_rate = deaths / 32.0;
    if (logN > -1e8 && logN < res.min_logN) res.min_logN = logN;

    double T0 = 2.5, T1 = 0.05;
    for (int step = 1; step <= cfg.steps; ++step) {
        u128 nxt = cur;
        int sz = popcount128(cur);

        if (cfg.mode == 0) {
            // Swap one symmetric pair {x, p-x} out for {y, p-y} in
            int k_in = sz / 2;
            int k_out = half - k_in;
            if (k_in == 0 || k_out == 0) break;
            // Pick an in-pair and out-pair
            int x = 0, y = 0;
            for (int tries = 0; tries < 64; ++tries) {
                int c = 1 + rng.uniform(half);
                if (cur & bit128(c)) { x = c; break; }
            }
            for (int tries = 0; tries < 64; ++tries) {
                int c = 1 + rng.uniform(half);
                if (!(cur & bit128(c))) { y = c; break; }
            }
            if (x == 0 || y == 0) continue;
            nxt = (cur ^ bit128(x) ^ bit128(p - x)) | bit128(y) | bit128(p - y);
        } else if (cfg.mode == 1) {
            // Zero-sum preserving 2-for-2 swap: pick x1, x2 in cur; pick y1 not in cur; y2 = (x1 + x2 - y1) mod p
            int i1 = rng.uniform(sz);
            int i2 = rng.uniform(sz - 1);
            if (i2 >= i1) ++i2;
            int x1 = kth_bit128(cur, i1);
            int x2 = kth_bit128(cur, i2);
            u128 without = cur ^ bit128(x1) ^ bit128(x2);
            int target_sum = (x1 + x2) % p;
            bool ok = false;
            for (int tries = 0; tries < 24; ++tries) {
                int y1 = 1 + rng.uniform(p - 1);
                if (without & bit128(y1)) continue;
                int y2 = (target_sum - y1 + p) % p;
                if (y2 == 0 || y2 == y1 || (without & bit128(y2))) continue;
                nxt = without | bit128(y1) | bit128(y2);
                ok = true;
                break;
            }
            if (!ok) continue;
        } else if (cfg.mode == 3) {
            // Opposite-free zero-sum hole H = F_p^* \ cur: 2-for-2 sum-preserving opp-free swap in H!
            u128 full_star = make_p_mask(p) ^ 1;
            u128 H = full_star ^ cur;
            int szH = popcount128(H);
            if (szH < 3) continue;
            int i1 = rng.uniform(szH);
            int i2 = rng.uniform(szH - 1);
            if (i2 >= i1) ++i2;
            int x1 = kth_bit128(H, i1);
            int x2 = kth_bit128(H, i2);
            u128 Hw = H ^ bit128(x1) ^ bit128(x2);
            u128 Hneg = neg_mask_p(Hw, p);
            int tsum = (x1 + x2) % p;
            bool ok = false;
            for (int tries = 0; tries < 32; ++tries) {
                int y1 = 1 + rng.uniform(p - 1);
                if ((Hw | Hneg) & bit128(y1)) continue;
                int y2 = (tsum - y1 + p) % p;
                if (y2 == 0 || y2 == y1 || y2 == p - y1 || ((Hw | Hneg) & bit128(y2))) continue;
                u128 Hn = Hw | bit128(y1) | bit128(y2);
                nxt = full_star ^ Hn;
                ok = true;
                break;
            }
            if (!ok) continue;
        } else if (cfg.mode == 4) {
            // Keep T = 1 and p - 1 inside A, do sum-preserving 2-for-2 swap on A \ {1, p-1}!
            u128 movable = cur & ~(bit128(1) | bit128(p - 1));
            int szm = popcount128(movable);
            if (szm < 2) continue;
            int i1 = rng.uniform(szm);
            int i2 = rng.uniform(szm - 1);
            if (i2 >= i1) ++i2;
            int x1 = kth_bit128(movable, i1);
            int x2 = kth_bit128(movable, i2);
            u128 without = cur ^ bit128(x1) ^ bit128(x2);
            int target_sum = (x1 + x2) % p;
            bool ok = false;
            for (int tries = 0; tries < 24; ++tries) {
                int y1 = 1 + rng.uniform(p - 1);
                if (without & bit128(y1)) continue;
                int y2 = (target_sum - y1 + p) % p;
                if (y2 == 0 || y2 == y1 || (without & bit128(y2))) continue;
                nxt = without | bit128(y1) | bit128(y2);
                ok = true;
                break;
            }
            if (!ok) continue;
        } else {
            // Free mode: swap 1 element (70%), add 1 (15%), remove 1 (15%)
            int op = rng.uniform(20);
            if (op < 14 || (op < 17 && sz >= cfg.max_t) || (op >= 17 && sz <= cfg.min_t)) {
                int x = kth_bit128(cur, rng.uniform(sz));
                int y = 0;
                for (int tries = 0; tries < 32; ++tries) {
                    int c = 1 + rng.uniform(p - 1);
                    if (!(cur & bit128(c))) { y = c; break; }
                }
                if (y == 0) continue;
                nxt = (cur ^ bit128(x)) | bit128(y);
            } else if (op < 17) {
                int y = 0;
                for (int tries = 0; tries < 32; ++tries) {
                    int c = 1 + rng.uniform(p - 1);
                    if (!(cur & bit128(c))) { y = c; break; }
                }
                if (y == 0) continue;
                nxt = cur | bit128(y);
            } else {
                int x = kth_bit128(cur, rng.uniform(sz));
                nxt = cur ^ bit128(x);
            }
        }

        u64 n_lex_bt = 0, n_maxf_bt = 0, n_minf_bt = 0, n_rand_bt = 0;
        int n_deaths = 0;
        double n_logN = 0.0;
        bool n_trig = false;
        double nxt_score = score_subset(p, nxt, rng, n_lex_bt, n_maxf_bt, n_minf_bt, n_rand_bt, n_deaths, n_logN, n_trig);
        ++res.evals;

        if (n_lex_bt > res.max_lex_bt) res.max_lex_bt = n_lex_bt;
        u64 mn_bt = std::min(n_minf_bt, n_rand_bt);
        if (mn_bt > res.max_min_bt) res.max_min_bt = mn_bt;
        if (n_deaths / 32.0 > res.max_death_rate) res.max_death_rate = n_deaths / 32.0;
        if (n_logN > -1e8 && n_logN < res.min_logN) res.min_logN = n_logN;

        if (n_trig) {
            auto hc = full_evaluate_candidate(p, nxt, "SA_trigger");
            if (!hc.solved) {
                res.unsat_found = true;
                res.best = hc;
                return res;
            }
        }

        double frac = static_cast<double>(step) / static_cast<double>(cfg.steps);
        double T = T0 * std::pow(T1 / T0, frac);
        double diff = nxt_score - cur_score;
        if (diff >= 0.0 || rng.uniform01() < std::exp(diff / T)) {
            cur = nxt;
            cur_score = nxt_score;
            if (cur_score > best_score) {
                best_score = cur_score;
                best_mask = cur;
            }
        }
    }

    std::string mode_name = (cfg.mode == 0) ? "SA_SYM"
                          : (cfg.mode == 1 ? "SA_ZSUM"
                          : (cfg.mode == 2 ? "SA_FREE"
                          : (cfg.mode == 3 ? "SA_OPPFREE_H" : "SA_T_IN_BOTH")));
    res.best = full_evaluate_candidate(p, best_mask, mode_name + "_t" + std::to_string(popcount128(best_mask)));
    if (!res.best.solved) res.unsat_found = true;
    return res;
}

// ---------------------------------------------------------------------------
// Main Driver
// ---------------------------------------------------------------------------
int main(int argc, char** argv) {
    bool do_self_test = false;
    bool do_wave1 = false;
    int sa_steps = 2500;
    std::string out_json = "wave1_results.json";
    std::vector<int> primes = {29, 37, 43, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127};

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--self-test") do_self_test = true;
        else if (arg == "--wave1") do_wave1 = true;
        else if (arg == "--sa-steps" && i + 1 < argc) sa_steps = std::atoi(argv[++i]);
        else if (arg == "--out" && i + 1 < argc) out_json = argv[++i];
        else if (arg == "--primes" && i + 1 < argc) {
            primes.clear();
            std::stringstream ss(argv[++i]);
            std::string tok;
            while (std::getline(ss, tok, ',')) {
                if (!tok.empty()) primes.push_back(std::atoi(tok.c_str()));
            }
        }
    }

    if (do_self_test) return run_self_test();
    if (!do_wave1) {
        std::cout << "Usage: solver_475 --self-test | --wave1 [--sa-steps N] [--primes p1,p2,...] [--out file.json]\n";
        return 0;
    }

    auto t0 = std::chrono::steady_clock::now();
    std::cout << "=== Erdős #475 Wave 1 Adversarial Hardness Search (OpenMP threads="
              << omp_get_max_threads() << ", sa_steps=" << sa_steps << ") ===\n";

    struct PrimeSummary {
        int p = 0;
        u64 structured_count = 0;
        u64 sa_evals = 0;
        u64 worst_lex_bt = 0;
        u64 worst_maxf_bt = 0;
        u64 worst_min_bt = 0;
        int worst_ls_steps = 0;
        double max_death_rate = 0.0;
        double min_logN = 1e9;
        bool any_unsat = false;
        HardCandidate hardest;
        double elapsed_sec = 0.0;
    };

    std::vector<PrimeSummary> summaries;

    for (int p : primes) {
        auto tp0 = std::chrono::steady_clock::now();
        PrimeSummary ps;
        ps.p = p;

        // Part A: Structured families (parallel across instances)
        auto fams = generate_structured_families(p, 100003ULL * p + 7);
        ps.structured_count = fams.size();
        std::vector<HardCandidate> fam_res(fams.size());

        #pragma omp parallel for schedule(dynamic, 4)
        for (size_t i = 0; i < fams.size(); ++i) {
            fam_res[i] = full_evaluate_candidate(p, fams[i].mask, fams[i].label, 200000);
        }

        auto absorb = [&](const HardCandidate& hc) {
            if (!hc.solved) ps.any_unsat = true;
            if (hc.lex_bt > ps.worst_lex_bt) ps.worst_lex_bt = hc.lex_bt;
            if (hc.maxf_bt > ps.worst_maxf_bt) ps.worst_maxf_bt = hc.maxf_bt;
            u64 mbt = std::min({hc.lex_bt, hc.maxf_bt, hc.minf_bt, hc.rand_bt});
            if (mbt > ps.worst_min_bt) ps.worst_min_bt = mbt;
            if (hc.ls_steps > ps.worst_ls_steps) ps.worst_ls_steps = hc.ls_steps;
            double dr = hc.sis_trials > 0 ? static_cast<double>(hc.sis_deaths) / hc.sis_trials : 0.0;
            if (dr > ps.max_death_rate) ps.max_death_rate = dr;
            if (hc.sis_logN > -1e8 && hc.sis_logN < ps.min_logN) ps.min_logN = hc.sis_logN;

            // Update hardest candidate (priority: unsolved > min4_bt > rand_bt > minf_bt > death_rate)
            bool better = false;
            if (ps.hardest.p == 0) better = true;
            else if (!hc.solved && ps.hardest.solved) better = true;
            else if (hc.solved == ps.hardest.solved) {
                u64 cur_mbt = std::min({ps.hardest.lex_bt, ps.hardest.maxf_bt, ps.hardest.minf_bt, ps.hardest.rand_bt});
                double cur_dr = ps.hardest.sis_trials > 0 ? static_cast<double>(ps.hardest.sis_deaths) / ps.hardest.sis_trials : 0.0;
                if (mbt != cur_mbt) better = (mbt > cur_mbt);
                else if (hc.rand_bt != ps.hardest.rand_bt) better = (hc.rand_bt > ps.hardest.rand_bt);
                else if (hc.minf_bt != ps.hardest.minf_bt) better = (hc.minf_bt > ps.hardest.minf_bt);
                else if (std::abs(dr - cur_dr) > 1e-6) better = (dr > cur_dr);
                else better = (hc.lex_bt + hc.maxf_bt + hc.minf_bt > ps.hardest.lex_bt + ps.hardest.maxf_bt + ps.hardest.minf_bt);
            }
            if (better) ps.hardest = hc;
        };

        for (const auto& hc : fam_res) absorb(hc);

        // Part B: Direct SA / Evolutionary Hardness Search across multiple target sizes & modes
        int min_t = std::min(21, p - 6);
        int max_t = p - 6;
        if (max_t >= min_t) {
            std::vector<SaConfig> cfgs;
            // Pick 4 representative sizes across [min_t, max_t] + boundary sizes
            int half_p = (p - 1) / 2;
            std::vector<int> sizes;
            sizes.push_back(min_t);
            if (half_p >= min_t && half_p <= max_t) sizes.push_back(half_p);
            sizes.push_back((min_t + max_t) / 2);
            sizes.push_back(std::max(min_t, max_t - 2));
            sizes.push_back(max_t);
            std::sort(sizes.begin(), sizes.end());
            sizes.erase(std::unique(sizes.begin(), sizes.end()), sizes.end());

            u64 seed_base = static_cast<u64>(p) * 999983ULL;
            int cid = 0;
            for (int t_sz : sizes) {
                // Mode 0: Symmetric (even size)
                int sym_t = (t_sz % 2 == 0) ? t_sz : (t_sz + 1 <= max_t ? t_sz + 1 : t_sz - 1);
                if (sym_t >= 2 && sym_t <= max_t) {
                    cfgs.push_back({p, sym_t, min_t, max_t, 0, sa_steps, seed_base + (++cid) * 1009});
                }
                // Mode 1: Zero-sum
                cfgs.push_back({p, t_sz, min_t, max_t, 1, sa_steps, seed_base + (++cid) * 1009});
                // Mode 2: Free
                cfgs.push_back({p, t_sz, min_t, max_t, 2, sa_steps, seed_base + (++cid) * 1009});
                // Mode 3: Opposite-free zero-sum holes H (when h = (p-1) - t_sz is in [6, half_p])
                int h = (p - 1) - t_sz;
                if (h >= 6 && h <= half_p) {
                    cfgs.push_back({p, t_sz, min_t, max_t, 3, sa_steps, seed_base + (++cid) * 1009});
                }
                // Mode 4: Nonzero T in A cap (-A)
                cfgs.push_back({p, t_sz, min_t, max_t, 4, sa_steps, seed_base + (++cid) * 1009});
            }

            std::vector<SaResult> sa_res(cfgs.size());
            #pragma omp parallel for schedule(dynamic, 1)
            for (size_t i = 0; i < cfgs.size(); ++i) {
                sa_res[i] = run_sa_chain(cfgs[i]);
            }

            for (const auto& sr : sa_res) {
                ps.sa_evals += sr.evals;
                if (sr.max_lex_bt > ps.worst_lex_bt) ps.worst_lex_bt = sr.max_lex_bt;
                if (sr.max_min_bt > ps.worst_min_bt) ps.worst_min_bt = sr.max_min_bt;
                if (sr.max_death_rate > ps.max_death_rate) ps.max_death_rate = sr.max_death_rate;
                if (sr.min_logN < ps.min_logN) ps.min_logN = sr.min_logN;
                if (sr.unsat_found) ps.any_unsat = true;
                absorb(sr.best);
            }
        }

        auto tp1 = std::chrono::steady_clock::now();
        ps.elapsed_sec = std::chrono::duration<double>(tp1 - tp0).count();
        summaries.push_back(ps);

        std::cout << "p=" << std::setw(3) << p
                  << " | struct=" << std::setw(3) << ps.structured_count
                  << " sa_evals=" << std::setw(6) << ps.sa_evals
                  << " | max_lex_bt=" << std::setw(5) << ps.worst_lex_bt
                  << " max_maxf_bt=" << std::setw(5) << ps.worst_maxf_bt
                  << " max_min_bt=" << std::setw(4) << ps.worst_min_bt
                  << " max_ls_steps=" << std::setw(5) << ps.worst_ls_steps
                  << " | max_sis_death=" << std::fixed << std::setprecision(3) << ps.max_death_rate
                  << " | UNSAT=" << (ps.any_unsat ? "YES!!!" : "no")
                  << " | t=" << std::setprecision(2) << ps.elapsed_sec << "s"
                  << " | hardest=" << ps.hardest.family
                  << " (t=" << ps.hardest.t << ",sum=" << ps.hardest.sum_mod_p
                  << ",bt=" << ps.hardest.lex_bt << "/" << ps.hardest.maxf_bt << "/" << ps.hardest.minf_bt << "/" << ps.hardest.rand_bt
                  << ",sis_d=" << ps.hardest.sis_deaths << "/" << ps.hardest.sis_trials << ")\n"
                  << std::flush;
    }

    auto t1 = std::chrono::steady_clock::now();
    double total_sec = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "=== Completed Wave 1 in " << std::fixed << std::setprecision(2) << total_sec << "s ===\n";

    // Write machine-readable JSON report
    std::ofstream ofs(out_json);
    ofs << "{\n  \"total_seconds\": " << std::fixed << std::setprecision(3) << total_sec << ",\n";
    ofs << "  \"sa_steps_per_chain\": " << sa_steps << ",\n";
    ofs << "  \"primes\": [\n";
    for (size_t i = 0; i < summaries.size(); ++i) {
        const auto& s = summaries[i];
        ofs << "    {\n";
        ofs << "      \"p\": " << s.p << ",\n";
        ofs << "      \"structured_count\": " << s.structured_count << ",\n";
        ofs << "      \"sa_evals\": " << s.sa_evals << ",\n";
        ofs << "      \"worst_lex_bt\": " << s.worst_lex_bt << ",\n";
        ofs << "      \"worst_maxf_bt\": " << s.worst_maxf_bt << ",\n";
        ofs << "      \"worst_min_bt\": " << s.worst_min_bt << ",\n";
        ofs << "      \"worst_ls_steps\": " << s.worst_ls_steps << ",\n";
        ofs << "      \"max_death_rate\": " << std::setprecision(6) << s.max_death_rate << ",\n";
        ofs << "      \"min_logN\": " << (s.min_logN < 1e8 ? s.min_logN : -1.0) << ",\n";
        ofs << "      \"any_unsat\": " << (s.any_unsat ? "true" : "false") << ",\n";
        ofs << "      \"elapsed_sec\": " << std::setprecision(3) << s.elapsed_sec << ",\n";
        ofs << "      \"hardest\": {\n";
        ofs << "        \"family\": \"" << s.hardest.family << "\",\n";
        ofs << "        \"t\": " << s.hardest.t << ",\n";
        ofs << "        \"sum_mod_p\": " << s.hardest.sum_mod_p << ",\n";
        ofs << "        \"lex_bt\": " << s.hardest.lex_bt << ",\n";
        ofs << "        \"maxf_bt\": " << s.hardest.maxf_bt << ",\n";
        ofs << "        \"minf_bt\": " << s.hardest.minf_bt << ",\n";
        ofs << "        \"rand_bt\": " << s.hardest.rand_bt << ",\n";
        ofs << "        \"ls_steps\": " << s.hardest.ls_steps << ",\n";
        ofs << "        \"sis_deaths\": " << s.hardest.sis_deaths << ",\n";
        ofs << "        \"sis_trials\": " << s.hardest.sis_trials << ",\n";
        ofs << "        \"sis_logN\": " << std::setprecision(4) << s.hardest.sis_logN << ",\n";
        ofs << "        \"solved\": " << (s.hardest.solved ? "true" : "false") << ",\n";
        ofs << "        \"A\": " << format_set(s.p, s.hardest.mask) << ",\n";
        ofs << "        \"witness_order\": [";
        for (size_t wi = 0; wi < s.hardest.witness_order.size(); ++wi) {
            if (wi) ofs << ",";
            ofs << s.hardest.witness_order[wi];
        }
        ofs << "]\n";
        ofs << "      }\n";
        ofs << "    }" << (i + 1 < summaries.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    ofs.close();
    std::cout << "Wrote JSON results to " << out_json << "\n";
    return 0;
}
