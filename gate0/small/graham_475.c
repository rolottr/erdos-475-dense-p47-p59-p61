/* Erdos problem #475 (Graham's rearrangement conjecture).
 *
 * For a prime p, check that EVERY subset A of F_p^* has a valid ordering, i.e. a listing
 * a_1..a_t of its elements whose partial sums a_1+..+a_m (1 <= m <= t) are pairwise distinct
 * (the empty sum 0 is not compared, so the total sum may be 0 -- exactly the Lean definition
 * IsValidOrdering in FormalConjectures/ErdosProblems/475.lean).
 *
 * Equivalent: some ordering has no zero-sum block a_{i+1}+..+a_j (1 <= i < j <= t).
 *
 * Search: depth-first over the next element, we additionally forbid zero before the final step.  Symmetry: A and c*A (c in F_p^*) are valid together,
 * so only one representative per orbit is visited (A contains 1 and A >= (1/a)*A for all a in A).
 *
 * usage: ./graham_475 PMAX   -> checks all primes p <= PMAX, 2 <= p <= 61
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int p, P;            /* modulus, number of nonzero residues */
static int t, ord[64];
static unsigned long long R, U;  /* remaining elements, partial sums seen (index 0 = value 0) */
static long long nodes;

/* returns 1 if a valid completion is found */
static int dfs(int s, int j) {
    unsigned long long r = R;
    int last = (j + 1 == t);
    while (r) {
        int b = __builtin_ctzll(r);
        r &= r - 1;
        int ns = (s + b) % p;
        unsigned long long bit = 1ULL << ns;
        if (U & bit) {
            if (!(last && ns == 0)) continue;
        }
        R &= ~(1ULL << b);
        U |= bit;
        ord[j] = b;
        if (last) { R |= 1ULL << b; return 1; }   /* keep state for the caller's bookkeeping */
        if (dfs(ns, j + 1)) { R |= 1ULL << b; return 1; }
        R |= 1ULL << b;
        U &= ~bit;
        nodes++;
    }
    return 0;
}

/* independent re-check of a reported ordering */
static int check_ordering(void) {
    unsigned long long seen = 0;
    int s = 0;
    for (int m = 0; m < t; m++) {
        s = (s + ord[m]) % p;
        if (seen >> s & 1) return 0;           /* partial sums s_1..s_m pairwise distinct */
        seen |= 1ULL << s;
    }
    return 1;
}

static int has_valid_ordering(unsigned long long A) {
    t = __builtin_popcountll(A);
    R = A;
    U = 1ULL;                /* value 0 is "taken" by the empty sum */
    return dfs(0, 0);
}

int main(int argc, char **argv) {
    if (argc == 2 && (!strcmp(argv[1], "--plant") || !strcmp(argv[1], "--control"))) {
        p = 5;
        t = 3;
        ord[0] = !strcmp(argv[1], "--plant") ? 2 : 1;
        ord[1] = ord[0] == 2 ? 1 : 4;
        ord[2] = ord[0] == 2 ? 4 : 2;
        if (!check_ordering()) {
            puts("VIOLATION: duplicate prefix");
            return 10;
        }
        puts("CONTROL_OK");
        return 0;
    }
    int pmax = argc > 1 ? atoi(argv[1]) : 31;
    if (pmax > 61) pmax = 61;
    static int prime[64], mult[64][64], inv[64];
    for (int i = 2; i < 64; i++) prime[i] = 1;
    for (int i = 2; i < 8; i++) for (int j = i * i; j < 64; j += i) prime[j] = 0;
    printf("p,subsets_checked(orbits),dfs_nodes,seconds,result\n");
    for (p = 2; p <= pmax; p++) {
        if (!prime[p]) continue;
        P = p - 1;
        for (int a = 1; a < p; a++) {
            for (int b = 1; b < p; b++) mult[a][b] = a * b % p;
            for (int b = 1; b < p; b++) if (mult[a][b] == 1) inv[a] = b;
        }
        clock_t t0 = clock();
        long long checked = 0, bad = 0;
        /* all subsets A of 1..p-1, as bits 1..p-1; bit 0 is never set */
        for (unsigned long long A = 2ULL; A < (2ULL << P); A += 2) {   /* residue 0 is never in A */
            if (!(A & 2)) continue;                 /* A must contain the residue 1 */
            /* canonical under scaling: for every a in A, (1/a)*A <= A */
            int canon = 1;
            unsigned long long r = A;
            while (r && canon) {
                int a = __builtin_ctzll(r);
                r &= r - 1;
                unsigned long long B = 0, q = A;
                while (q) {
                    int x = __builtin_ctzll(q);
                    q &= q - 1;
                    B |= 1ULL << mult[inv[a]][x];
                }
                if (B > A) canon = 0;
            }
            if (!canon) continue;
            checked++;
            if (!has_valid_ordering(A)) { bad++; printf("NO VALID ORDERING for p=%d A=%llu\n", p, A); }
            else if (!check_ordering()) { printf("INTERNAL ERROR: ordering fails re-check p=%d A=%llu\n", p, A); return 1; }
        }
        double sec = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("%d,%lld,%lld,%.2f,%s\n", p, checked, nodes, sec, bad ? "FAIL" : "all subsets have a valid ordering");
        fflush(stdout);
        if (bad) return 10;
    }
    return 0;
}
