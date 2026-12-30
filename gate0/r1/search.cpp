#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;
using List = vector<int>;

bool valid(int p, const List &input, const List &order) {
    auto recovered = order;
    sort(recovered.begin(), recovered.end());
    if (recovered != input) return false;
    set<int> sums;
    int x = 0;
    for (int a : order) {
        x = (x + a) % p;
        if (!sums.insert(x).second) return false;
    }
    return true;
}

struct Search {
    int p, target, fuel;
    uint32_t state = 475;
    List v;
    array<bool, 98> seen{};
    bool dfs(int depth, int x) {
        if (depth == int(v.size())) return true;
        if (--fuel < 0) return false;
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        int n = int(v.size()) - depth, start = state % n;
        for (int j = 0; j < n && fuel >= 0; ++j) {
            int i = depth + (j + start) % n, y = (x + v[i]) % p;
            if (seen[y] || (n > 1 && y == target)) continue;
            seen[y] = true;
            swap(v[i], v[depth]);
            if (dfs(depth + 1, y)) return true;
            swap(v[i], v[depth]);
            seen[y] = false;
        }
        return false;
    }
    bool solve(int prime, const List &s) {
        p = prime;
        v = s;
        target = accumulate(s.begin(), s.end(), 0) % p;
        for (int i = 0; i < 2048; ++i) {
            fuel = 2000;
            if (dfs(0, 0)) return true;
        }
        return false;
    }
};

void emit(int p, const List &s) {
    Search task;
    if (!task.solve(p, s) || !valid(p, s, task.v)) {
        cerr << "Unresolved " << p;
        for (int a : s) cerr << ' ' << a;
        cerr << '\n';
        exit(3);
    }
    cout << p << '\t';
    for (int a : s) cout << a << ',';
    cout << '\t';
    for (int a : task.v) cout << a << ',';
    cout << "\tPERM_OK\tSUMS_OK\n";
}

set<List> inputs(int p) {
    set<List> out;
    List seq(p-1);
    iota(seq.begin(), seq.end(), 1);
    auto prefixes = [&]() {
        for (int t = 13; t < p; ++t) {
            List s(seq.begin(), seq.begin()+t);
            sort(s.begin(), s.end());
            out.insert(s);
        }
    };
    prefixes();
    for (int i = 0; i < p-1; ++i) seq[i] = i%2 ? p-1-i/2 : 1+i/2;
    prefixes();
    sort(seq.begin(), seq.end(), [p](int i, int j) {
        return pair(i*i%p, i) < pair(j*j%p, j);
    });
    prefixes();
    for (int h : {6,8}) if (p >= 41 && (p-1)%h == 0) {
        // Equal h-th-power cosets have the same (p-1)/h power.
        List labels(p, 1);
        for (int i = 1; i < p; ++i)
            for (int j = 0; j < (p-1)/h; ++j) labels[i] = labels[i]*i % p;
        set<int> values(labels.begin()+1, labels.end());
        if (int(values.size()) != h) exit(4);
        for (int mask = 1; mask < (1<<h); mask += 2) {
            if (popcount(unsigned(mask)) != h/2) continue;
            List group;
            for (int i = 1; i < p; ++i)
                if (mask & (1 << distance(values.begin(),values.find(labels[i]))))
                    group.push_back(i);
            for (int u : group) if (u != 1) {
                int inv = 1;
                while (u*inv%p != 1) ++inv;
                List a, b;
                for (int x : group) if (x != 1 && x != u) {
                    a.push_back(x);
                    b.push_back(x*inv%p);
                }
                sort(b.begin(), b.end());
                out.insert(min(a,b));
            }
        }
    }
    return out;
}

int main(int argc, char **argv) {
    string arg = argc == 2 ? argv[1] : "";
    if (arg == "--self-test" || arg == "--control") {
        List order = arg == "--self-test" ? List{2,1,4} : List{1,4,2};
        if (!valid(5, {1,2,4}, order)) {
            cout << "VIOLATION: repeated positive prefix modulo 5\n";
            return 10;
        }
        cout << "CONTROL_OK\n";
        return 0;
    }
    if (arg == "--calibrate") {
        for (int p : {2,3,5,7}) {
            set<List> all;
            for (int mask = 0; mask < (1<<(p-1)); ++mask) {
                List s;
                for (int i = 1; i < p; ++i) if (mask & (1<<(i-1))) s.push_back(i);
                all.insert(s);
            }
            for (const auto &s : all) emit(p, s);
        }
        return 0;
    }
    if (argc != 1) return 2;
    for (int p = 17; p <= 97; ++p) {
        bool prime = true;
        for (int d = 2; d*d <= p; ++d) if (p%d == 0) prime = false;
        if (prime) for (const auto &s : inputs(p)) emit(p,s);
    }
}
