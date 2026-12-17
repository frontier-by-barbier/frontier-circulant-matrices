// Independent replay using a decision diagram for individual variables.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <tuple>
#include <vector>
using namespace std;
using Row = vector<int>;
using All = set<Row>;
struct Edge {
  int z, to;
};
struct Audit {
  int n, m, p, lo, hi, E, off, N;
  Row owner, x, weight, size_, bucket, goal;
  vector<vector<Edge>> graph;
  vector<Row> perm;
  vector<tuple<int, int, int>> initial;
  map<tuple<int, int, int>, int> memo;
  All output;
  long long visits = 0;
  void prepare() {
    if (n <= m || n % m || gcd(n, p) != 1 || n > 500 || E > 6000 || lo < -10 ||
        hi > 500)
      exit(4);
    // Build a partition as connected components of a permutation graph.
    Row par(n);
    iota(par.begin(), par.end(), 0);
    auto find = [&](int i) {
      while (i != par[i])
        i = par[i];
      return i;
    };
    for (int j = 0; j < n; j++)
      par[find(j)] = find(p * j % n);
    map<int, Row> blocks;
    for (int j = 0; j < n; j++)
      blocks[find(j)].push_back(j);
    map<int, vector<Row>> classes;
    for (auto &item : blocks) {
      int r = n;
      for (int a : item.second)
        r = min(r, a % m);
      classes[r].push_back(item.second);
    }
    vector<pair<int, int>> schedule;
    for (auto &item : classes)
      schedule.emplace_back(-int(item.second.size()), item.first);
    sort(schedule.begin(), schedule.end());
    owner.assign(n, -1);
    for (auto [unused, r] : schedule)
      for (auto &orb : classes[r]) {
        for (int a : orb)
          owner[a] = size_.size();
        size_.push_back(orb.size());
        bucket.push_back(r);
        weight.push_back(count_if(orb.begin(), orb.end(),
                                  [&](int j) { return j % m == r; }));
      }
    N = size_.size();
    x.resize(N);
    // In the large prime-square case use only units fixing each parent residue.
    for (int u = 1; u < n; u++)
      if (gcd(n, u) == 1 && (n == 121 ? u % m == 1 : u == 1)) {
        Row a(N);
        for (int i = 0; i < n; i++)
          a[owner[i]] = owner[i * u % n];
        perm.push_back(a);
      }
    map<pair<int, int>, int> terms;
    for (int j = 0; j < n; j++) {
      int u = owner[j], v = owner[(j + 1) % n];
      terms[minmax(u, v)]++;
    }
    for (auto &t : terms)
      initial.emplace_back(t.first.first, t.first.second, t.second);
  }
  int build(int i, int energy, int remaining) {
    if (energy < 0)
      return -1;
    if (i == N)
      return (energy == 0 && remaining == 0) ? 0 : -1;
    auto k = make_tuple(i, energy, remaining);
    auto it = memo.find(k);
    if (it != memo.end())
      return it->second;
    bool last = i + 1 == N || bucket[i] != bucket[i + 1];
    vector<Edge> edges;
    for (int z = lo; z <= hi; z++) {
      int after = remaining - weight[i] * z;
      if (last && after)
        continue;
      int next = last ? (i + 1 == N ? 0 : goal[bucket[i + 1]]) : after;
      int child = build(i + 1, energy - size_[i] * z * z, next);
      if (child >= 0)
        edges.push_back({z, child});
    }
    if (edges.empty())
      return memo[k] = -1;
    int a = graph.size();
    graph.push_back(edges);
    return memo[k] = a;
  }
  bool leader(int i) {
    for (auto &a : perm)
      for (int j = 0; j <= i && a[j] <= i; j++) {
        if (x[j] > x[a[j]])
          break;
        if (x[j] < x[a[j]])
          return false;
      }
    return true;
  }
  void visit(int i, int node) {
    if (node) {
      for (auto e : graph[node]) {
        x[i] = e.z;
        if (n == 121 && i < 11 && !leader(i))
          continue;
        visit(i + 1, e.to);
      }
      return;
    }
    visits++;
    int v = 0;
    for (auto [j, k, c] : initial)
      v += x[j] * x[k] * c;
    if (v != off)
      return;
    for (int d = 2; d <= n / 2; d++) {
      int t = 0;
      for (int j = 0; j < n; j++)
        t += x[owner[j]] * x[owner[(j + d) % n]];
      if (t != off)
        return;
    }
    for (auto &a : perm) {
      Row word(n);
      for (int k = 0; k < n; k++)
        word[k] = x[a[owner[k]]];
      output.insert(word);
    }
  }
  void run(const All &src) {
    prepare();
    for (auto &r : src) {
      goal = r;
      graph.clear();
      memo.clear();
      graph.emplace_back();
      int start = build(0, E, goal[bucket[0]]);
      if (start >= 0)
        visit(0, start);
    }
    cout << "STEP " << n << " " << output.size() << " " << visits << endl;
  }
};
int main() {
  int p, total, steps;
  while (cin >> p >> total >> steps) {
    All rows = {Row{total}};
    int m = 1;
    while (steps--) {
      Audit a;
      a.p = p;
      a.m = m;
      if (!(cin >> a.n >> a.lo >> a.hi >> a.E >> a.off))
        return 3;
      a.run(rows);
      rows = move(a.output);
      m = a.n;
    }
    for (auto &r : rows) {
      cout << "W";
      for (int t : r)
        cout << " " << t;
      cout << "\n";
    }
    cout << "END " << m << endl;
  }
}
