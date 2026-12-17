// Enumerate all coefficient vectors with prescribed sum, energy and height.
// Feed sorted orbit sizes and, for each residue, the index of its orbit.
// Input header n, s, w, t, h, k, expected. Here k counts orbits,
// whereas the table uses k for the weight. Compile with -DROTATIONS
// to skip redundant unit images. Assertions must stay enabled.
#ifdef NDEBUG
#error Enable assertions for verification
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
struct Edge {
  int value, child;
};
struct Node {
  vector<Edge> e;
  int depth;
  uint64_t paths;
};
struct Pair {
  int a, b, m;
};
int n, s, w, t, h, k;
vector<int> len, orbit, suffix, divisor, x;
vector<Node> graph;
unordered_map<uint64_t, int> ids;
vector<vector<Pair>> eq;
int64_t seen, orth, first_fail;
vector<vector<int>> saved;
#ifdef ROTATIONS
vector<vector<int>> maps;
vector<vector<int>> watch;
set<vector<int>> valid;
int64_t skipped;
// Further compression can force divisibility even if none was available
// at order w. Each sparse congruence is checked once its last term is known.
struct Constraint {
  int modulus;
  vector<pair<int, int>> terms;
};
vector<vector<Constraint>> required;
void congruences() {
  required.assign(k, {});
  for (int d = 2; d < w; ++d) {
    if (w % d)
      continue;
    int scale = 1, rem = t;
    for (int p = 2; p <= rem; ++p) {
      if (rem % p)
        continue;
      assert(gcd(p, d) == 1);
      bool conjugate = false;
      int u = 1;
      do {
        u = u * p % d;
        if (u == d - 1)
          conjugate = true;
      } while (u != 1);
      while (rem % p == 0) {
        rem /= p;
        if (conjugate)
          scale *= p;
      }
    }
    if (scale == 1)
      continue;
    set<vector<int>> known;
    for (int j = 0; j < d; ++j) {
      vector<int> coeff(k);
      for (int i = j; i < w; i += d)
        ++coeff[orbit[i]];
      for (auto &v : coeff)
        v %= scale;
      if (!known.insert(coeff).second)
        continue;
      Constraint c{scale, {}};
      for (int i = 0; i < k; ++i)
        if (coeff[i])
          c.terms.push_back({i, coeff[i]});
      if (!c.terms.empty()) {
        int last = c.terms.back().first;
        required[last].push_back(std::move(c));
      }
    }
  }
}
bool divisible(int depth) {
  for (const auto &c : required[depth]) {
    int sum = 0;
    for (auto [i, a] : c.terms)
      sum += a * x[i];
    if (sum % c.modulus)
      return false;
  }
  return true;
}
int order(int x) { return 2 * abs(x) + (x < 0); }
void permutations() {
  maps.clear();
  valid.clear();
  skipped = 0;
  vector<int> v(k, -1), known(k);
  watch.assign(k, {});
  for (int u = 1; u < w; u++)
    if (gcd(u, w) == 1 && !known[orbit[u]]) {
      known[orbit[u]] = 1;
      for (int i = 0; i < w; ++i)
        v[orbit[i]] = orbit[i * u % w];
      int id = maps.size();
      maps.push_back(v);
      int furthest = -1;
      for (int j = 0; j < k; j++) {
        if (v[j] == j)
          continue;
        int reach = max(v[j], j);
        if (reach > furthest) {
          watch[reach].push_back(id);
          furthest = reach;
        }
      }
    }
}
// Every unit image preserves the required autocorrelations. Keep the
// lexicographically greatest image. Only compare already assigned entries.
bool leader(int depth) {
  for (int id : watch[depth]) {
    const auto &p = maps[id];
    for (int j = 0; j <= depth && p[j] <= depth; j++) {
      if (x[j] == x[p[j]])
        continue;
      if (order(x[j]) < order(x[p[j]]))
        return false;
      break;
    }
  }
  return true;
}
#endif

int build(int i, int sum, int energy) {
  if (energy < abs(sum) || sum * sum > energy * suffix[i] ||
      energy > suffix[i] * h * h)
    return -1;
  if (i == k)
    return (energy == 0 && sum == 0) ? 0 : -1;
  if (sum % divisor[i] || (sum - energy) % (2 * divisor[i]))
    return -1;
  // For these bounds |sum| <= energy <= 361. The fields never overlap.
  uint64_t key = uint64_t(i) * 1000000 + energy * 1000 + (sum + 400);
  auto rec = ids.find(key);
  if (rec != ids.end())
    return rec->second;
  Node a{{}, i, 0};
  for (int z = -h; z <= h; z++) {
    int next = build(i + 1, sum - z * len[i], energy - z * z * len[i]);
    if (next < 0)
      continue;
    a.e.push_back({z, next});
    assert(a.paths <= UINT64_MAX - graph[next].paths);
    a.paths += graph[next].paths;
  }
  int id = -1;
  if (a.paths) {
    id = graph.size();
    graph.push_back(std::move(a));
  }
  ids.emplace(key, id);
  return id;
}
void equations() {
  vector<int> visited(w);
  for (int shift = 1; shift < w; shift++) {
    if (visited[orbit[shift]])
      continue;
    visited[orbit[shift]] = visited[orbit[w - shift]] = 1;
    vector<int> m(k * k);
    for (int j = 0; j < w; j++) {
      int a = orbit[j], b = orbit[(j + shift) % w];
      if (b < a)
        swap(a, b);
      m[a * k + b]++;
    }
    vector<Pair> row;
    for (int j = 0; j < k * k; j++)
      if (m[j])
        row.push_back({j / k, j % k, m[j]});
    eq.push_back(std::move(row));
  }
}
inline void check() {
  ++seen;
  for (const auto &row : eq) {
    int z = 0;
    for (auto [i, j, m] : row)
      z += m * x[i] * x[j];
    if (z) {
      first_fail += (&row == &eq.front());
      return;
    }
  }
#ifdef ROTATIONS
  for (const auto &p : maps) {
    vector<int> y(k);
    for (int i = 0; i < k; i++)
      y[i] = x[p[i]];
    valid.insert(std::move(y));
  }
#else
  ++orth;
  if (saved.size() < 5000)
    saved.push_back(x);
#endif
}
void dfs(int i) {
  if (!i) {
    check();
    return;
  }
  auto &node = graph[i];
  for (auto e : node.e) {
    x[node.depth] = e.value;
#ifdef ROTATIONS
    if (!divisible(node.depth) || !leader(node.depth)) {
      skipped += graph[e.child].paths;
      continue;
    }
#endif
    dfs(e.child);
  }
}
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  long long expected;
  while (cin >> n >> s >> w >> t >> h >> k >> expected) {
    assert(2 <= w && w <= n && n <= 1000 && 1 <= s && s <= 19 && t <= s &&
           h >= 0 && h <= t && k <= w);
    x.assign(k, 0);
    len.resize(k);
    orbit.resize(w);
    for (int &a : len)
      cin >> a;
    for (int &a : orbit) {
      cin >> a;
      assert(0 <= a && a < k);
    }
    assert(cin);
    suffix.assign(k + 1, 0);
    divisor.assign(k + 1, 0);
    for (int i = k - 1; i >= 0; i--) {
      suffix[i] = suffix[i + 1] + len[i];
      divisor[i] = gcd(divisor[i + 1], len[i]);
    }
    eq.clear();
    equations();
#ifdef ROTATIONS
    permutations();
    congruences();
#endif
    graph.clear();
    graph.push_back({{}, k, 1});
    ids.clear();
    saved.clear();
    int root = build(0, t, t * t);
    seen = orth = first_fail = 0;
    if (root >= 0) {
      assert(graph[root].paths == uint64_t(expected));
      dfs(root);
    }
#ifdef ROTATIONS
    assert(seen + skipped == expected);
    orth = valid.size();
    for (const auto &v : valid) {
      if (saved.size() >= 5000)
        break;
      saved.push_back(v);
    }
    first_fail = -seen;
    seen = expected;
#else
    assert(seen == expected);
#endif
    cout << '[' << n << ',' << s << ',' << w << ',' << seen << ',' << orth
         << ',' << first_fail << ",[";
    bool comma = false;
    for (auto &v : saved) {
      if (comma)
        cout << ',';
      comma = true;
      cout << '[';
      for (int j = 0; j < k; j++) {
        if (j)
          cout << ',';
        cout << v[j];
      }
      cout << ']';
    }
    cout << "]]" << endl;
  }
}
