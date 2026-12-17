// First backend. Centred orbit assignments, lexicographic reduction by units,
// suffix feasibility in two triangular energies, orbit correlation products.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using Row = vector<int>;
using Matrix = vector<Row>;
using Product = array<int, 3>;
struct Search {
  int n, q, p, bound, L, R, m;
  Matrix cycles, units;
  Row ids, x;
  vector<vector<Product>> tests;
  vector<vector<vector<bool>>> ok;
  long long leaves = 0;
  static int a(int z) { return z * (z + 1) / 2; }
  void init() {
    L = a(q);
    R = a(-q);
    ids.assign(n, -1);
    for (int j = 0; j < n; ++j)
      if (ids[j] < 0) {
        int t = j;
        Row orbit;
        do {
          ids[t] = 0;
          orbit.push_back(t);
          t = t * p % n;
        } while (t != j);
        cycles.push_back(orbit);
      }
    sort(cycles.begin(), cycles.end(), [](auto &l, auto &r) {
      if (l.size() != r.size())
        return l.size() > r.size();
      return l[0] < r[0];
    });
    m = cycles.size();
    x.resize(m);
    for (int j = 0; j < m; ++j)
      for (int t : cycles[j])
        ids[t] = j;
    for (int u = 1; u < n; ++u)
      if (gcd(u, n) == 1) {
        Row perm;
        for (auto &c : cycles)
          perm.push_back(ids[c[0] * u % n]);
        if (find(units.begin(), units.end(), perm) == units.end())
          units.push_back(perm);
      }
    for (auto &c : cycles)
      if (c[0]) {
        Matrix cnt(m, Row(m));
        for (int j = 0; j < n; ++j) {
          int i = ids[j], k = ids[(j + c[0]) % n];
          if (i > k)
            swap(i, k);
          cnt[i][k]++;
        }
        vector<Product> t;
        for (int i = 0; i < m; ++i)
          for (int k = i; k < m; ++k)
            if (cnt[i][k])
              t.push_back({i, k, cnt[i][k]});
        tests.push_back(t);
      }
    sort(tests.begin(), tests.end(),
         [](auto &a, auto &b) { return a.size() < b.size(); });
    ok.assign(m + 1, vector<vector<bool>>(L + 1, vector<bool>(R + 1)));
    ok[m][0][0] = true;
    for (int j = m - 1; j >= 0; --j)
      for (int l = 0; l <= L; ++l)
        for (int r = 0; r <= R; ++r) {
          int len = cycles[j].size();
          for (int z = -bound; z <= bound; ++z) {
            int v = l - len * a(z), h = r - len * a(-z);
            if (v >= 0 && h >= 0 && ok[j + 1][v][h]) {
              ok[j][l][r] = true;
              break;
            }
          }
        }
  }
  bool canonical(int len) {
    for (auto &perm : units)
      for (int i = 0; i < len && perm[i] < len; i++) {
        if (x[i] < x[perm[i]])
          break;
        if (x[i] > x[perm[i]])
          return false;
      }
    return true;
  }
  void dfs(int j, int l, int r) {
    if (j == m) {
      ++leaves;
      for (auto &test : tests) {
        int sum = 0;
        for (auto [u, v, c] : test)
          sum += x[u] * x[v] * c;
        if (sum)
          return;
      }
      for (auto &perm : units) {
        cout << "D";
        for (int i : ids)
          cout << ' ' << x[perm[i]];
        cout << '\n';
      }
      return;
    }
    int len = cycles[j].size();
    for (int z = -bound; z <= bound; ++z) {
      int v = l - len * a(z), h = r - len * a(-z);
      if (v < 0 || h < 0 || !ok[j + 1][v][h])
        continue;
      x[j] = z;
      if (canonical(j + 1))
        dfs(j + 1, v, h);
    }
  }
};
int main() {
  int n, q, p, h;
  while (cin >> n >> q >> p >> h) {
    if (n < 2 || n > 3000 || gcd(n, p) != 1 || p < 2 || q < 1 || q > 32 ||
        h < 1 || h > 2)
      return 2;
    Search s;
    s.n = n;
    s.q = q;
    s.p = p;
    s.bound = h;
    s.init();
    s.dfs(0, s.L, s.R);
    cout << "END " << n << " " << s.leaves << endl;
  }
}
