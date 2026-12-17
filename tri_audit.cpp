// Second backend, no unit quotient. Index cycles by union-find, use actual
// sum/squares and test differences on coordinates of the original word.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;
struct Verify {
  int w, q, p, h;
  vector<int> parent, group, values;
  vector<vector<int>> parts;
  int root(int i) { return i == parent[i] ? i : parent[i] = root(parent[i]); }
  struct Branch {
    int x, next;
  };
  vector<vector<Branch>> paths;
  map<tuple<int, int, int>, int> reg;
  long long count = 0;
  int build(int i, int sum, int energy) {
    if (abs(sum) > energy || energy < 0 || (sum + energy) % 2)
      return -1;
    if (!i)
      return energy == 0 && sum == 0 ? 0 : -1;
    auto key = make_tuple(i, sum, energy);
    auto it = reg.find(key);
    if (it != reg.end())
      return it->second;
    vector<Branch> choices;
    int n = parts[i - 1].size();
    for (int z = h; z >= -h; z--) {
      int child = build(i - 1, sum - n * z, energy - n * z * z);
      if (child >= 0)
        choices.push_back({z, child});
    }
    if (choices.empty())
      return reg[key] = -1;
    int a = paths.size();
    paths.push_back(choices);
    return reg[key] = a;
  }
  void visit(int node, int i) {
    if (!node) {
      ++count;
      // Shift one suffices as an initial filter. The remaining tests
      // visit every shift up to reversal, with no orbit reduction.
      int dot = values[group[0]] * values[group[w - 1]];
      for (int j = 1; j < w; j++)
        dot += values[group[j]] * values[group[j - 1]];
      if (dot)
        return;
      for (int d = 2; d <= w / 2; d++) {
        int z = 0;
        for (int j = 0; j < w; j++)
          z += values[group[j]] * values[group[j + d]];
        if (z)
          return;
      }
      cout << "D";
      for (int j = 0; j < w; j++)
        cout << " " << values[group[j]];
      cout << '\n';
      return;
    }
    for (const auto &b : paths[node]) {
      values[i - 1] = b.x;
      visit(b.next, i - 1);
    }
  }
  void run() {
    parent.resize(w);
    iota(parent.begin(), parent.end(), 0);
    for (int j = 0; j < w; j++)
      parent[root(j)] = root((p * j) % w);
    map<int, vector<int>> groups;
    for (int j = 0; j < w; j++)
      groups[root(j)].push_back(j);
    for (auto &g : groups)
      parts.push_back(g.second);
    group.resize(w * 2);
    values.resize(parts.size());
    for (int i = 0; i < int(parts.size()); i++)
      for (int j : parts[i])
        group[j] = group[j + w] = i;
    paths.emplace_back();
    int a = build(parts.size(), q, q * q);
    if (a >= 0)
      visit(a, parts.size());
    cout << "END " << w << " " << count << endl;
  }
};
int main() {
  for (;;) {
    Verify v;
    if (!(cin >> v.w >> v.q >> v.p >> v.h))
      break;
    if (v.w < 2 || v.w > 3000 || gcd(v.w, v.p) != 1 || v.p < 2 || v.q < 1 ||
        v.q > 32 || v.h < 1 || v.h > 2)
      return 2;
    v.run();
  }
}
