// Projection onto 11, then use the kernel of (Z/121)^* -> (Z/11)^*.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using Line = array<int, 11>;
using Word = array<int, 25>;
map<pair<int, int>, vector<Line>> tab;
Line tmp;
void lists(int pos, int sum, int e) {
  if (pos == 11) {
    if (abs(sum) <= 3)
      tab[{sum, e}].push_back(tmp);
    return;
  }
  for (int z = -4; z <= 4; z++)
    if (e + z * z <= 16) {
      tmp[pos] = z;
      lists(pos + 1, sum + z, e + z * z);
    }
}
bool leader(Line a) {
  Line b = a;
  for (int j = 1; j < 11; j++) {
    rotate(b.begin(), b.begin() + 1, b.end());
    if (b < a)
      return false;
  }
  return true;
}
Word x;
int index121[121];
vector<pair<int, int>> pairs1;
long long trials = 0, passed = 0;
void test() {
  passed++;
  for (int d = 2; d <= 60; d++) {
    int dot = 0;
    for (int i = 0; i < 121; i++)
      dot += x[index121[i]] * x[index121[(i + d) % 121]];
    if (dot)
      return;
  }
  cout << "R";
  for (int i = 0; i < 121; i++)
    cout << " " << x[index121[i]];
  cout << endl;
}
void join(int a, int b, int e1, int e2) {
  auto &left = tab[{a, e1}], &right = tab[{b, e2}];
  if (left.empty() || right.empty())
    return;
  for (auto &l : left) {
    if (!leader(l))
      continue;
    copy(l.begin(), l.end(), x.begin() + 3);
    int c = 0;
    Line lin{};
    vector<pair<int, int>> quad;
    for (auto [i, j] : pairs1) {
      if (j < 14)
        c += x[i] * x[j];
      else if (i < 14)
        lin[j - 14] += x[i];
      else
        quad.emplace_back(i - 14, j - 14);
    }
    for (const auto &r : right) {
      ++trials;
      int value = c;
      for (int i = 0; i < 11; i++)
        value += lin[i] * r[i];
      for (auto [i, j] : quad)
        value += r[i] * r[j];
      if (value)
        continue;
      copy(r.begin(), r.end(), x.begin() + 14);
      test();
    }
  }
}
int main() {
  fill(index121, index121 + 121, -1);
  auto label = [](int a, int id) {
    for (int j = 0; j < 5; j++) {
      index121[a] = id;
      a = a * 3 % 121;
    }
  };
  label(0, 0);
  label(11, 1);
  label(22, 2);
  for (int i = 0; i < 11; i++) {
    label(1 + 11 * i, 3 + i);
    label((2 + 22 * i) % 121, 14 + i);
  }
  for (int i = 0; i < 121; i++) {
    int u = index121[i], v = index121[(i + 1) % 121];
    if (u < 0 || v < 0)
      return 3;
    pairs1.emplace_back(min(u, v), max(u, v));
  }
  lists(0, 0, 0);
  for (int z = -4; z <= 4; z++)
    for (int s = -4; s <= 4; s++)
      for (int t = -4; t <= 4; t++) {
        int e = 81 - z * z - 5 * (s * s + t * t);
        if (e < 0 || e % 5)
          continue;
        x[0] = z;
        x[1] = s;
        x[2] = t;
        int y = z + 5 * (s + t);
        for (int u = -3; u <= 3; u++)
          for (int v = -3; v <= 3; v++) {
            if (y + 5 * (u + v) != 9 || y * y + 5 * (u * u + v * v) != 81)
              continue;
            for (int i = 0; i <= e / 5; i++)
              join(u, v, i, e / 5 - i);
          }
      }
  cout << "END " << trials << " " << passed << endl;
}
