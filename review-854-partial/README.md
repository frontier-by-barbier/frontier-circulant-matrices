# CW(854,169) remains open · One projection excluded

This note excludes one specified projection of a multiplier-fixed row. It does not settle CW(854,169). Run `python3 -I -B tests.py` with Python 3.10+ and assertions enabled. Both checks use only the standard library. The test suite also compares the lift solver against exhaustive enumeration on 34 small examples. The independent argument requires only independent.py and projection.json.

Write C854 as C2 × C427. For a ternary row fixed under multiplication by 13, write y for the sum of each even/odd pair, and z for its even coordinate minus its odd coordinate. Applying the two characters of C2 to the cyclic correlation identity shows that both y and z have squared norm 169 and zero off-peak periodic correlations. Both are fixed by the same multiplier, which preserves parity.

The given y vanishes outside multiples of seven. Its 21 odd entries force exactly 21 entries of absolute value one in z. Its entries of absolute value two force zero in z. Thus z has (169−21)/4 = 37 entries of absolute value two. On the multiples of seven only three zero slots of y remain, forming one orbit {14, 182, 231}. They contribute either zero or three such entries.

Project z onto its seven residue sums. The multiplier acts by negation modulo seven. Enumerating all integral symmetric rows of norm 169, sum ±13 and zero nontrivial cyclic correlations yields only (±13,0,0,0,0,0,0). Each nonzero residue therefore contains equally many +2 and −2 entries. Opposite residue classes have the same counts, so the total number of twos outside multiples of seven is divisible by four. Neither 37 nor 34 is divisible by four. This proves the claim for this projection.

The separate program lift26.py uses orbit variables and linear congruences. It first solves correlations modulo four, with changes of two and quadratic changes divisible by four, then modulo eight with sign changes of four. It checks any remaining rows exactly. Both programs were prepared within FRONTIER with OpenAI Codex. External review is pending.
