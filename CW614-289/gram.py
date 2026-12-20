"""Direct integer Gram check from the row, independently of P and N."""
from pathlib import Path
import json
if not __debug__:raise SystemExit('Run without -O')
w=json.loads(Path(__file__).with_name('matrix.json').read_bytes())['row']
assert len(w)==614 and all(type(v)==int and -1<=v<=1 for v in w)
assert w[0]==-1 and w[2]==1 and w[3]==-1
A=[w[-i:]+w[:-i] for i in range(614)]
for i,a in enumerate(A):
 for j,b in enumerate(A):
    assert sum(r*s for r,s in zip(a,b))==(289 if i==j else 0)
print("PASS all 376996 integer Gram entries and support containing 0, 2, 3")
