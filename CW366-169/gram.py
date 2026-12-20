"""Direct integer Gram check from the row, independently of P and N."""
from pathlib import Path
import json
if not __debug__:raise SystemExit('Run without -O')
w=json.loads(Path(__file__).with_name('matrix.json').read_bytes())['row']
assert len(w)==366 and all(type(v)==int and -1<=v<=1 for v in w)
assert w[0]==w[3]==w[5]==1
A=[w[-i:]+w[:-i] for i in range(366)]
for i,a in enumerate(A):
 for j,b in enumerate(A):
    assert sum(r*s for r,s in zip(a,b))==(169 if i==j else 0)
print("PASS all 133956 integer Gram entries and support containing 0, 3, 5")
