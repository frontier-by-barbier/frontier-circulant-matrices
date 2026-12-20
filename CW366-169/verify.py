"""Verify the explicit witness by signed difference counts. Python 3.9+."""
from pathlib import Path
import math,json
if not __debug__:raise SystemExit('Run without -O')
m=json.loads(Path(__file__).with_name('matrix.json').read_bytes())
assert m['n']==366 and m['k']==169
P,N=m['P'],m['N']
assert (len(P),len(N))==(91,78)
assert all(type(a)==int and 0<=a<366 for a in P+N)
assert len(set(P+N))==169
assert [int(i in P)-int(i in N) for i in range(366)]==m['row']
assert math.gcd(366,*(i-P[0] for i in P+N))==1
c=[0]*366
for A,B,s in [(P,P,1),(N,N,1),(P,N,-1),(N,P,-1)]:
 for i in A:
    for j in B:c[(i-j)%366]+=s
assert c==[169]+[0]*365
print('PASS proper CW(366,169), 91 positive, 78 negative, 365 off-peak signed differences vanish')
