"""Verify the explicit witness by signed difference counts. Python 3.9+."""
from pathlib import Path
import math,json
if not __debug__:raise SystemExit('Run without -O')
m=json.loads(Path(__file__).with_name('matrix.json').read_bytes())
assert m['n']==614 and m['k']==289
P,N=m['P'],m['N']
assert (len(P),len(N))==(153,136)
assert all(type(a)==int and 0<=a<614 for a in P+N)
assert len(set(P+N))==289
assert [int(i in P)-int(i in N) for i in range(614)]==m['row']
assert math.gcd(614,*(i-P[0] for i in P+N))==1
c=[0]*614
for A,B,s in [(P,P,1),(N,N,1),(P,N,-1),(N,P,-1)]:
 for i in A:
    for j in B:c[(i-j)%614]+=s
assert c==[289]+[0]*613
print('PASS proper CW(614,289), 153 positive, 136 negative, 613 off-peak signed differences vanish')
