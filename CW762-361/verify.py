"""Verify the explicit witness by signed difference counts. Python 3.9+."""
from pathlib import Path
import math,json
if not __debug__:raise SystemExit('Run without -O')
m=json.loads(Path(__file__).with_name('matrix.json').read_bytes())
assert m['n']==762 and m['k']==361
P,N=m['P'],m['N']
assert (len(P),len(N))==(190,171)
assert all(type(a)==int and 0<=a<762 for a in P+N)
assert len(set(P+N))==361
assert [int(i in P)-int(i in N) for i in range(762)]==m['row']
assert math.gcd(762,*(i-P[0] for i in P+N))==1
c=[0]*762
for A,B,s in [(P,P,1),(N,N,1),(P,N,-1),(N,P,-1)]:
 for i in A:
    for j in B:c[(i-j)%762]+=s
assert c==[361]+[0]*761
print('PASS proper CW(762,361), 190 positive, 171 negative, 761 off-peak signed differences vanish')
