"""Independent direct verification of a proper CW(266,121). Standard library only."""
import json,math
from pathlib import Path
def check(row):
    n=266
    if len(row)!=n or any(type(v)!=int or abs(v)>1 for v in row):raise ValueError('not ternary of length 266')
    if row.count(1)!=66 or row.count(-1)!=55:raise ValueError('wrong sign counts')
    support=[i for i,v in enumerate(row) if v]
    if math.gcd(n,*(i-support[0] for i in support))!=1:raise ValueError('improper')
    W=[row[-i:]+row[:-i] for i in range(n)]
    for i,a in enumerate(W):
        for j,b in enumerate(W):
            if sum(v*w for v,w in zip(a,b))!=(121 if i==j else 0):
                raise ValueError(f'wrong Gram entry ({i},{j})')
    print('PASS proper CW(266,121), all 70756 Gram entries correct')
if __name__=='__main__':check(json.loads(Path(__file__).with_name('row.json').read_text()))
