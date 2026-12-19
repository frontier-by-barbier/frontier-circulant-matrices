"""Second argument for one fixed multiplier-normalized projection. No dependency on lift26."""
import json,itertools
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
def check(y):
    assert len(y)==427 and all(type(v)==int and abs(v)<=2 for v in y)
    assert sum(y)==13 and all(y[13*i%427]==v for i,v in enumerate(y))
    assert all(sum(y[i]*y[i-h] for i in range(427))==(169 if h==0 else 0) for h in range(427))
    assert all(i%7==0 for i,v in enumerate(y) if v)
    holes={i for i in range(0,427,7) if y[i]==0}
    assert holes=={14,182,231} and {14*13**j%427 for j in range(3)}==holes
    # z is the even-minus-odd row on C427. For a normalized lift its
    # projection to C7 is symmetric since 13 acts by negation.
    projections=[]
    for b,c,d in itertools.product(range(-13,14),repeat=3):
        for total in (13,-13):
            a=total-2*(b+c+d)
            v=[a,b,c,d,d,c,b]
            if all(sum(v[i]*v[i-h] for i in range(7))==(169 if not h else 0) for h in range(4)):
                projections.append(v)
    assert projections==[[13,0,0,0,0,0,0],[-13,0,0,0,0,0,0]]
    # Outside residue 0 only 0,+2,-2 occur. Counts of nonzeros per residue
    # are even because the sum vanishes. Paired residues have equal counts.
    odd=sum(abs(a)==1 for a in y)
    assert odd==21
    twos=(169-odd)//4
    assert twos==37 and all((twos-inside)%4 for inside in [0,len(holes)])
    return 'PASS: no multiplier-fixed ternary lift of this projection'
if __name__=='__main__':print(check(json.loads(Path(__file__).with_name('projection.json').read_bytes())))

