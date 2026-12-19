from pathlib import Path
import itertools,json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import lift26 as L, independent as I
count=0
for m in (1,3,5):
    positive=set()
    for x in itertools.product((-1,0,1),repeat=2*m):
        k=sum(a*a for a in x)
        if k and L.validate(list(x),k):
            positive.add(tuple(a+b for a,b in zip(x,x[m:])))
    for y in itertools.product(range(-2,3),repeat=m):
        k=sum(a*a for a in y)
        if 0<k<=2*m and L.validate(list(y),k):
            assert (L.solve(list(y),2*m+1,k)['status']=='row')==(y in positive)
            count+=1
y=json.loads(Path(__file__).with_name('projection.json').read_bytes())
assert L.solve(y,13,169)['status']=='no_lift_for_this_projection'
print(I.check(y),count)
y[0]+=1
try:I.check(y)
except AssertionError:pass
else:raise AssertionError

