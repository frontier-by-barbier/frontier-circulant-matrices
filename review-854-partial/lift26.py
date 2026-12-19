"""Half-order lifting for odd m. Standard library only, no network."""
from itertools import combinations, product
from collections import defaultdict, Counter
from pathlib import Path
import math,json,sys,time
if not __debug__: raise RuntimeError("Enable assertions")
def space(cols,b=0):
    piv={};kernel=[]
    for i,c in enumerate(cols):
        w=1<<i
        while c:
            t=c.bit_length()
            if t not in piv:piv[t]=(c,w);break
            x,y=piv[t];c^=x;w^=y
        else:kernel.append(w)
    def reduce(c):
        w=r=0
        while c:
            t=c.bit_length()
            if t in piv:
                x,y=piv[t];c^=x;w^=y
            else:
                bit=1<<(t-1);r|=bit;c^=bit
        return r,w
    return reduce,kernel
def masks(cols,b):
    reduce,ker=space(cols)
    rem,w=reduce(b)
    if rem:return
    yield w
    for i in range(1,1<<len(ker)):
        w^=ker[(i&-i).bit_length()-1];yield w
def validate(x,k):
    return sum(x)**2==k and all(sum(a*b for a,b in zip(x,x[t:]+x[:t]))==(0 if t else k) for t in range(len(x)//2+1))
def solve(y,p,k,limit=60):
    m=len(y);deadline=time.monotonic()+limit
    assert m%2==1 and math.gcd(2*m,p)==1 and validate(y,k)
    assert all(type(v)==int and abs(v)<=2 and y[i*p%m]==v for i,v in enumerate(y))
    G=[];owner={}
    for i in range(m):
        if i in owner:continue
        g=[];j=i
        while j not in owner:
            owner[j]=len(G);g.append(j);j=j*p%m
        G.append(g)
    odd=[j for j,g in enumerate(G) if y[g[0]]%2]
    zero=[j for j,g in enumerate(G) if not y[g[0]]]
    need=(k-sum(len(G[j]) for j in odd))//4
    a=[int(j in odd) for j in range(len(G))]
    lags=sorted({min(owner[i],owner[-i%m]) for i in range(1,m)})
    terms=[]
    for l in lags:
        h=G[l][0]
        c=Counter(tuple(sorted((owner[i],owner[(i+h)%m]))) for i in range(m))
        terms.append([(i,j,v) for (i,j),v in c.items()])
    def corr(x):return [sum(x[i]*x[j]*v for i,j,v in row) for row in terms]
    def pack(v,s):
        assert all(t%s==0 for t in v)
        return sum(((t//s)&1)<<i for i,t in enumerate(v))
    base=corr(a);cols={}
    for i in odd+zero:
        a[i]+=2;cols[i]=pack([v-w for v,w in zip(corr(a),base)],2);a[i]-=2
    reduce,_=space([cols[i] for i in odd])
    target=reduce(pack(base,2))[0]
    by=defaultdict(list)
    for i in zero:by[len(G[i])].append(i)
    residues={i:reduce(cols[i])[0] for i in zero}
    def xor(ids,table):
        v=0
        for i in ids:v^=table[i]
        return v
    def selections():
        if not by:
            if need==0 and target==0:yield ()
            return
        w=max(by,key=lambda t:len(by[t]));pool=by[w];other=[i for i in zero if i not in pool]
        if len(other)>18:raise TimeoutError
        index={}
        for mask in range(1<<len(other)):
            if time.monotonic()>deadline:raise TimeoutError
            chosen=tuple(i for j,i in enumerate(other) if mask>>j&1)
            n,r=divmod(need-sum(len(G[i]) for i in chosen),w)
            if r or not 0<=n<=len(pool):continue
            u=n//2
            if math.comb(len(pool),u)>500000:raise TimeoutError
            if u not in index:
                index[u]=defaultdict(list)
                for x in combinations(pool,u):index[u][xor(x,residues)].append(x)
            goal=target^xor(chosen,residues)
            for right in combinations(pool,n-u):
                if time.monotonic()>deadline:raise TimeoutError
                for left in index[u].get(goal^xor(right,residues),()):
                    if not left or left[-1]<right[0]:yield chosen+left+right
    stats=Counter()
    for twos in selections():
        stats['supports']+=1
        for mask in masks([cols[i] for i in odd],pack(base,2)^xor(twos,cols)):
            if time.monotonic()>deadline:raise TimeoutError
            b=a[:]
            for i in twos:b[i]=-2
            for j,i in enumerate(odd):
                if mask>>j&1:b[i]=-1
            stats['mod4']+=1
            for signs in masks([cols[i] for i in twos],pack(corr(b),4)):
                if time.monotonic()>deadline:raise TimeoutError
                stats['mod8']+=1
                z=b[:]
                for j,i in enumerate(twos):
                    if signs>>j&1:z[i]=2
                if any(corr(z)):continue
                x=[(y[i%m]+(-1)**i*z[owner[i%m]])//2 for i in range(2*m)]
                assert max(map(abs,x))<=1 and validate(x,k)
                return dict(status='row',row=x,stats=dict(stats))
    return dict(status='no_lift_for_this_projection',stats=dict(stats))
if __name__=='__main__':
    y=json.loads(Path(__file__).with_name('projection.json').read_bytes())
    print(json.dumps(solve(y,13,169)))

