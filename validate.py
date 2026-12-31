"""Compare a complete exact rank ledger with independently rebuilt artifacts."""
from math import isqrt,gcd,comb
from pathlib import Path
from collections import Counter

def require(ok,tag):
    if not ok:raise ValueError(tag)

def prime(p):
    return p>=2 and all(p%i for i in range(2,isqrt(p)+1))

def read(f):
    return [list(map(int,l.split())) for l in Path(f).read_text().splitlines()]

def domain():
    out=[]
    for h in range(5,19629,2):
        p=h*6+1
        if p>117769 or not prime(p):continue
        if p<=69103:out.append((p,1))
        fact={v for j in range(1,1+isqrt(h)) if h%j==0 for v in (j,h//j)}
        out.extend((p,d) for d in sorted(fact) if d>1)
    return out

def generator(q):
    factors=[k for k in range(2,q) if (q-1)%k==0 and prime(k)]
    return next(z for z in range(2,q) if all(pow(z,(q-1)//k,q)!=1 for k in factors))

def nulls(p,mutant=False):
    # Two independent annihilators in every weight for p=31,43.
    n=p-1
    g=generator(p)
    H={pow(g,6*i,p) for i in range(n//6)}
    K={(-x)%p for x in H} if not mutant else H
    def sums(S):return {(x+y)%p for x in S for y in S}
    require(not sums(H)&sums(K) and not H&K,'disjoint')
    q=1+p*n
    while not prime(q):q+=p*n
    a=generator(q)
    w=pow(a,(q-1)//n,q)
    z=pow(a,(q-1)//p,q)
    require(len({pow(w,j,q) for j in range(n)})==n and pow(z,p,q)==1 and z!=1,'roots')
    theta={pow(g,j,p):pow(w,j,q) for j in range(n)}
    # Original X all equal. Fourier partners from actual sums, not Gauss formula.
    f={x:theta[x] for x in H}
    t={x:pow(theta[x],-1,q) for x in K}
    def transform(v,e):
        return {x:sum(y*pow(z,e*x*j,q) for j,y in v.items())%q for x in range(p)}
    def expansion(v,e):
        require(v[0]==0,'origin')
        return [sum(v[x]*pow(theta[x],-e*(1+i*n//6),q) for x in theta)*pow(n,-1,q)%q for i in range(6)]
    X=expansion(transform(t,-1),1)
    Y=expansion(transform(f,1),-1)
    require(all(X+Y),'fourier support')
    diff=(X[0]*X[2]-X[1]**2)%q
    require(diff!=0,'minor')
    return dict(p=p,q=q,H=sorted(H),X=X,Y=Y,minor=diff)

def compare(data,cold,units):
    block,small,lift=data
    rb,rs,rl=cold
    require([(p,d) for p,d,*_ in block]==units,'domain')
    need=[]
    for p,d,s,*r in block:
        h=(p-1)//6
        require(0<=s<h and h//gcd(h,s)==d,'character order')
        target=([45,15,6,1] if d==1 else [36,10,3,0])
        require(len(r)==4 and all(0<=i<=min(h,j) for i,j in zip(r,target)),'block size')
        if r!=target and p+1>=2*sum(target):need.append((p,d))
    require(block==rb,'cold blocks')
    require([(p,d) for p,d,*_ in small]==need,'fallback domain')
    unresolved=[]
    for p,d,q,k in small:
        require(prime(q) and (q-1)%(p-1)==0,'split field')
        if d==1 and k==65 and p in (139,223):
            unresolved.append(p)
        else:
            require(k==(67 if d==1 else 49),'function rank')
    require(small==rs,'cold values')
    residual={(p,d) for p,d,s,*r in block if sum(r)!=(67 if d==1 else 49)}-set(need)
    require(residual=={(p,d) for p,d in units if p< (133 if d==1 else 97)},'residual domain')
    required=[(p,d,t) for p,d in sorted(residual) if d!=1 for t in range(6)]
    require([(r[0],r[1],r[5]) for r in lift]==required,'weight coverage')
    for p,d,q,A,B,t,rows,cols,r,delta in lift:
        require((A,B)=={31:(4,4),43:(4,3),67:(3,3),79:(3,3)}[p],'bidegree')
        require(2<=q<=4999 and prime(q) and (q-1)%(p-1)==0,'lift split')
        require(rows==((p+3)//2)*comb(A+3,5)*comb(B+3,5),'row count')
        require(cols-r==delta and delta>=0,'nullity')
        if p<50:require(delta==2,'two nulls')
        elif t:require(delta==0,'mixed monomial')
    for p,d in sorted(residual):
        if d==1:continue
        sub=[l for l in lift if l[0]==p]
        A,B=sub[0][3:5]
        require(len({l[2] for l in sub})==1,'split consistency')
        require(sum(l[7] for l in sub)==comb(A+5,5)*comb(B+5,5),'column count')
    require([r[:6]+r[7:9] for r in lift]==rl,'cold lifts')
    return sorted([p for p,d in residual if d==1]+unresolved)

CONTROLS = {
    'missing unit': 'domain',
    'duplicate unit': 'domain',
    'kill character': 'character order',
    'lower rank': 'cold blocks',
    'forged extra column': 'block size',
    'omit direct case': 'fallback domain',
    'wrong root order': 'split field',
    'singular direct': 'function rank',
    'skip weight': 'weight coverage',
    'alter bidegree': 'bidegree',
    'false full rank': 'nullity',
    'replace weight': 'weight coverage',
    'overlap supports': 'disjoint',
}


def corrupt(tag, data):
    blocks, values, lifts = data
    if tag == 'missing unit':
        blocks.pop()
    elif tag == 'duplicate unit':
        blocks.append(blocks[-1])
    elif tag == 'kill character':
        blocks[-1][2] = 0
    elif tag == 'lower rank':
        blocks[-1][3] = 35
    elif tag == 'forged extra column':
        blocks[-1][3] = 37
    elif tag == 'omit direct case':
        values.pop()
    elif tag == 'wrong root order':
        values[0][2] = 3
    elif tag == 'singular direct':
        values[0][3] = 1
    elif tag == 'skip weight':
        lifts.pop()
    elif tag == 'alter bidegree':
        lifts[0][3] = 2
    elif tag == 'false full rank':
        lifts[0][8] = lifts[0][7]
    elif tag == 'replace weight':
        lifts[3][5] = 4
    elif tag != 'overlap supports':
        raise KeyError(tag)


def audit(evidence, cold, fault=None):
    data=[read(evidence/f) for f in ('blocks.txt','values.txt','lifts.txt')]
    rec=[sorted(read(cold/'blocks.txt')),read(cold/'values.txt'),read(cold/'lifts.txt')]
    units=domain()
    if fault is not None:
        corrupt(fault, data)
    remaining=compare(data,rec,units)
    witnesses=[nulls(p, fault == 'overlap supports') for p in (31,43)]
    count=Counter('fixed' if d==1 else 'nontrivial' for p,d in units)
    return dict(units=dict(count),blocks=sum(sum(r)==(67 if d==1 else 49) for p,d,s,*r in data[0]),
                direct_full=sum(k==(67 if d==1 else 49) for p,d,q,k in data[1]),
                weights=len(data[2]),fixed_open=remaining,
                null_evaluations=witnesses)
