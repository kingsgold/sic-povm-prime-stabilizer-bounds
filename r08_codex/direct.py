"""Direct full-function rank at split primes. No coefficient extraction."""
from blocks import edges
from reference import echelon
from math import isqrt

def prime(x):
    return x>=2 and all(x%i for i in range(2,isqrt(x)+1))

def gen(p):
    return next(a for a in range(2,p) if len({pow(a,k,p) for k in range(p-1)})==p-1)

def split(p):
    q=p
    while True:
        q+=p-1
        if prime(q):return q

def functions(p,d,q):
    n=p-1
    h=n//6
    g=gen(p)
    w=pow(gen(q),(q-1)//n,q)
    s=h//d if d>1 else 0
    z=[0]*p
    for k in range(n):z[pow(g,k,p)]=pow(w,k,q)
    def char(e):
        return [0]+[pow(v,e%n,q) for v in z[1:]]
    X=[char(s+h*i)*3 for i in range(6)]
    Y=[char(-s-h*i)*3 for i in range(6)]
    def pair(Z,a,b,u,v):
        return [(Z[a][j+u]*Z[b][j+v]+Z[b][j+u]*Z[a][j+v])%q for j in range(p)]
    for r in range(1,p):
        R=pow(r,-1,p)
        if R<r:continue
        out=[1]
        if d==1:
            out.extend([int(r==1),int(r==p-1)])
            out.extend((X[u][r]+X[u][R])%q for u in range(1,4))
            for sign in (1,-1):
                for v in range(1,6):
                    for u in range(6):
                        if u<=(-u-v)%6:
                            out.append(sum(X[u][t]*X[v][(1+sign*t)%p] for t in (r,R))%q)
        for m in range(4):
            for x,y in edges(m,d==1):
                f=pair(X,x+m,y,0,1+r)
                t=pair(Y,x,(y+m)%6,1,r)
                out.append((4+sum(a*b for a,b in zip(f,t)))%q)
        yield out

def small(p,d):
    q=split(p)
    target=67 if d==1 else 49
    best=None
    for _ in range(4):
        k=len(echelon(functions(p,d,q),q))
        if best is None or best[-1]<k:best=[p,d,q,k]
        if k==target:return best
        q+=p-1
        while not prime(q):q+=p-1
    k=len(echelon(functions(p,d,p),p))
    if k>best[-1]:best=[p,d,p,k]
    return best

if __name__=='__main__':
    import sys
    for row in open(sys.argv[1]):
        p,d,*r=map(int,row.split())
        target=49 if d>1 else 67
        if sum(r)<target and 2*target<=p+1<=300:
            print(*small(p,d),flush=True)
