"""Literal small-field reference, without binomial expansions or orbit reduction."""
from itertools import combinations_with_replacement as pairs

def columns(m):
    pp = list(pairs(range(m),2))
    return [(a,b,c,d) for a,b in pp for c,d in pp if (a+b-c-d)%6==0]

def echelon(rows,p):
    basis={}
    for row in rows:
        r = list(row)
        for i,x in enumerate(r):
            if x%p:
                if i not in basis:
                    y=pow(x,-1,p)
                    basis[i]=[z*y%p for z in r]
                    break
                r[i:]=[(u-x*v)%p for u,v in zip(r[i:],basis[i][i:])]
    return basis

def direct(p,s):
    h=(p-1)//6
    exps=[s+i*h for i in range(6 if s else 7)]
    cols=columns(len(exps))
    # index 6 for the fixed branch denotes x^(p-1)
    f=[[pow(x,t,p) for x in range(p)]*3 for t in exps]
    g=[[pow(x,(p-1-t if t and t<p-1 else t),p) for x in range(p)]*3 for t in exps]
    def sym(u,v):
        return [a*b%p for a,b in zip(u,v)]
    def pair(T,a,b,L,R):
        return [(T[a][x+L]*T[b][x+R]+T[b][x+L]*T[a][x+R])%p for x in range(p)]
    for r in range(1,p):
        I={ij:pair(f,*ij,0,r+1) for ij in pairs(range(len(f)),2)}
        J={ij:pair(g,*ij,1,r) for ij in pairs(range(len(g)),2)}
        yield [sum(sym(I[a,b],J[c,d]))%p for a,b,c,d in cols]

if __name__=="__main__":
    import sys
    for q in map(int,sys.argv[1:]):
        for s in (1,0):
            cols=columns(6 if s else 7)
            base=echelon(direct(q,s),q)
            print(q,s,len(cols),len(base),[cols[i] for i in base if cols[i][0]==cols[i][1]==cols[i][2]==cols[i][3]],flush=True)
