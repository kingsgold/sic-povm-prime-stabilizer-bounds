"""Row reduction over a prime field."""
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
