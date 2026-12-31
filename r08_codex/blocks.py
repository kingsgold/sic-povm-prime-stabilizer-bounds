"""Matrices of leading coefficients in characteristic p. Python integers only."""
from math import isqrt
from itertools import combinations_with_replacement

def primes(B):
    for p in range(7,B+1,12):
        if all(p%i for i in range(5,isqrt(p)+1,2)):
            yield p

def orders(h):
    return sorted({d for i in range(1,isqrt(h)+1) if h%i==0 for d in (i,h//i)}-{1})

def edges(m,fixed):
    for x,y in combinations_with_replacement(range(6),2):
        if m<=y-x<=6-m and (not fixed or (x and (y+m)%6)):
            yield x,y

def size(m,fixed):
    return ([45,15,6,1] if fixed else [36,10,3,0])[m]

def folds(p,s,length):
    h=(p-1)//6
    fact=[1]
    inv=[0]
    for j in range(1,length):
        fact.append(fact[-1]*j%p)
        inv.append(pow(j,-1,p))
    # factors independent of the orientation's second pair
    from functools import lru_cache
    @lru_cache(None)
    def factor(a,D,rising):
        z=[1]
        for j in range(1,length):
            t=a+j if rising else a-j+1
            z.append(z[-1]*t*inv[j]*pow(D+j,-1,p)%p)
        return z
    for m in (1,2,3):
        for x,y in edges(m,s==0):
            if y+m<6:continue
            col=[0]*length
            for a in (x+m,y):
                for e,c in ((x,y+m-6),(y+m-6,x)):
                    D=(a-e)*h
                    A=factor(s+h*a,D,True)
                    B=factor(s+h*c,p-1-D,False)
                    for j in range(length):
                        col[j]+=fact[j]*sum(A[i]*B[j-i] for i in range(j+1))
            yield [z%p for z in col]

def table(p,s,m,length):
    """Series normalized by their first nonzero scalar. j in [0,length)."""
    h=(p-1)//6
    D=h*m
    inv=[0]+[pow(i,-1,p) for i in range(1,length)]
    cols=[[1]+[0]*(length-1)] # pure power; in nonfixed only constant
    if s and m:
        cols=[]
    if not m:
        cols.extend(folds(p,s,length))
    for x,y in edges(m,s==0):
        if y+m>=6:continue
        # product of two confluent series, before the common row scaling
        A=[1]
        B=[1]
        weights=[1]
        for i in range(1,length):
            f=pow(D+i,-1,p)
            A.append(A[-1]*(s+x*h+D+i)*inv[i]*f%p)
            B.append(B[-1]*(s+y*h+1-i)*inv[i]*f%p)
            weights.append(weights[-1]*(D+i)%p)
        cols.append([weights[j]*sum(A[l]*B[j-l] for l in range(j+1))%p for j in range(length)])
    if not s:
        # reciprocal orbits of Kummer columns, and point masses
        for sign in [1,-1]:
            if m==0:
                cols.append([sign**j%p for j in range(length)])
            for v in range(1,min(6,7-2*m)):
                def hyper(w):
                    H=[1]
                    for j in range(1,length):
                        H.append(H[-1]*sign*((v-w)*h-j+1)*pow(w*h+j,-1,p)%p)
                    return H
                cols.append(hyper(0))
                if m==0:
                    for w in range(1,v//2+1):
                        cols.append([(a+b)%p for a,b in zip(hyper(w),hyper(v-w))])
    if len(cols)!=size(m,s==0):
        raise ValueError((p,s,m,len(cols)))
    return cols

if __name__=='__main__':
    import sys
    from reference import echelon
    for p in map(int, sys.argv[1:]):
        h=(p-1)//6
        for s in [0,1,h//3,h//5]:
            if s and h%s: continue
            print(p,s,[(len(M),len(echelon(M,p))) for m in range(4)
                       for M in [table(p,s,m,min(h, size(m,not s)+8))]])
