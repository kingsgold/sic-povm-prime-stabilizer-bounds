"""Generate the leading rank ledger, one row per (dimension, character order)."""
from blocks import primes, orders, table, size
from reference import echelon

def scan():
    for p in primes(117769):
        if p<31:
            continue
        h=(p-1)//6
        for d in ([1] if p<=69103 else [])+orders(h)[::-1]:
            s=0 if d==1 else h//d
            yield [p,d]+[len(echelon(table(p,s,m,min(h,size(m,s==0)+3)),p)) for m in range(4)]

if __name__=='__main__':
    import sys
    failed=[]
    num=0
    for row in scan():
        print(*row)
        num+=1
        if row[2:]!=[size(m,row[1]==1) for m in range(4)]:failed.append(row)
    print('units',num,'exceptions',len(failed),'examples',failed[:22],file=sys.stderr)
