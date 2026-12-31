"""Change the cyclotomic embedding on the primitive subgroup characters."""
from blocks import table,size
from reference import echelon

def alt(p):
    h=(p-1)//6
    return [p,h]+[len(echelon(table(p,2,m,min(h,size(m,False)+3)),p))
                  for m in range(4)]

if __name__=='__main__':
    import sys
    for line in open(sys.argv[1]):
        p,d,*r=map(int,line.split())
        if p>=223 and d==(p-1)//6:
            print(*alt(p))
