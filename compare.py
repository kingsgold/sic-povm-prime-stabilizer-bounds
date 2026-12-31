"""Use literal value sums as a third check on the leading coefficients."""
from blocks import edges, table
from direct import functions

def check(p,d):
    h=(p-1)//6
    s=0 if d==1 else h//d
    labels=[('pure',0)]
    if not s:
        labels+=[('pt',1),('pt',-1)]+[('pure',k) for k in range(1,4)]
        for sign in [1,-1]:
            for v in range(1,6):
                for u in range(6):
                    if u<=(-u-v)%6:
                        labels.append(('K',sign,u,v))
    labels.extend(('H',m,x,y) for m in range(4) for x,y in edges(m,not s))
    vals=list(functions(p,d,p))
    assert len(labels)==len(vals[0])
    idx={a:i for i,a in enumerate(labels)}
    sums=[]
    for r in range(1,p):
        R=pow(r,-1,p)
        if r<=R:sums.append((r,R))
    out=0
    for m in range(4):
        block=[] if s and m else [('pure',m)]
        if m==0:
            block+=[tag for tag in labels if tag[0]=='H' and tag[3]+tag[1]>=6]
        block+=[tag for tag in labels if tag[0]=='H' and tag[1]==m and tag[3]+m<6]
        if not s:
            for sign in (1,-1):
                if not m:block.append(('pt',sign))
                for v in range(1,min(6,7-2*m)):
                    block.append(('K',sign,m,v))
                    if not m:
                        for w in range(1,v//2+1):
                            block.append(('K',sign,6-v+w,v))
        T=table(p,s,m,h)
        assert len(T)==len(block)
        for lab,col in zip(block,T):
            def moment(i):
                return sum(row[idx[lab]]*(pow(r,-i,p)+(pow(R,-i,p) if r!=R else 0))
                           for (r,R),row in zip(sums,vals))%p
            assert not any(moment(i) for i in range(1,m*h)),(p,d,lab,'early')
            j0=int(m==0)
            exact=[moment(i) for i in range(m*h+j0,m*h+h)]
            test=col[j0:]
            nonzero=next((i for i,z in enumerate(test) if z),None)
            if nonzero is None:
                assert not any(exact)
            else:
                f=exact[nonzero]*pow(test[nonzero],-1,p)%p
                assert f and exact==[f*z%p for z in test],(p,d,lab,exact[:6],test[:6])
            out+=1
    assert out==len(labels)
    return out

if __name__=='__main__':
    for p in (31,103,151,307):
        for d in [1,(p-1)//6]:
            print(p,d,check(p,d),flush=True)
