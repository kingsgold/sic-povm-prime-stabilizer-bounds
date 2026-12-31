"""Build primary certificates. Run under the slot wrapper in replay.sh."""
import os,subprocess,sys
from pathlib import Path
from direct import small

def build(src,exe):
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-Wall','-Wextra','-Werror',src,'-o',exe],check=True)

def emit(dest):
    dest.mkdir(parents=True,exist_ok=True)
    for name in ['fast','lift']:build(name+'.cpp',dest/name)
    with (dest/'blocks.txt').open('w') as f:
        subprocess.run([dest/'fast'],check=True,stdout=f)
    cases=[]
    for row in (dest/'blocks.txt').read_text().splitlines():
        p,d,s,*r=map(int,row.split())
        k=67 if d==1 else 49
        if sum(r)<k and p+1>=2*k:cases.append((p,d))
    print('direct fallback',len(cases),cases[:24],flush=True)
    if any(p>1000 for p,d in cases):raise ArithmeticError('unexpected block failure')
    with (dest/'values.txt').open('w') as f:
        for p,d in cases:print(*small(p,d),file=f,flush=True)
    with (dest/'lifts.txt').open('w') as f:
        for case in Path('cases.txt').read_text().splitlines():
            subprocess.run([dest/'lift',*case.split(),'-1'],check=True,stdout=f)

if __name__=='__main__':
    emit(Path(sys.argv[1]))
