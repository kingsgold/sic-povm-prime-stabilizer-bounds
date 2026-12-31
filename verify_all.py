"""Cold replay of the finite sixth-power exclusions. See README.md."""
import json
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.dont_write_bytecode = True
from compare import check
from direct import small
from validate import CONTROLS, audit, read, require

NAMES = ['selectMoment', 'balancedWindow', 'balancedNoWrap', 'excessLow',
         'excessWrap', 'cutRows', 'classify', 'recover']
CASES = [[31,5,61,4,4], [43,7,127,4,3], [67,11,199,3,3], [79,13,157,3,3]]
OPEN = [31,43,67,79,103,127,139,223]


def capture(args, cwd, **kwargs):
    run = subprocess.run(args, cwd=cwd, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, **kwargs)
    if run.returncode:
        raise RuntimeError(f'{args[0]}: exit {run.returncode}\n{run.stdout[-1500:]}')
    return run.stdout.strip()


def proof(work):
    env = dict(os.environ, LEAN_PATH=str(work), LEAN_NUM_THREADS='1',
               LEAN_STACK_SIZE_KB='8192', MIMALLOC_ARENA_RESERVE='64MiB')
    version = capture(['lean', '--version'], ROOT, env=env)
    require(version.startswith('Lean (version 4.36.0,'), 'Lean version')
    require((ROOT/'lean-toolchain').read_text().strip() == 'leanprover/lean4:v4.36.0', 'pin')
    src = (ROOT/'Carry.lean').read_text(encoding='utf-8')
    require(not re.search(r'\b(?:sorry|axiom|native_decide|unsafe|implemented_by|set_option|admit|extern)\b', src), 'proof source')
    require(re.findall(r'^import (\S+)', src, re.M) == ['Init'], 'import')
    require(re.findall(r'^theorem (\w+)', src, re.M) == NAMES, 'declarations')
    obj = work/'Carry.olean'
    require(not obj.exists(), 'stale proof')
    report = capture(['lean','--trust=0','-j1','-s4096','-M1024','-o',str(obj),'Carry.lean'], ROOT, env=env)
    deps = {}
    for line in report.splitlines():
        m = re.fullmatch(r"'Six\.(\w+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]+)\])", line)
        require(m is not None, 'unexpected proof output: '+line[:120])
        name, axioms = m.groups()
        require(name not in deps, 'duplicate proof output')
        deps[name] = axioms.split(', ') if axioms else []
        require(set(deps[name]) <= {'propext','Classical.choice','Quot.sound'}, 'axiom list')
    require(list(deps) == NAMES and obj.is_file(), 'proof coverage')
    replay = capture(['leanchecker','--fresh','-v','Carry'], work, env=env)
    require(replay == 'replaying Carry with --fresh', 'kernel replay')
    return {'version':'4.36.0', 'trust':0, 'module':'Carry', 'dependencies':deps,
            'replay':replay.splitlines()[-1]}


def compile_all(work):
    for name in ('fast','raw','values','lift','rebuild'):
        args = ['g++','-std=c++17','-O3','-Wall','-Wextra','-Werror',
                str(ROOT/(name+'.cpp')),'-o',str(work/name)]
        capture(args, work)


def ranks(work, main, reference):
    cases = read(ROOT/'cases.txt')
    require(cases == CASES, 'lifting parameters')
    for folder, command in ((main,[work/'fast']), (reference,[work/'raw','final'])):
        folder.mkdir()
        with (folder/'blocks.txt').open('x') as out:
            subprocess.run(command, cwd=folder, stdout=out, check=True)
    print('Recomputed both coefficient ledgers.', flush=True)
    direct = []
    for p,d,s,*ranks in read(main/'blocks.txt'):
        width = 67 if d == 1 else 49
        if sum(ranks) < width and p+1 >= 2*width:
            require(p <= 1000, 'unexpected fallback')
            direct.append(small(p,d))
    require(len(direct) == 24, 'direct checks')
    with (main/'values.txt').open('x') as out:
        for row in direct:
            print(*row, file=out)
    with (reference/'values.txt').open('x') as out:
        subprocess.run([work/'values'], input=''.join(f'{p} {d} {q}\n' for p,d,q,_ in direct),
                       text=True, cwd=reference, stdout=out, check=True)
    print('Recomputed all 24 direct tests. Lifting four character orders.', flush=True)
    with (main/'lifts.txt').open('x') as out:
        for case in cases:
            subprocess.run([work/'lift', *map(str,case), '-1'], cwd=main, stdout=out, check=True)
    with (ROOT/'cases.txt').open() as inp, (reference/'lifts.txt').open('x') as out:
        subprocess.run([work/'rebuild'], cwd=reference, stdin=inp, stdout=out, check=True)


def check_counts(main, summary):
    require(summary['units'] == {'fixed':1710,'nontrivial':14017}, 'unit counts')
    require(summary['blocks'] == 15693 and summary['direct_full'] == 22, 'rank totals')
    require(summary['weights'] == 24 and summary['fixed_open'] == OPEN, 'exceptions')
    require([(x['p'],x['q'],x['minor']) for x in summary['null_evaluations']]
            == [(31,1861,402),(43,3613,308)], 'distinguishing minors')
    blocks = read(main/'blocks.txt')
    values = read(main/'values.txt')
    lifts = read(main/'lifts.txt')
    result = {}
    for fixed, label in [(True,'fixed'),(False,'nontrivial')]:
        k = 67 if fixed else 49
        b = sum(sum(r)==k for p,d,s,*r in blocks if (d==1)==fixed)
        v = sum(rank==k for p,d,q,rank in values if (d==1)==fixed)
        w = len({(p,d) for p,d,*_ in lifts if (d==1)==fixed})
        result[label] = [b,v,w,b+v+w]
    require(result == {'fixed':[1696,6,0,1702],'nontrivial':[13997,16,4,14017]}, 'counts by branch')
    defects = {p:[row[-1] for row in lifts if row[0]==p] for p,*_ in CASES}
    require(defects == {31:[2]*6,43:[2]*6,67:[18]+[0]*5,79:[6]+[0]*5}, 'nullities')
    return {'by_method':result,'nullities':defects,'direct':values}


def controls(main, reference):
    rejected = {}
    for tag, expected in CONTROLS.items():
        run = subprocess.run([sys.executable,'-IB',str(ROOT/'verify_all.py'),'--mutant',
                              str(main),str(reference),tag], text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        require(run.returncode == 1 and run.stdout.strip() == 'REJECT '+expected, 'control: '+tag)
        rejected[tag] = {'exit':run.returncode, 'reason':expected}
    require(len(rejected) == 13, 'negative tests')
    return rejected


def main():
    require(__debug__, 'do not disable assertions')
    resource.setrlimit(resource.RLIMIT_CORE, (0,0))
    if len(sys.argv) == 5 and sys.argv[1] == '--mutant':
        try:
            audit(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4])
        except ValueError as exc:
            print('REJECT',exc)
            return 1
        return 0
    if len(sys.argv) != 1:
        raise SystemExit('usage: python3 -IB verify_all.py')
    with tempfile.TemporaryDirectory(prefix='sixth-', dir=Path.cwd()) as root:
        work = Path(root)
        first, second = work/'first', work/'second'
        print('Checking Carry.lean in an empty build directory.', flush=True)
        lean = proof(work)
        print('Eight kernel checks passed. Compiling five C++17 programs.', flush=True)
        compile_all(work)
        ranks(work, first, second)
        result = audit(first, second)
        details = check_counts(first, result)
        details['value_checks'] = [[p,d,check(p,d)] for p in (31,103,151,307) for d in (1,(p-1)//6)]
        bad = controls(first, second)
        require(audit(first, second) == result, 'positive recovery')
        print(json.dumps(dict(result, **details, all_passed=True, lean=lean,
                              negative_controls=bad, positive_recovery=True), sort_keys=True))
    return 0


if __name__ == '__main__':
    sys.exit(main())
