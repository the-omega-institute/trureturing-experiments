from collections import defaultdict
from pathlib import Path
import json
import re

from flint import arb, ctx

ROOT = Path(__file__).parent
ctx.prec = 400

def load(block):
    return json.loads((ROOT / f'{block}-320.json').read_text())

def fmt(ball, digits=9):
    return arb(ball).str(digits,radius=False)

def table(headers, rows):
    print('| ' + ' | '.join(headers) + ' |')
    print('| ' + ' | '.join(['---']*len(headers)) + ' |')
    for row in rows:
        print('| ' + ' | '.join(map(str,row)) + ' |')
    print()

def summary():
    print('# Cycle 12 numerical verification\n')
    print('Python-flint 0.9.0 and FLINT 3.6.0 from /tmp/burnol-cycle8/venv. '
          'The requested virtual environment did not have python-flint. '
          'The JSON files contain the enclosures. Numbers below show rounded midpoints.\n')
    print('## Cross-precision comparisons\n')
    def row(block):
        stats=(ROOT/f'results{block}.log').read_text().splitlines()[:4]
        return [str(block) if block else '4 residue data',stats[0].split()[0],
                *(re.search(r'<= (\S+)',x)[1] for x in stats[1:4])]
    table(['Block','Pairs','Max midpoint gap','Max 256-bit radius','Max 320-bit radius'],
          [row(b) for b in (1,2,3,4,0)])
    print('The primary count compares identical quantities. The raw finite integrals '
          'are also compared when both runs use the same cutoff. The Gaussian certificates '
          'include the analytic tails and use quadrature tolerances below the working precision.\n')
    print('## Sturm–Liouville and Schwartz wavefronts\n')
    data=load('block1')
    table(['R','Even eigenvalue × R²/π²','Odd eigenvalue × R²/π²'],
          [[s,fmt(data[f'{s}/even/ratio'],13),fmt(data[f'{s}/odd/ratio'],13)]
           for s in ('0.001','0.01','0.1','0.5','1','2','4','8','20','50')])
    rows=[]
    for lattice in ('L6','L9'):
        for R in ('1','0.25','0.1','0.05','0.02','0.01','0.005'):
            for profile in ('rescaled','cancelled'):
                prefix=f'{lattice}/{R}/{profile}'
                rows.append([lattice,R,profile,*[fmt(data[f'{prefix}/{x}'])
                             for x in ('intra','correlation','B1A','threshold-postSchur')]])
    table(['Lattice','R','Profile','Intra-branch norm','Correlation','B_1A',
           'Post-Schur frequency threshold (ε=0.01)'],rows)
    print('## Reciprocal arithmetic mean\n')
    data=load('block2')
    rows=[]
    for s in ('1.25','0.75','0.5'):
        for lattice in ('L1','L2','L3','L4','L5','L6','L7a','L7b','L8','L9'):
            prefix=f'{s}/{lattice}'
            cross=arb(data[f'{prefix}/maxSAB'])
            mx='0 exact (enclosure ≤ '+cross.abs_upper().str(4,radius=False)+')' if cross.contains(0) else fmt(cross)
            vals=[fmt(data[f'{prefix}/{x}']) for x in ('correlation','condition')]
            rows.append([s,lattice,*vals,mx])
    table(['σ','Partition','Correlation','Condition number','Max absolute cross-Schur entry'],rows)
    print('## Gaussian finite-height kernels\n')
    data=load('block3')
    rows=[]
    for s in ('1.25','0.75'):
        for T in (2,4,8,16,32):
            for mode in ('-','+'):
                prefix=f'window/{s}/{T}/{mode}'
                rows.append([s,T,mode,*[fmt(data[f'{prefix}/{x}']) for x in
                             ('L2','L2b','L2/maxAPDifference','L2b/maxAPDifference')]])
    table(['σ','T','Sign','L2 correlation','L2b correlation','L2 max entry difference',
           'L2b max entry difference'],rows)
    print('## Zero sensitivity at T=10\n')
    data=load('block4')
    rows=[]
    for delta,real,mock in zip(('0.1','0.01','0.001','0.0001'),
                               ('3/5','51/100','501/1000','5001/10000'),
                               ('17/20','19/25','751/1000','7501/10000')):
        for family,s,mode in [('real',real,'-'),('mock',mock,'-'),('mock',mock,'+')]:
            prefix=f'{family}/{s}/10/{mode}'
            rows.append([delta,family,mode,*[fmt(data[f'{prefix}/{x}'],12)
                          for x in ('G1,1','dG11','dS22','dS33','dTrace','S33I12')]])
    table(['δ','Function','Sign','G11','δ G11','δ S22','δ S33','δ trace','S33 given {1,2}'],rows)
    print('## Quadrature performance\n')
    for block in (3,4):
        rows=[json.loads(l) for l in (ROOT/f'certified-integrals-{block}.jsonl').read_text().splitlines()]
        groups=defaultdict(list)
        for r in rows:
            groups[tuple(r['job'][:5])].append(r)
        table(['Bits','Function','σ','T','Sign','Cutoff range','Max job seconds'],
              [[*key,f"{min(x['L'] for x in rs)}–{max(x['L'] for x in rs)}",
               f"{max(x['elapsed'] for x in rs):.2f}"] for key,rs in sorted(groups.items())])
    print('Times are elapsed durations of the selected concurrent jobs. '
          'Some jobs integrate one log ratio, and some integrate a group of ratios.')

if __name__=='__main__':
    summary()
