"""One command that repeats every exact statement of section 10 of ../haar-six-moment-involution-strata.md:
the hand proof (lemma_check.py, lemma_census.py) and the three certificates (reproduced, then verified in two ways).
The standard output is deterministic; times go to the standard error.  One process at a time.
Exit code 0 iff every program ends as stated and every damaged input is refused."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
ok = True


def run(args, cwd=HERE):
    p = subprocess.run([sys.executable, *args], cwd=cwd, env=ENV, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    print(f'{" ".join(args)}: exit {p.returncode}  [{time.time()-T0:.0f}s]', file=sys.stderr, flush=True)
    return p


def step(args, last=None):
    global ok
    print(f'=== {" ".join(args)}', flush=True)
    p = run(args)
    print(p.stdout, end='')
    good = p.returncode == 0 and (last is None or p.stdout.rstrip().splitlines()[-1] == last) and 'FAIL' not in p.stdout
    if not good:
        print(p.stderr[-2000:])
    print(('OK   ' if good else 'BAD  ') + ' '.join(args), flush=True)
    ok &= good


def damaged(what, files, edit, args):
    """copy files to a fresh directory, damage one of them, run a program there: it must report the failure"""
    global ok
    with tempfile.TemporaryDirectory() as d:
        for f in files:
            shutil.copy(os.path.join(HERE, f), d)
        edit(d)
        p = run(args, cwd=d)
    good = p.returncode != 0 and 'RESULT: FAILED' in p.stdout
    print(('OK   ' if good else 'BAD  ') + f'control: {what}: refused with exit code {p.returncode}', flush=True)
    ok &= good


def edit_json(name, k):
    def f(d):
        q = os.path.join(d, name)
        x = json.load(open(q))
        x['phi'][k]['terms'][0][0] = str(int(x['phi'][k]['terms'][0][0]) + 1)
        json.dump(x, open(q, 'w'))
    return f


def edit_text(name, old, new):
    def f(d):
        q = os.path.join(d, name)
        s = open(q).read()
        assert s.count(old) == 1, (name, old, s.count(old))
        open(q, 'w').write(s.replace(old, new))
    return f


RES = 'RESULT: as stated'
# first proof: the hand proof, its identities and the lemma at integer rays
step(['lemma_check.py'], RES)
LF = ['book_defs.py', 'lemma_check.py']
damaged('lemma_check.py, (E4) with a minus sign', LF, edit_text('lemma_check.py', '(1 + EPS[p]) * (TZ + TT)', '(1 + EPS[p]) * (TZ - TT)'), ['lemma_check.py'])
damaged('lemma_check.py, case 1 ends with -D^2 x C instead of -(3/2) D^2 x C', LF,
        edit_text('lemma_check.py', 'good &= zero_mod(2 * val + 3 * D**2 * x * C)', 'good &= zero_mod(val + D**2 * x * C)'), ['lemma_check.py'])
damaged('lemma_check.py, partner h = g (1 + s\') instead of g s\'', LF,
        edit_text('lemma_check.py', 'h = mul(mul(V[s], G), V[t])', 'h = mul(mul(V[s], G), tuple(x + y for x, y in zip(ONE, V[t])))'), ['lemma_check.py'])
step(['lemma_census.py', '5', '11', '17', '23'], RES)
# second proof: the certificate files are reproduced and verified
print('=== make_cert.py, make_cert_gV.py')
SRC = ['book_defs.py', 'reduced.py', 'cert_search.py', 'sparse_search.py', 'make_cert.py', 'cert_gv.py', 'make_cert_gV.py']
with tempfile.TemporaryDirectory() as d:
    for f in SRC:
        shutil.copy(os.path.join(HERE, f), d)
    run(['make_cert.py', 'II', '5'], cwd=d)
    run(['make_cert.py', 'I', '6'], cwd=d)
    run(['make_cert_gV.py'], cwd=d)
    for f in ('cert_I.json', 'cert_II.json', 'cert_gV.json'):
        a, b = (hashlib.sha256(open(os.path.join(x, f), 'rb').read()).hexdigest() for x in (d, HERE))
        print(('OK   ' if a == b else 'BAD  ') + f'{f} is reproduced, sha256 {b}')
        ok &= a == b
step(['check_cert.py'], RES)
step(['check_cert_grid.py'], RES)
step(['check_cert_gV.py'], RES)
CF = ['book_defs.py', 'check_cert.py', 'check_cert_grid.py', 'cert_I.json', 'cert_II.json']
damaged('one coefficient of cert_II.json changed by 1, check_cert.py', CF, edit_json('cert_II.json', 7), ['check_cert.py'])
damaged('one coefficient of cert_I.json changed by 1, check_cert.py', CF, edit_json('cert_I.json', 11), ['check_cert.py'])
damaged('one coefficient of cert_I.json changed by 1, check_cert_grid.py', CF, edit_json('cert_I.json', 11), ['check_cert_grid.py'])
# (h = i g i^-1 i is the ray of i g, where the same certificate holds; so the damaged partner has to be another one)
damaged('type II with the partner g j instead of i g i^-1 j, check_cert_grid.py', CF, edit_text('check_cert_grid.py', "else mul(h, J)", "else mul(g, J)"), ['check_cert_grid.py'])
damaged('one coefficient of cert_gV.json changed by 1, check_cert_gV.py', ['check_cert_gV.py', 'cert_gV.json'], edit_json('cert_gV.json', 5), ['check_cert_gV.py'])
damaged('labels V g instead of g V, check_cert_gV.py', ['check_cert_gV.py', 'cert_gV.json'],
        edit_text('check_cert_gV.py', 'LAB = [lift(o) for o in OLD] + [mul(G, v) for v in V]', 'LAB = [lift(o) for o in OLD] + [mul(v, G) for v in V]'), ['check_cert_gV.py'])
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
