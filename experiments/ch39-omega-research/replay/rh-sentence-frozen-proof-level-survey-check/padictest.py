# 源码里在哪里造 p 进测试环（PadicTest）。只读本目录的 src/、code/ 与 files.txt。
# 用法：python3 -I padictest.py > padictest.txt
# 1. 沿 import 反向走，找出能看见 PadicTest 的文件；
# 2. 其中正文提到测试环一类名字的文件；
# 3. 在第 2 步的文件里，列出可能是测试环的尖括号组：至少三个分量，第一分量像类型或 _，第二分量是 _、函数或类型名；
# 4. 列出 cellPoint 的全部出现（另一条造测试环的路）。
import re, os
H = os.path.dirname(os.path.abspath(__file__)) + '/'
P = 'D5/S3/Zeros/GRH/'
files = [l.strip() for l in open(H + 'files.txt', encoding='utf-8') if l.strip()]
src = {f: open(H + 'src/' + f, encoding='utf-8').read() for f in files}
code = {f: open(H + 'code/' + f, encoding='utf-8').read() for f in files}
mod = {f[:-5].replace('/', '.'): f for f in files}
rev = {}
for m, f in mod.items():
    for x in re.findall(r'^(?:public )?(?:meta )?import (?:all )?([\w.]+)', src[f], re.M):
        if x in mod:
            rev.setdefault(x, set()).add(m)
root = 'D5.S3.Zeros.GRH.Lib.PadicComparison.Descent.ReductionModP'
assert root in mod
seen, st = {root}, [root]
while st:
    for y in sorted(rev.get(st.pop(), ())):
        if y not in seen:
            seen.add(y)
            st.append(y)
names = re.compile(r'PadicTest|\btilt\b|algFunctor|ringFunctor|perfectTilt|genericCoeff|genericRing|GenericRing|genericAlg|genericTest'
                   r'|genericOver|thickeningOver|HodgeTatePair|ProdRing|TiltRing|twist\b|crysThickening|LineStage|HasCoveringPoints')
hit = sorted(mod[m] for m in seen if names.search(code[mod[m]]))
print('能看见 PadicTest 的文件：%d；正文提到测试环一类名字的：%d' % (len(seen), len(hit)))

def groups(t):
    s = []
    for i, ch in enumerate(t):
        if ch == '⟨':
            s.append(i)
        elif ch == '⟩' and s:
            a = s.pop()
            yield a, t[a + 1:i]

def split(s):
    out, d, cur = [], 0, ''
    for ch in s:
        if ch in '([{⟨⦃':
            d += 1
        if ch in ')]}⟩⦄':
            d -= 1
        if ch == ',' and d == 0:
            out.append(cur.strip())
            cur = ''
        else:
            cur += ch
    return out + [cur.strip()]

IDX = re.compile(r'_|(ULift(\.\{\d\})? |P)?(Unit|Fin .*|Bool|Option .*|\{.*\}|[A-Z]\w*|Sigma.*|Σ.*|\(?Unit\)?)')
CEL = re.compile(r'_|fun.*|[A-Z]\w*|·.*|c\.Cell.*|\(.*\)')
rows = []
for f in hit:
    t = code[f]
    for a, s in sorted(groups(t)):
        c = [re.sub(r'\s+', ' ', x) for x in split(s)]
        if len(c) >= 3 and IDX.fullmatch(c[0]) and CEL.fullmatch(c[1]):
            rows.append((f[len(P):] if f.startswith(P) else f, t.count('\n', 0, a) + 1, re.sub(r'\s+', ' ', s)[:110]))
print('可能是测试环的尖括号组：%d' % len(rows))
for r in rows:
    print('%s:%d ⟨%s' % r)
print('cellPoint 的出现：')
for f in files:
    for i, l in enumerate(code[f].split('\n'), 1):
        if re.search(r'\bcellPoint\b', l):
            print('%s:%d %s' % (f[len(P):], i, l.strip()[:110]))
