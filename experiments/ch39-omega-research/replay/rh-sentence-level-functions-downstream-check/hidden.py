"""文本搜索看不见的用法，能不能排除。只读副本，不写文件。用法：python3 -B hidden.py <副本的目录>，副本的取法见 blocks.py。
一、策略不写名字就能用上一条引理，只有两条路：引理带标签（simp、aesop、grind、instance、ext、gcongr 等），或者它在语境里当假设。
    这里查：与连续性、相对仿射有关的声明有没有带标签；有没有 attribute [...] 给它们补标签。
二、连续性的项（产生者的名字）有没有被 have / let / obtain / haveI / suffices 放进语境。
三、谁（直接或间接）导入 ContinuityAtlas：别的模块根本用不上它。"""
import os
import re
import sys
from collections import defaultdict

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'src')
PRE = 'D5/S3/Zeros/GRH'
files = []
for d, _, fs in os.walk(os.path.join(ROOT, PRE)):
    files += [os.path.join(d, f) for f in fs if f.endswith('.lean')]
if os.path.exists(os.path.join(ROOT, PRE + '.lean')) and os.path.join(ROOT, PRE + '.lean') not in files:
    files.append(os.path.join(ROOT, PRE + '.lean'))
text = {os.path.relpath(f, ROOT): open(f, encoding='utf-8').read() for f in files}
print('文件 %d' % len(text))

NAMES = ['IsCohomContinuous', 'of_isRelAffine', 'isFilteredColimit_antitoneFamily', 'isFilteredColimit_adjoin', 'of_atlas', 'isCohomContinuous',
         'isCohomEquiv_of_connected', 'IsRelAffine', 'isRelAffine_of_zero_unit_locus', 'isRelAffine_zeroPoints', 'isRelAffine_killingPlaces',
         'isRelAffine_placesFiniteOn', 'isRelAffine_pointMap', 'hasCohomDenseImage_of_lifts', 'of_affine_cover']
DECL = re.compile(r'^(?P<mods>(?:@\[[^\]]*\]\s*|private\s+|protected\s+|noncomputable\s+|local\s+|scoped\s+)*)(?P<kw>lemma|theorem|def|abbrev|instance|structure|class)\s+(?P<name>\S+)', re.M)

print('\n== 一、带标签的声明 ==')
tagged = 0
for f, s in sorted(text.items()):
    for m in DECL.finditer(s):
        last = m.group('name').split('.')[-1]
        if m.group('name') in NAMES or last in NAMES or m.group('name').startswith(('IsRelAffine.', 'IsCohomContinuous.')):
            line = s.count('\n', 0, m.start()) + 1
            prev = s[:m.start()].rstrip('\n').split('\n')[-1]
            tag = '@[' in m.group('mods') or prev.lstrip().startswith('@[') or m.group('kw') in ('instance', 'class')
            tagged += tag
            print('  %-62s %-8s %-52s %s' % ('%s:%d' % (f.replace(PRE + '/Lib/', ''), line), m.group('kw'), m.group('name'), '带标签' if tag else '不带标签'))
print('  带标签的共 %d 条' % tagged)
attr = [(f, i, l) for f, s in text.items() for i, l in enumerate(s.split('\n'), 1) if re.match(r'\s*(local\s+)?attribute\s*\[', l)]
hit = [(f, i, l) for f, i, l in attr if any(n in ' '.join(text[f].split('\n')[i - 1:i + 3]) for n in NAMES)]
print('  attribute 语句共 %d 条，其中连同后三行提到这些名字的 %d 条' % (len(attr), len(hit)))
for f, i, l in hit:
    print('    %s:%d %s' % (f, i, l))

print('\n== 二、产生连续性的项所在的语句 ==')
PROD = re.compile(r'\bof_atlas\b|\bisCohomContinuous\b|\bof_isRelAffine\b')
for f, s in sorted(text.items()):
    ls = s.split('\n')
    for i, l in enumerate(ls, 1):
        if PROD.search(l) and not DECL.match(l) and not l.lstrip().startswith(('/-', '--')):
            j = i
            while j > 1 and not re.match(r'\s*(have|let|obtain|haveI|letI|suffices|set|refine|exact|lemma|theorem|rw|simp|use|·)\b', ls[j - 1]):
                j -= 1
            print('  %-58s 所在语句从第 %d 行起：%s' % ('%s:%d' % (f.replace(PRE + '/Lib/', ''), i), j, ls[j - 1].strip()[:80]))

print('\n== 三、导入 ContinuityAtlas 的模块 ==')
IMP = re.compile(r'^\s*(?:public\s+)?(?:meta\s+)?import\s+(?:all\s+)?(\S+)', re.M)
mod = {f[:-5].replace('/', '.'): f for f in text}
rev = defaultdict(set)
for m, f in mod.items():
    for x in IMP.findall(text[f]):
        if x in mod:
            rev[x].add(m)
CA = PRE.replace('/', '.') + '.Lib.Cohomology.Etale.ContinuityAtlas'
AT = PRE.replace('/', '.') + '.Lib.Cohomology.Etale.AcyclicTests'
for name, r in (('ContinuityAtlas', CA), ('AcyclicTests', AT)):
    seen, todo = set(), [r]
    while todo:
        for y in rev[todo.pop()]:
            if y not in seen:
                seen.add(y)
                todo.append(y)
    top = defaultdict(int)
    for m in seen:
        top[m[len(PRE) + 1:].split('.')[0] or 'GRH'] += 1
    print('  %s：直接导入 %d 个，连同间接 %d 个，按子目录 %s' % (name, len(rev[r]), len(seen), dict(sorted(top.items()))))
    if name == 'ContinuityAtlas':
        for m in sorted(rev[r]):
            print('    直接：%s' % m.replace(PRE.replace('/', '.') + '.', ''))
