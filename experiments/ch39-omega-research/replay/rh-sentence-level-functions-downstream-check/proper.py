"""列出陈述里提到 IsProperOver 的声明，分清它在结论里还是在假设里；再列出证明里当场造出真性的行。
借 blocks.py 的切法。只读副本，不写文件。用法：python3 -B proper.py <副本的目录>。结论 = 括号深度为 0 的第一个冒号之后（结构体不算）。"""
import importlib.util
import os
import re
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'blocks.py')
spec = importlib.util.spec_from_file_location('blocks', p)
B = importlib.util.module_from_spec(spec)
spec.loader.exec_module(B)


def conclusion(st):
    d = 0
    for i, ch in enumerate(st):
        if ch in B.OPEN:
            d += 1
        elif ch in B.CLOSE:
            d -= 1
        elif ch == ':' and d == 0 and st[i:i + 2] != ':=':
            return st[i + 1:]
    return ''


print('== 陈述里提到 IsProperOver 的声明 ==')
inline = []
for path, line, kw, text in B.blocks():
    if kw not in B.DECL:
        continue
    cut = B.split_block(text)
    st, pf = text[:cut], text[cut:]
    where = '%s:%d' % (path.replace('GRH/', ''), line)
    if re.search(r'\bIsProperOver\b', st):
        c = conclusion(st)
        tag = '结构体' if kw == 'structure' else '结论' if re.match(r'\s*(∀[^,]*,\s*)*IsProperOver\b', c) else '假设' if re.search(r'\bIsProperOver\b', st[:len(st) - len(c)]) else '其他'
        print('  %-66s %-9s %-46s %s' % (where, kw, B.name_of(kw, text), tag))
    for m in re.finditer(r'IsProperOver\b', pf):
        inline.append('  %s 的证明，第 %d 行：%s' % (where, line + text.count('\n', 0, cut + m.start()), text.split('\n')[text.count('\n', 0, cut + m.start())].strip()[:110]))
print('\n== 证明里写着 IsProperOver 的行 ==')
print('\n'.join(inline))
