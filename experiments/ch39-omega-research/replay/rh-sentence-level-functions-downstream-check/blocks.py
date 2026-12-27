"""把固定提交里 D5/S3/Zeros/GRH/ 的每个声明切成“陈述”与“证明”两段，再看两段各提到哪些名字。
只读源码的副本；只用标准库；结果写到标准输出。
用法：python3 -B blocks.py <副本的目录>。副本是固定提交 5b9c2464e7a1cfcb9c92fb569ba213d67bc074ff 的 D5/S3/Zeros/GRH 与 D5/S3/Zeros/GRH.lean，
取法：在上游仓库里 git archive <提交> D5/S3/Zeros/GRH D5/S3/Zeros/GRH.lean | tar -x -C <副本的目录>。不给参数时读本目录下的 src/。
目的：不靠人工筛 grep 的输出，独立核对说明第 3 节的调用点与第 4 节的清单。

切法：声明从行首的关键字开始，到下一个行首关键字为止；注释先去掉；陈述到第一个括号深度为 0 的 := 或行首的 | 为止。
这是文本处理，不是 Lean 的解析；宏与策略补出来的引用看不见。
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'src'), 'D5', 'S3', 'Zeros')

KW = re.compile(
    r'^(?:@\[[^\]]*\]\s*)*(?:(?:protected|private|noncomputable|unsafe|partial|local|scoped)\s+)*'
    r'(lemma|theorem|def|abbrev|instance|structure|class|inductive|example|variable|attribute|notation|macro|macro_rules|syntax|elab|infix[lr]?|'
    r'prefix|postfix|open|namespace|section|end|alias|export|axiom|opaque|set_option|include|omit|universe|import|deriving|initialize|'
    r'simproc|elab_rules|run_cmd|mutual|noncomputable section|public|#\w+)\b')
DECL = {'lemma', 'theorem', 'def', 'abbrev', 'instance', 'structure', 'class', 'inductive', 'example', 'axiom', 'opaque', 'alias'}


def strip_comments(s):
    """去掉块注释与行注释，保留换行，行号不变。"""
    out, i, n = [], 0, len(s)
    while i < n:
        if s.startswith('/-', i):
            d, j = 1, i + 2
            while j < n and d:
                if s.startswith('/-', j):
                    d, j = d + 1, j + 2
                elif s.startswith('-/', j):
                    d, j = d - 1, j + 2
                else:
                    if s[j] == '\n':
                        out.append('\n')
                    j += 1
            i = j
        elif s.startswith('--', i):
            while i < n and s[i] != '\n':
                i += 1
        elif s[i] == '"':
            j = i + 1
            while j < n and s[j] != '"':
                j += 2 if s[j] == '\\' else 1
            out.append('""' + '\n' * s.count('\n', i, j))
            i = j + 1
        else:
            out.append(s[i])
            i += 1
    return ''.join(out)


OPEN, CLOSE = '([{⟨⟪⟦', ')]}⟩⟫⟧'


def split_block(text):
    """陈述与证明的分界。"""
    d = 0
    for i, ch in enumerate(text):
        if ch in OPEN:
            d += 1
        elif ch in CLOSE:
            d -= 1
        elif d == 0 and text.startswith(':=', i):
            return i
        elif d == 0 and ch == '|' and re.search(r'\n\s*$', text[:i]):
            return i
    return len(text)


def files():
    for base, _dirs, names in os.walk(ROOT):
        for f in sorted(names):
            if f.endswith('.lean'):
                yield os.path.join(base, f)


def blocks():
    for path in files():
        with open(path, encoding='utf-8') as fh:
            src = strip_comments(fh.read())
        lines = src.split('\n')
        starts = [(i, KW.match(x).group(1)) for i, x in enumerate(lines) if KW.match(x)]
        for k, (i, kw) in enumerate(starts):
            j = starts[k + 1][0] if k + 1 < len(starts) else len(lines)
            yield os.path.relpath(path, ROOT), i + 1, kw, '\n'.join(lines[i:j])


def name_of(kw, text):
    m = re.search(r'\b%s\s+(\S+)' % kw, text)
    return m.group(1) if m else '?'


def hits(pat, text, line0):
    return [line0 + text.count('\n', 0, m.start()) for m in re.finditer(pat, text)]


def main():
    allb = list(blocks())
    print('文件 %d，切出的块 %d，其中声明 %d' % (len(set(b[0] for b in allb)), len(allb), sum(b[2] in DECL for b in allb)))
    groups = [
        ('连续性这个词（不分大小写）', r'(?i)cohomcontinuous'),
        ('展开的形状 ContinuousUpTo', r'\bContinuousUpTo\b'),
        ('IsLimit 作类型用', r'\bIsLimit\b'),
        ('IsRelAffine 或 relativelyRepresentable', r'\bIsRelAffine\b|relativelyRepresentable'),
        ('of_isRelAffine（U1）', r'\bof_isRelAffine\b'),
        ('isFilteredColimit_antitoneFamily（U2）', r'\bisFilteredColimit_antitoneFamily\b'),
        ('isFilteredColimit_adjoin（U3）', r'\bisFilteredColimit_adjoin\b'),
        ('isCohomEquiv_of_connected（U4）', r'\bisCohomEquiv_of_connected\b'),
        ('of_atlas', r'\bof_atlas\b'),
        ('isCohomContinuous（PF 94）', r'\bisCohomContinuous\b'),
        ('hasCohomDenseImage_of_lifts', r'\bhasCohomDenseImage_of_lifts\b'),
        ('of_affine_cover', r'\bof_affine_cover\b'),
        ('isRelAffine_ 开头的四条与 isRelAffine_pointMap', r'\bisRelAffine_\w+'),
        ('of_diag（库）', r'\.of_diag\b'),
        ('uliftCoyoneda 的 map（库）', r'\.map uliftCoyoneda\b'),
        ('isPullback、snd、fst 作访问函数', r'\)\.isPullback\b|\)\.snd\b|\)\.fst\b|\)\.pullback\b'),
        ('liftFunctorCompIso', r'\bliftFunctorCompIso\b'),
    ]
    for title, pat in groups:
        print('\n== %s ==' % title)
        for path, line, kw, text in allb:
            cut = split_block(text) if kw in DECL else len(text)
            st, pf = hits(pat, text[:cut], line), hits(pat, text[cut:], line + text.count('\n', 0, cut))
            if st or pf:
                nm = name_of(kw, text) if kw in DECL else ''
                print('  %-70s %s %s' % ('%s:%d' % (path.replace('GRH/', ''), line), kw, nm))
                if st:
                    print('        陈述里：行 %s' % '、'.join(map(str, sorted(set(st)))))
                if pf:
                    print('        证明里：行 %s' % '、'.join(map(str, sorted(set(pf)))))


if __name__ == '__main__':
    sys.exit(main())
