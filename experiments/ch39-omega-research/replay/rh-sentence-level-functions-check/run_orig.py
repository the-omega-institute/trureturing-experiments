"""把两个归档目录里的程序放在改过的检查器上运行。
用法：python3 -B run_orig.py <程序> [参数]     例：python3 -B run_orig.py tests.py no-sup
程序本身一字不改；terms、checker 两个模块取本目录改过的，其余（连同 lib.py）取归档目录的。
只有一处要翻译：改坏的规则 no-sup（取上界时不跳到 w）在原检查器里留下 phi{..}；改过的检查器里
有限层数式多半是层函数，照抄会让约束变元漏到外面，所以这里把它写回 phi，意思不变。
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DIRS = [os.path.normpath(os.path.join(HERE, '..', d)) for d in ('rh-sentence-lean-fragment-criterion-check', 'rh-sentence-frozen-proof-level-survey-check')]
sys.path[:0] = [HERE] + DIRS
sys.argv = sys.argv[1:]

import terms           # noqa: E402
import checker         # noqa: E402,F401
import lib             # noqa: E402,F401
import broken          # noqa: E402

assert os.path.dirname(os.path.abspath(terms.__file__)) == HERE and os.path.dirname(os.path.abspath(checker.__file__)) == HERE

broken.RULES['no-sup'] = (broken.RULES['no-sup'][0], lambda: broken.both(
    'r_sup', lambda e, names: terms.r_phi(terms.r_fv(e)) if e[0] == 'lv' and terms.r_fv(e) & set(names) else e))
PROG = [os.path.join(d, sys.argv[0]) for d in DIRS if os.path.isfile(os.path.join(d, sys.argv[0]))][0]
runpy.run_path(PROG, run_name='__main__')
