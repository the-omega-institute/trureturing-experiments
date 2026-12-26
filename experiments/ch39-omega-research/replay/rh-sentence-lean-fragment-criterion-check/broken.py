"""故意改坏的规则。`python3 tests.py <名字>` 先把检查器的这一处改坏，再跑全部测试，必须有测试报警。"""
import checker
import terms


def both(name, f):
    """terms 里的函数在 checker 里另有一份名字，两处同时换掉。"""
    setattr(terms, name, f)
    setattr(checker, name, f)


def wrap(name, make):
    setattr(checker.Checker, name, make(getattr(checker.Checker, name)))


def erased(orig):
    return lambda self, ctx, t, u: [] if t[0] == 'Type' == u[0] else orig(self, ctx, t, u)


RULES = {
    'no-sigma': ('无界族的和留在 w，不升到 w+1',
                 lambda: both('r_sigma', lambda e: ('phi', frozenset()) if e == ('w', 0) else e)),
    'sharp-w': ('(.)^# 只处理 w，不处理 w+1',
                lambda: both('r_sharp', lambda e: ('w', 2) if e == ('w', 0) else e)),
    'no-sharp': ('(.)^# 只把 w 升到 w+1',
                 lambda: both('r_sharp', lambda e: ('w', 1) if e == ('w', 0) else e)),
    'no-sup': ('对变元取上界时不跳到 w', lambda: both('r_sup', lambda e, names: e)),
    'free-domain': ('Pi 的定义域不加一', lambda: both('r_succ', lambda e: e)),
    'erased': ('等式检查擦掉级的标注', lambda: wrap('_conv_struct', erased)),
    'no-eq': ('不收集等式引出的级约束', lambda: wrap('need_eq', lambda orig: lambda self, pairs, why: None)),
    'big-elim': ('归纳谓词总能消去到 Type', lambda: setattr(checker.Env, 'large_elim_ok', lambda self, ind: True)),
    'no-block': ('不查 (R-I) 的前提，归纳类型可以负出现', lambda: wrap('block', lambda orig: lambda self, ctx, ind, ps: None)),
    'no-order': ('不查声明的先后', lambda: wrap('known', lambda orig: lambda self, name: None)),
    'untyped': ('归约以前不查类型', lambda: wrap('typed', lambda orig: lambda self, ctx, T: None)),
}


def apply(name):
    what, f = RULES[name]
    f()
    return what
