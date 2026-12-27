"""ineq.py 的反向对照：故意去掉一条规则，看例外（没有高出两级的地方）出现在哪几处、哪些级。只用标准库。

  去掉“极限级处取积再加二”：例外应只在极限级，出现在热点 2、3。
  去掉“指标要加一”（幂与积的代价）：例外应只在其余的级，三处都有。
  假设一切族都有共同上界：例外应只在极限级，三处都有。这正是改写之后能放行的情形。
  规则不动：没有例外。
"""
import contextlib
import importlib
import io

import levels

CASES = [
    ('规则不动', lambda m: None, (0, set(), set())),
    ('去掉“极限级处取积再加二”', lambda m: setattr(m, 'sharp', lambda e: e), (1, {'2', '3'}, set())),
    ('去掉“指标要加一”', lambda m: setattr(m, 'succ', lambda e: e), (1, set(), {'1', '2', '3'})),
    ('假设一切族都有共同上界', lambda m: setattr(m, 'sup', lambda e, *names: e), (1, {'1', '2', '3'}, set())),
]


def run(patch):
    importlib.reload(levels)
    patch(levels)
    import ineq
    importlib.reload(ineq)
    with contextlib.redirect_stdout(io.StringIO()):
        code = ineq.main()
    at_limit = [b for b in ineq.bad if levels.limit(b[2])]
    elsewhere = [b for b in ineq.bad if not levels.limit(b[2])]
    return code, at_limit, elsewhere


def main():
    wrong = 0
    for name, patch, expected in CASES:
        code, at_limit, elsewhere = run(patch)
        got = (code, {b[0] for b in at_limit}, {b[0] for b in elsewhere})
        ok = got == expected
        wrong += not ok
        spots = lambda xs: '、'.join(sorted({b[0] for b in xs})) or '无'
        print('%-4s %s：极限级的例外 %d 个（热点 %s），其余级的例外 %d 个（热点 %s）' % (
            'ok' if ok else 'BAD', name, len(at_limit), spots(at_limit), len(elsewhere), spots(elsewhere)))
    print('\nRESULT: ' + ('FAILED' if wrong else 'as stated'))
    return 1 if wrong else 0


if __name__ == '__main__':
    raise SystemExit(main())
