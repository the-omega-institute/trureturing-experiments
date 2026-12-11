from types import FunctionType, SimpleNamespace


def bound(fn, **bindings):
    return FunctionType(fn.__code__, bindings)


def remaining_ns(limits, clock):
    fn = bound(Limits.remaining_ns, time=SimpleNamespace(time=clock), cpu=SimpleNamespace(PILOT_CAP_NS=600_000_000_000))
    return fn(limits)


def reason(limits, clock, disk_usage):
    fn = bound(Limits.reason, time=SimpleNamespace(time=clock), cpu=SimpleNamespace(PILOT_CAP_NS=600_000_000_000), shutil=SimpleNamespace(disk_usage=disk_usage), LOW_FREE=2*1024**3)
    return fn(limits)
