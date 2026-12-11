"""Replay the two historical search implementations against the packaged command."""
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
import tempfile

c_source, oracle, candidate = map(lambda s: Path(s).resolve(), sys.argv[1:4])
assert sha256(c_source.read_bytes()).hexdigest() == "cacb14e7d389939ccabf07b5aaea433d377206552ce9ac228fd1bf539dfdba05"
assert sha256(oracle.read_bytes()).hexdigest() == "d85d74ca51465f616c35002d29197badd9cab52692f0e6880e5d03bf624235b4"
ladder = [(2, 8), (6, 48), (14, 224), (30, 960), (75, 1215)]


def invoke(binary, args):
    result = subprocess.run(["erdos850", *map(str, args)], executable=binary, capture_output=True)
    err = result.stderr.decode()
    if result.returncode == 0 and "--help" not in args:
        peak = re.search(r" peak_rss_kb=([1-9][0-9]*)\n\Z", err)
        assert peak, (args, err)
        print(binary.name, args, err.rstrip().splitlines()[-1], flush=True)
        err = err[:peak.start()]
    return result.returncode, result.stdout, err


def compare(args, code):
    old = invoke(original, args)
    new = invoke(candidate, args)
    assert old == new and old[0] == code, (args, old, new)
    return new


def search(limit, steps, start=2):
    args = ["--steps", steps, "--from", start, "--limit", limit]
    _, output, err = compare(args, 0)
    pairs = [tuple(map(int, line.split())) for line in output.splitlines()]
    assert len(set(pairs)) == len(pairs) and all(1 < x < y <= limit and y >= start for x, y in pairs)
    assert err == f"ladder k=2 limit=2000: ok (5 pairs)\nreached={limit} steps={steps} pairs={len(pairs)}"
    return pairs


with tempfile.TemporaryDirectory() as temp:
    original = Path(temp) / "archived"
    subprocess.run(["cc", "-O3", "-std=c11", c_source, "-o", original], check=True)
    refusals = [[], ["--x"], ["--limit"], ["--limit", "-1"], ["--steps", "xx"], ["--limit", "18446744073709551616"],
                ["--limit", 7, "--steps", 0], ["--limit", 7, "--steps", 65], ["--limit", 4294967294],
                ["--limit", 10**12], ["--limit", 1, "--from", 1], ["--limit", 1, "--from", 4294967296]]
    for args in refusals:
        compare(args, 2)
    compare(["--help"], 0)
    compare(["--limit", "12", "--limit", " +2000", "--steps", 2], 0)
    for limit, steps in [(40, 1), (2000, 2), (200000, 3), (250, 64)]:
        pairs = search(limit, steps)
        grouped = subprocess.run([sys.executable, oracle, "--steps", str(steps), "--limit", str(limit)],
                                 check=True, capture_output=True)
        independent = [tuple(map(int, line.split())) for line in grouped.stdout.splitlines()]
        assert sorted(pairs) == independent
        if steps == 2:
            assert pairs == ladder
        if steps == 3:
            assert pairs == []
    assert search(1214, 2) + search(2000, 2, 1215) == ladder
    assert search(1049000, 3) == search(1048577, 3) + search(1049000, 3, 1048578)
    assert search(4294967293, 3, 4294967250) == []
    search(4294967295, 1, 4294967295)
    assert search(1, 64, 2) == []
    assert search(0, 2, 100) == []
    if sys.argv[4:] == ["--frontier"]:
        assert search(4294967293, 3) == []
        print("Full historical 32-bit frontier reproduced", flush=True)
    print("Archived command, five-pair ladder, grouping oracle, range partitions and 12 refusals agree.")
