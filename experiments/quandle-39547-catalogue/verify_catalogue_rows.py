"""Cross-check retained tables by explicitly listing their small catalogue groups."""

from collections import Counter
from itertools import chain
from pathlib import Path
import io
import json
import re
import zipfile

from probe import ARCHIVE, COUNTS


def inner_lists(lines, name):
    for line in lines:
        if line.startswith(name):
            first = line.split(":=", 1)[1]
            break
    else:
        raise ValueError(f"Missing assignment {name}")
    depth = 0
    pieces = []
    for line in chain((first,), lines):
        line = line.strip().removesuffix("\\")
        start = 0
        for mark in re.finditer(r"[\[\]]", line):
            if depth == 2:
                pieces.append(line[start:mark.start()])
            if mark[0] == "[":
                depth += 1
                assert depth <= 2
            else:
                depth -= 1
                if depth == 1:
                    yield "".join(pieces)
                    pieces.clear()
                if depth == 0:
                    assert line[mark.end():].strip() == ";"
                    return
            start = mark.end()
        if depth == 2:
            pieces.append(line[start:])
    raise ValueError(f"Incomplete assignment {name}")


def product(p, q):
    return tuple(q[x] for x in p)


def inverse(p):
    return tuple(p.index(x) for x in range(len(p)))


def closure(generators, identity):
    elements = [identity]
    seen = {identity}
    for p in elements:
        for q in generators:
            result = product(p, q)
            if result not in seen:
                seen.add(result)
                elements.append(result)
    return elements


def permutations(definition, identity):
    for generator in definition.split("),"):
        result = list(identity)
        for cycle in generator.replace("(", " ").split(")"):
            cycle = cycle.strip()
            if not cycle:
                continue
            points = [int(x) - 1 for x in cycle.split(",")]
            for x, y in zip(points, points[1:] + points[:1]):
                result[x] = y
        yield tuple(result)


def folder(group, identity):
    remaining = set(identity)
    choices = []
    while remaining:
        base = min(remaining)
        transport = {g[base]: g for g in group}
        stab = [g for g in group if g[base] == base]
        central = sorted(p for p in stab if all(product(p, q) == product(q, p) for q in stab))
        choices.append((transport, central))
        remaining.difference_update(transport)
    return choices


def table_from_folder(choices, index, identity):
    index -= 1
    rows = [None] * len(identity)
    for transport, central in reversed(choices):
        index, slot = divmod(index, len(central))
        for x, g in transport.items():
            rows[x] = product(product(inverse(g), central[slot]), g)
    assert index == 0
    return rows


def verify(archive, order):
    records = {}
    for line in Path(f"order-{order}.txt").read_text().splitlines():
        if line.startswith("witness "):
            _, index, table = line.split()
            records[int(index)] = table
    identity = tuple(range(order))
    largest_group = 0
    verified_groups = 0
    matched = 0
    next_index = 1
    with archive.open(f"quandles_of_order_{order}.txt") as member:
        lines = iter(io.TextIOWrapper(member, encoding="ascii"))
        definitions = list(inner_lists(lines, f"LRQ.quandle_groups[{order}]"))
        for definition, ids in zip(definitions, inner_lists(lines, f"LRQ.quandle_ids[{order}]"), strict=True):
            slots = ids.count(",") + 1 if ids.strip() else 0
            stop = next_index + slots
            selected = {index: value for index, value in records.items() if next_index <= index < stop}
            if selected:
                group = closure(list(permutations(definition, identity)), identity)
                choices = folder(group, identity)
                largest_group = max(largest_group, len(group))
                verified_groups += 1
                id_number = 0
                for offset, digits in enumerate(ids.split(",")):
                    digits = digits.strip()
                    if offset % 100 == 0:
                        id_number = int(digits)
                    else:
                        id_number += int(digits) if digits else 1
                    index = next_index + offset
                    if index in selected:
                        rows = table_from_folder(choices, id_number, identity)
                        assert selected[index] == "".join(f"{x:x}" for row in rows for x in row)
                        assert set(closure(list(dict.fromkeys(rows)), identity)) == set(group)
                        matched += 1
            next_index = stop
    assert matched == len(records) and next_index - 1 == COUNTS[order][1]
    return {"order": order, "matched_catalogue_tables": matched,
            "explicit_groups": verified_groups, "largest_group": largest_group}


if __name__ == "__main__":
    with zipfile.ZipFile(ARCHIVE) as archive:
        for order in COUNTS:
            print(json.dumps(verify(archive, order)), flush=True)
