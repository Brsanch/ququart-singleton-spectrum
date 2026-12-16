"""Recompute both clique partitions and every rejected minor in Lemma 4.4."""
from collections import Counter, defaultdict
from copy import deepcopy
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
import runpy

from minors import certificate, verify

HERE = Path(__file__).resolve().parent
I = 0x8421


def need(condition, reason):
    if not condition:
        raise ValueError(reason)


def numbers(source):
    with source.open() as stream:
        for line in stream:
            yield tuple(map(int, line.split()))


def unique(items, label):
    seen = set()
    for value in items:
        need(value not in seen, "duplicate " + label)
        seen.add(value)
    return seen


def rows(work, g):
    slopes = []
    for size, f, *rest in numbers(work / "quantum/reps.txt"):
        if size == g + 2:
            need(f == len(slopes) and len(rest) == g-1, "slope index or width")
            slopes.append((I, *rest))
    vertices = [[] for _ in slopes]
    for width, f, *rest in numbers(work / "quantum/rows.txt"):
        if width == g:
            need(0 <= f < len(slopes) and len(rest) == g-1, "vertex index or width")
            vertices[f].append((I, *rest))
    need((len(slopes), sum(map(len, vertices))) ==
         {7: (5663, 48648), 6: (9372, 80931)}[g], "input sizes")
    for f, local in enumerate(vertices):
        need(len(set(local)) == len(local), "repeated vertex")
        for r in [slopes[f], *local]:
            need(all(0 < b < 65536 for b in r), "block out of range")
    return slopes, vertices


def inventory(work, scratch, g, vertices):
    # Fix the largest vertex d. Choose all but d from its lower neighbors.
    # Membership of every remaining pair in the edge set is necessary and sufficient.
    source = work / "quantum/edges.txt" if g == 7 else scratch / "edges6"
    edges = unique(numbers(source), "edge")
    need(len(edges) == {7: 1190, 6: 60479}[g], "edge count")
    lower = defaultdict(list)
    for f, a, b in edges:
        need(0 <= f < len(vertices) and 0 <= a < b < len(vertices[f]), "invalid edge")
        lower[f, b].append(a)
    found = set()
    for (f, d), neighbors in lower.items():
        for small in combinations(sorted(neighbors), 9-g):
            if all((f, a, b) in edges for a, b in combinations(small, 2)):
                found.add((f, *small, d))
    if g == 7:
        stored = unique(((f, a, b, c) for f, a, b, c, _ in
                         numbers(work / "quantum/triangles.txt")), "triangle")
    else:
        stored = unique(numbers(scratch / "cliques6"), "four-clique")
    need(found == stored and len(found) == {7: 580, 6: 1752}[g], "clique coverage")
    return found


def decisions(work, g, keys, arrays):
    if g == 7:
        # Use the actual archived filter only for comparison with independent decisions.
        lifted = runpy.run_path(str(HERE.parent / "reduce.py"))["lifted"]
        archive = [(key, array) for key, array in lifted(work) if len(key) == 4]
        need(unique((key for key, _ in archive), "lift") == keys, "lift coverage")
        for key, array in archive:
            if array is not None:
                need(array == arrays[key], "lift mismatch")
        return {key for key, array in archive if array is not None}
    passed = set()
    for rec in numbers(HERE / "cases.tsv"):
        key = rec[:5]
        need(key in keys and key not in passed, "invalid balanced key")
        need(tuple(b for r in arrays[key] for b in r) == rec[5:], "balanced blocks differ")
        passed.add(key)
    return passed


def inputs(work, scratch, g):
    slopes, vertices = rows(work, g)
    keys = inventory(work, scratch, g, vertices)
    arrays = {key: ((I,)*g, slopes[key[0]], *(vertices[key[0]][j] for j in key[1:]))
              for key in sorted(keys)}
    return arrays, decisions(work, g, keys, arrays)


def negative(array, witness):
    for mutation in ("zero", "flip", "rank", "block"):
        bad = deepcopy(witness)
        if mutation == "zero":
            bad["right"] = [0] * len(bad["right"])
        elif mutation == "flip":
            bad["right"][0] ^= 1
        elif mutation == "rank":
            bad["rank"] += 1
        else:
            bad["blocks"][0][0] ^= 1
        try:
            verify(array, bad)
        except ValueError:
            continue
        raise ValueError("mutation escaped " + mutation)


def analyze(work, scratch, g):
    t = 12-g
    arrays, passed = inputs(work, scratch, g)
    inventory = []
    witnesses = []
    total = 0
    classes = Counter()
    per_frame = Counter()
    minors = comb(12, t) - 1
    for key, array in arrays.items():
        n, witness = certificate(array)
        total += n
        need((witness is None) == (key in passed), f"decision conflict {key}")
        row = {"t": t, "g": g, "frame": key[0], "vertices": list(key[1:])}
        accepted = witness is None
        per_frame[key[0], accepted] += 1
        inventory.append(dict(row, accepted=accepted))
        if accepted:
            need(n == minors, "incomplete pass")
        else:
            verify(array, witness)
            negative(array, witness)
            classes[len(witness["rows"]), witness["rank"]] += 1
            witnesses.append({**row, **witness})
    need((len(passed), len(witnesses)) == {7: (552, 28), 6: (1250, 502)}[g], "partition sizes")
    expected = ({(3, 8): 24, (4, 12): 4} if g == 7 else {(3, 8): 502})
    need(classes == expected, "first failing minor distribution")
    print(f"({t},{g}) {len(arrays)} total, {len(passed)} accepted, {len(witnesses)} rejected")
    print(f"  {total} block minors tested, {minors} per accepted array")
    print("  (block order, binary rank) frequencies", sorted(classes.items()))
    for f in sorted({key[0] for key in arrays}):
        print(f"  frame {f} pass {per_frame[f, True]} reject {per_frame[f, False]}")
    return inventory, witnesses


def record(work, scratch):
    inventory, witnesses = [], []
    for g in (7, 6):
        rows, failures = analyze(work, scratch, g)
        inventory.extend(rows)
        witnesses.extend(failures)
    for name, items in (("inventory.jsonl", inventory), ("witnesses.jsonl", witnesses)):
        path = HERE / name
        raw = "".join(json.dumps(item, separators=(",", ":")) + "\n" for item in items).encode()
        need(path.read_bytes() == raw, name + " differs")
        print(name, len(items), "SHA256", sha256(raw).hexdigest())
    print(f"All decisions agree. All {4*len(witnesses)} deliberate witness mutations rejected.")
