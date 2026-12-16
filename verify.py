"""Verify the archived finite proofs. By default regenerate all records too."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import comb
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

ROOT = Path(__file__).resolve().parent
C = ROOT / "classical"
Q = ROOT / "quantum"
C_DATA = "frames.txt cover.txt rows.txt edges.txt counts.csv".split()
Q_DATA = ("reps.txt maps.txt rows.txt prefix.txt q6.txt assignments.txt q7.txt "
          "edges.txt triangles.txt").split()


def require(ok, why):
    if not ok:
        raise ValueError(why)


def integrity():
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text("ascii").splitlines():
        digest, name = line.split("  ")
        path = ROOT / name
        require(path.resolve().is_relative_to(ROOT) and name not in seen, name)
        require(sha256(path.read_bytes()).hexdigest() == digest, name)
        seen.add(name)
    files = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*")
             if p.is_file() and ".git" not in p.relative_to(ROOT).parts
             and "__pycache__" not in p.parts and p.name != ".DS_Store"}
    files -= {"SHA256SUMS", "AGENTS.md"}
    require(files == seen, sorted(files ^ seen))


def run(args, cwd, stdout=None):
    print("+", *(str(a) for a in args), flush=True)
    subprocess.run(args, check=True, cwd=cwd, stdout=stdout)


def build(src, work, names):
    work.mkdir()
    for name in names:
        run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-UNDEBUG",
             "-Wall", "-Wextra", "-pthread", src / (name + ".cpp"),
             "-o", work / name], work)


def compare(src, dst, names):
    for name in names:
        require((src / name).read_bytes() == (dst / name).read_bytes(),
                f"record mismatch in {name}")


def records(path):
    with path.open(encoding="ascii") as stream:
        for line in stream:
            yield tuple(map(int, line.split()))


def shared_levels():
    """Compare cardinalities. Frame IDs and matrix encodings are local."""
    def counts(path):
        with path.open(encoding="ascii") as stream:
            return Counter(int(line.split()[0]) for line in stream)
    frames = counts(C / "data/frames.txt")
    maps = counts(C / "data/cover.txt")
    qframes, qmaps = counts(Q / "reps.txt"), counts(Q / "maps.txt")
    shared = set(range(4, 10))
    require(set(qframes) == set(qmaps) == shared, "quantum levels")
    require(set(frames) == set(range(3, 16)) and set(maps) == set(range(4, 16)),
            "classical levels")
    for n in sorted(shared):
        require((frames[n], maps[n]) == (qframes[n], qmaps[n]), f"spread counts at {n}")
    print("Shared levels (sites, maps, frames)", [(n, maps[n], frames[n]) for n in sorted(shared)])


def negative_controls(tmp, classical, quantum, regenerate):
    """Exercise both map readers after the unmodified records passed."""
    def reject(command, cwd, message):
        result = subprocess.run(command, cwd=cwd, capture_output=True, text=True)
        require(result.returncode > 0 and message in result.stderr,
                f"expected rejection from {command[0]} for {message}")

    for src, names, target, cmd in (
        (C / "data", C_DATA, "cover.txt", [classical / "check", "."]),
        (Q, Q_DATA, "maps.txt", [quantum / "check_lifts", "1", "9"]),
    ):
        bad = tmp / ("missing-" + target)
        bad.mkdir()
        for name in names:
            if name != target:
                shutil.copyfile(src / name, bad / name)
        with (src / target).open("rb") as source, (bad / target).open("wb") as dest:
            require(source.readline(), "empty map file")
            shutil.copyfileobj(source, dest)
        reject(cmd, bad, "Missing or out-of-order extension")
        print("Rejected omission in", target)

    for limit in ("3", "10"):
        reject([quantum / "check_lifts", "1", limit], tmp, "site limit")
        if regenerate:
            reject([quantum / "spreads", limit], tmp, "site limit")
    print("Rejected out-of-range site limits")


def graph_totals():
    edges = defaultdict(set)
    for g, i, a, b in records(C / "data/edges.txt"):
        require(a < b and (a, b) not in edges[g, i], "edge order")
        edges[g, i].add((a, b))
    keys = [(m-2, i) for m, i, *_ in records(C / "data/frames.txt") if m >= 10]
    rows = Counter((g, i) for g, i, *_ in records(C / "data/rows.txt"))
    totals = defaultdict(Counter)
    with (C / "data/counts.csv").open(encoding="ascii") as f:
        require(next(f).strip() == "g,id,rows,edges,triangles", "counts header")
        for key, line in zip(keys, f, strict=True):
            g, i, n, e, t = map(int, line.split(","))
            E = edges[key]
            tri = [(a,b,d) for a,b in E for c,d in E if b == c and (a,d) in E]
            covered = {p for triple in tri for p in combinations(triple, 2)}
            require((g,i) == key and (n,e,t) == (rows[key],len(E),len(tri)),
                    f"graph mismatch {key}")
            totals[g].update(frames=1, empty=int(not n), vertices=n, edges=e,
                             triangles=t, outside=len(E-covered))
    require(set(rows) | set(edges) <= set(keys), "unknown frame")
    for g in sorted(totals):
        print(f"g={g}", dict(totals[g]))
    require((totals[8]["edges"],totals[8]["triangles"],totals[8]["outside"],
             totals[9]["edges"]) == (175,175,70,60), "C8 or C9")


def quantum_totals():
    reps = [(m-2,i) for m,i,*_ in records(Q / "reps.txt") if m in (8,9)]
    sizes = Counter((g,i) for g,i,*_ in records(Q / "rows.txt"))
    for key,(g,i,*seq) in zip(reps,records(Q / "prefix.txt"),strict=True):
        require((g,i) == key and len(seq) == g-1 and seq[-1] == sizes[key],
                f"prefix mismatch {key}")
    require(set(sizes) <= set(reps), "unknown lift")
    hist, valid, nullities = Counter(), Counter(), Counter()
    stacks = ((i,j) for g,i in reps if g == 6 for j in range(sizes[g,i]))
    for key, (i,j,d,h) in zip(stacks, records(Q/"q6.txt"), strict=True):
        require((i,j) == key and 0 <= d <= 36 and 0 <= h <= 2**d, "Q6 stack")
        nullities[d] += 1
        if h:
            valid[key] = h
    kernels = sum(2**d * n for d,n in nullities.items())
    print("Q6 nullities", sorted(nullities.items()), "vectors", kernels,
          "stacks with valid forms", len(valid))
    require((sum(nullities.values()),kernels,len(valid)) == (80931,611306,1338),
            "Q6 stack totals")
    hits = Counter()
    for i,j,u,n,*xs in records(Q / "assignments.txt"):
        require(n == len(xs) == len(set(xs)) and all(0 < x < 2**24 for x in xs),
                f"Q6 survivor list {i} {j}")
        hits[i,j] += 1
        hist[n] += 1
    require(hits == valid, "Q6 assignments")
    print("Q6 distribution", sorted(hist.items()), "maximum", max(hist))
    require(hist == {0:3397,2:8,3:8} and max(hist) < 2**4-1, "Q6")
    pairs = sum(comb(sizes[g,i],2) for g,i in reps if g == 7)
    edges = sum(1 for _ in records(Q/"edges.txt"))
    print("Q7 pairs and edges", pairs, edges)
    require((pairs,edges) == (177378712,1190), "Q7 pair totals")
    ranks = Counter()
    for tri, cert in zip(records(Q / "triangles.txt"),records(ROOT / "ranks.txt"),
                         strict=True):
        require(tri == (*cert[:4],0) and len(set(cert[4:])) == len(cert)-4,
                "rank witness")
        ranks[len(cert)-4] += 1
    print("Q7 ranks", dict(ranks))
    require(ranks == {42:580}, "Q7")


def comparison():
    """Check the orbit counts and the length-15 Schur example."""
    from check import K, M, power

    for q, r in ((2, 4), (4, 2)):
        orbits = {frozenset(power(x, q**j) for j in range(r)) for x in K}
        full = [o for o in orbits if len(o) == r]
        require(set().union(*full) == {x for x in K if power(x, 4) != x},
                "full-degree elements")
        require(len(full) * r == 12, "orbit count")
        print("Ground field order", q, "full-degree orbits", len(full))

    def trace(x):
        return x ^ power(x, 4)

    def binary_rank(words):
        pivots = {}
        for word in words:
            row = sum(x << (4*i) for i, x in enumerate(word))
            while row:
                col = row.bit_length() - 1
                if col not in pivots:
                    pivots[col] = row
                    break
                row ^= pivots[col]
        return len(pivots)

    def square_ranks(rows):
        require(binary_rank(rows) == 16, "binary code dimension")
        products = [[M[x][y] for x, y in zip(u, v, strict=True)]
                    for i, u in enumerate(rows) for v in rows[i:]]
        return binary_rank(products), binary_rank(w[1:] for w in products)

    rows = [[M[b][power(x, j)] for x in range(1, 16)]
            for j in range(4) for b in (1, 2, 4, 8)]
    before = square_ranks(rows)
    require(before == (28, 28), "RS square and puncture")
    subfield = {x for x in K if power(x, 4) == x}
    require(len(subfield) == 4 and {trace(x) for x in K} == subfield,
            "relative trace image")
    for c in sorted(subfield - {0, 1}):
        L = [x ^ M[c][trace(x)] for x in K]
        require(L[1] == 1 and all(L[L[x]] == x for x in K), "involution")
        for x in K:
            for y in K:
                require(L[x ^ y] == L[x] ^ L[y], "additivity")
                require(M[L[x]][L[y]] ^ L[M[x][y]] == M[trace(x)][trace(y)],
                        "product identity")
        after = square_ranks([[L[w[0]], *w[1:]] for w in rows])
        require(after == (30, 28), "transformed square and puncture")
        print("Schur square and puncture, c =", c, before, "->", after)


def spectrum():
    import check
    check.arithmetic()
    check.local_checks()
    check.check_endpoints()
    check.sextic()
    params = []
    thresholds = []
    paper = (ROOT / "paper.tex").read_text(encoding="utf-8")
    for g, rows, _, _ in check.witnesses():
        require(g == len(thresholds)+1, "endpoint order")
        thresholds.append(len(rows))
        t = len(rows)
        require(f"\n{g} & $({g+t},{g-t},{t+1})$ &" in paper, f"endpoint triple for g={g}")
        for t in range(2,len(rows)+1):
            params.append((g+t,g-t,t+1,g,t))
    states = sorted(n for n,k,*_ in params if not k)
    pairs = {(n,k) for n,k,*_ in params}
    require(len(params) == len(pairs) == 36 and states == [4,6,10], "spectrum")
    table = "n,k,d,g,t\n" + "".join(",".join(map(str,p))+"\n" for p in sorted(params))
    require((ROOT/"spectrum.csv").read_bytes() == table.encode("ascii"), "table")
    print("Endpoint dimensions for g=1 through 15", thresholds)
    print("Distance at least three:", len(pairs), "pairs, self-dual lengths", states)


def verify(tmp, regenerate):
    classical, quantum = tmp/"classical", tmp/"quantum"
    build(C, classical, ["check"] + (["spreads","lift"] if regenerate else []))
    if regenerate:
        run([classical/"spreads","15",classical], classical)
        run([classical/"lift",classical,"13","0"], classical)
        compare(C/"data", classical, C_DATA)
    run([classical/"check", C/"data"], classical)
    graph_totals()
    with (classical/"cores.csv").open("wb") as f:
        run([sys.executable, "-I", "-B", C/"cores.py"], classical, stdout=f)
    compare(C,classical,["cores.csv"])

    build(Q, quantum, ["check_lifts","check_cases"] +
          (["spreads","rows","cases"] if regenerate else []))
    if regenerate:
        run([quantum/"spreads","9"], quantum)
        run([quantum/"rows","1"], quantum)
        run([quantum/"cases"], quantum)
        compare(Q, quantum, Q_DATA)
    else:
        for name in Q_DATA:
            shutil.copyfile(Q/name, quantum/name)
    run([quantum/"check_lifts","1","9"], quantum)
    run([quantum/"check_cases","1"], quantum)
    py = [sys.executable, "-I", "-B"]
    run([*py,Q/"summary.py"], quantum)
    compare(Q,quantum,["by_rep.csv"])
    with (quantum/"ranks.txt").open("wb") as f:
        run([*py,ROOT/"scripts/ranks.py"], quantum, stdout=f)
    compare(ROOT,quantum,["ranks.txt"])
    quantum_totals()
    shared_levels()
    negative_controls(tmp, classical, quantum, regenerate)
    with (classical/"c7.csv").open("wb") as f:
        run([*py, C/"rigidity.py"], classical, stdout=f)
    compare(C, classical, ["c7.csv"])
    seven = tmp/"seven"
    build(ROOT/"scripts", seven, ["seven_check"])
    if regenerate:
        with (seven/"seven.csv").open("wb") as f:
            run([*py,ROOT/"scripts/seven.py"], seven, stdout=f)
        compare(ROOT,seven,["seven.csv"])
    run([seven/"seven_check",Q/"reps.txt",ROOT/"seven.csv"], seven)
    comparison()
    spectrum()
    run([*py,ROOT/"boolean_check.py"], tmp)
    with (tmp/"spectrum.csv").open("wb") as f:
        run([*py,ROOT/"scripts/spectrum.py"], tmp, stdout=f)
    compare(ROOT,tmp,["spectrum.csv"])


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--check", action="store_true",
                      help="check archived evidence without the original spread and row generators")
    opts = args.parse_args()
    require(sys.version_info >= (3,10) and __debug__, "Use Python 3.10+ without -O")
    sys.dont_write_bytecode = True
    start = monotonic()
    integrity()
    with TemporaryDirectory() as scratch:
        os.environ["TMPDIR"] = scratch
        verify(Path(scratch).resolve(), not opts.check)
        run([sys.executable, "-B", ROOT/"boundary/compute.py"],ROOT)
    integrity()
    print("Verified", "archived records" if opts.check else "regeneration and records",
          f"in {monotonic()-start:.1f} seconds")
