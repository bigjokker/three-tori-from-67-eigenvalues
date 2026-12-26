"""Rebuild the 477 triples in the dated census and prove the 67-entry bound.

Run without arguments for the full test. --ids 422 3480 selects groups
by their least ID. --json reports every placement into a family model
and a change of basis for every surviving candidate. The ten original
census files remain unmodified.
"""

import argparse
from fractions import Fraction
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product, combinations
from math import gcd, isqrt
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from indices import det, tr, times, divide
from exceptional import GRAMS, TRIPLE_886, need
from placements import basis, Phi
from hearing import ball, join, dot, spectrum

FILES = """8e0b2361c04b21dc02be2ec2ef45e44792dda02980e9ba96676e201c59876778  data/register_deltas/01_r161_base.json
14cd1892f1dac6640a31311c97e373fa1d516a557f1db8b87f9f595ae13c2adf  data/register_deltas/02_r161_centres.json
d6f341eae7cd0b4c7d67bd479f9fa3e7d533e26c63b81117d0eda29f7a3a17d8  data/register_deltas/03_r162_final.json
02b52e410cf35516ab09ea043186ea59543cde702a19046fdc6bf6c2fb781049  data/register_deltas/04_r163.json
b8d949304b0a737522af5198b2098356edd69a516ec7e4d660e54269300e085f  data/register_deltas/05_r164.json
a1afd1c91e6d5bbfc70f31d5880488c802dfe18e032e99ebe099493200e2b448  data/register_deltas/06_r165.json
add26e065e05438acee96ba94f0f0c1b6d57c5d68c8223672ccf5ca2da5a72cd  data/register_deltas/07_r166.json
9d9d630af4180c1ae3c2f6c99db6eca8cf7cc938dcaa0e0c35329ea5f3d37f70  data/register_deltas/08_r168.json
1a446800761c91dfefc3c5ba8205e12f87ba655a019bf1157f213d47e1c53be6  data/register_deltas/09_r173.json
2b8cec7974b0e07d6e148039df6c74bcdaecc6fcc3ed7ffb7b2cfeced7a882ad  data/register_deltas/10_r174.json"""


def load():
    grams = []
    adj = defaultdict(set)
    for i, line in enumerate(FILES.splitlines(), 1):
        pin, name = line.split()
        raw = (ROOT / name).read_bytes()
        need(sha256(raw).hexdigest() == pin, name)
        row = json.loads(raw)
        need(row["step"] == i and row["first_id"] == len(grams))
        for g in row["grams"]:
            grams.append(tuple(tuple(x) for x in g))
        for a, b, _ in row["edges"]:
            need(0 <= a < len(grams) and 0 <= b < len(grams) and a != b and b not in adj[a])
            adj[a].add(b)
            adj[b].add(a)
    need(len(grams) == len(adj) == 5189 and sum(map(len, adj.values())) == 6620)
    parts = sorted({tuple(sorted({i} | ns)) for i, ns in adj.items()})
    need(all(adj[i] == set(t) - {i} for t in parts for i in t))
    need(Counter(map(len, parts)) == {2: 1879, 3: 477})
    return {x[0]: (x, tuple(grams[i] for i in x)) for x in parts if len(x) == 3}


def iso(f, g):
    """Find U with U^t f U=g. Exhaust the sign-normalized column choices."""
    if det(f) != det(g):
        return None
    d = max(g[i][i] for i in range(4))
    lists = defaultdict(list)
    for q, x in ball(f, d):
        if not q:
            continue
        for sign in (-1, 1):
            v = tuple(sign * t for t in x)
            lists[q].append((v, tuple(dot(row, v) for row in f)))

    def rec(rows):
        i = len(rows)
        if i == 4:
            u = tr([v for v, w in rows])
            need(abs(det(u)) == 1 and times(tr(u), times(f, u)) == g)
            return u
        for v, w in lists[g[i][i]]:
            if i == 0 and v < (0, 0, 0, 0):
                continue
            if all(dot(h, v) == g[i][j] for j, (_, h) in enumerate(rows)):
                u = rec(rows + [(v, w)])
                if u is not None:
                    return u
        return None

    return rec([])


def graph(s, j):
    a, b, c = s
    m = (
        (2 * a, a, 2 * b, b),
        (a, 2 * a, b, 2 * b),
        (2 * b, b, 2 * c, c),
        (b, 2 * b, c, 2 * c),
    )
    u = basis(Phi[j])
    return times(tr(u), times(m, u))


def seeds(d):
    # A suggestion mechanism only. The actual certificate is congruence.
    for a in range(3, isqrt(4 * d // 3) + 1):
        for b in range(1, (a + 1) // 2):
            c, r = divmod(d + b * b, a)
            if not r and a < c and gcd(a, b, c) == 1:
                yield a, b, c


S = ((0, -1, -1, -1), (1, 0, 1, -1), (1, -1, 0, 1), (1, 1, -1, 0))
PAIRS = {
    4918: ((1, 10, 46, 115), (2, 5, 23, 230)),
    4921: ((1, 22, 34, 187), (2, 11, 17, 374)),
    4924: ((1, 28, 52, 91), (4, 7, 13, 364)),
}


def printed(w, s):
    b = tuple(
        tuple(v + 3 * s * (i == j) for j, v in enumerate(row)) for i, row in enumerate(S)
    )
    f = tuple(tuple(sum(x * y * h for x, y, h in zip(u, v, w)) for v in b) for u in b)
    need(gcd(*(q for row in f for q in row)) == 6)
    return divide(f, 6)


def identify(ids, grams, prefix):
    """Prove full equality inside each group by its model or its literal input."""
    key = ids[0]
    if key in (422, 459):
        need(grams == (GRAMS if key == 422 else TRIPLE_886))
        return dict(kind="modular", level=isqrt(det(grams[0])))
    if key in PAIRS:
        rows = []
        for w in PAIRS[key]:
            pair = []
            for sign in (1, -1):
                f = printed(w, sign)
                hits = [(i, u) for i, g in zip(ids, grams) if (u := iso(f, g)) is not None]
                need(len(hits) == 1)
                pair.append(hits[0])
            need(pair[0][0] != pair[1][0])
            rows.append(pair)
        need(set(i for pair in rows for i, u in pair) == set(ids))
        return dict(kind="Conway-Sloane", weights=PAIRS[key], maps=rows)
    D = det(grams[0])
    d = isqrt(D) // 27
    need((27 * d) ** 2 == D)
    for a, b, c in seeds(d):
        if 2 * min(9 * a, a + c - b) != prefix[0]:
            continue
        seed = (a, b, c)
        if spectrum(graph(seed, 0), prefix[8])[:9] != prefix[:9]:
            continue
        models = [graph(seed, j) for j in range(3)]
        out = []
        for i, g in zip(ids, grams):
            choices = [
                (i, j, u) for j, f in enumerate(models) if (u := iso(f, g)) is not None
            ]
            if len(choices) != 1:
                break
            out.append(choices[0])
        if len(out) == 3 and sorted(j for _, j, _ in out) == [0, 1, 2]:
            return dict(kind="graph", seed=seed, maps=out)
    raise ArithmeticError(("model", key))


def input_prefix(g):
    need(g == tr(g) and all(row[i] % 2 == 0 for i, row in enumerate(g)))
    need(all(det(tuple(r[:n] for r in g[:n])) > 0 for n in (2, 3, 4)) and g[0][0] > 0)
    cap = 2 * max(row[i] for i, row in enumerate(g))
    while True:
        v = spectrum(g, cap)
        if len(v) >= 34:
            return v[:34]
        cap *= 2


def shifted(r, d, missing, spare, limit):
    """One coordinate from a shorter shifted norm, or an open interval."""
    choices = []
    for q in missing + [limit]:
        if not d <= q <= d + r:
            continue
        if q == d and spare[q] < 2:
            continue
        other = 2 * (d + r) - q
        if other < limit and spare[other] < 1 + (other == q):
            continue
        choices.append((d + r - q) // 2)
        if q != d + r:
            choices.append(-(d + r - q) // 2)
    if d + r > limit:
        choices.append(None)
    return choices


def continuous(a, d, g, target, used, limit):
    """Reject the only two cases that allow a continuously varying entry."""
    r = tuple(row[i] for i, row in enumerate(a))
    need(len(g) == 3 and 4 * d - sum(r) > limit and r[1] + d <= limit < r[2] + d)
    twice_width = d + r[2] - limit
    static = used.copy()
    static[d] += 1
    moving = 0
    # Only W+z is needed. By the triangle inequality Q[z] <= 4 limit.
    for q, z in ball(a, 4 * limit):
        if not q:
            continue
        for sign in (-1, 1):
            b = d + q + 2 * sign * dot(z, g)
            if z[2]:
                if b - abs(z[2]) * twice_width < limit:
                    moving += 1
            elif b <= limit:
                static[b] += 1
    if any(y < limit and n > target[y] for y, n in static.items()):
        return "excess"
    deficit = sum(max(0, n - static[y]) for y, n in target.items())
    need(moving < deficit, "open real case", a, d, g)
    return f"{moving} of {deficit}"


def recover(grams, prefix):
    limit = prefix[-1]
    target = Counter(prefix)
    first = prefix[0]
    need(first < limit and target[first] < 12)
    states = [(((first,),), Counter(q for q, _ in ball(((first,),), limit) if q))]
    trace = []
    gaps = Counter()
    for rank in (2, 3, 4):
        pending = []
        for a, used in states:
            spare = target - used
            missing = sorted(q for q in spare if q < limit)
            need(missing, "no observed independent vector")
            d = missing[0]
            options = [shifted(row[i], d, missing, spare, limit) for i, row in enumerate(a)]
            small = [(q, x) for q, x in ball(a, limit - d) if q]
            for raw in product(*options):
                g = tuple(x or 0 for x in raw)
                if g > tuple(-x for x in g):
                    continue
                if None in raw:
                    need(raw.index(None) == 2)
                    gaps[continuous(a, d, g, target, used, limit)] += 1
                    continue
                for q, x in small:
                    change = 2 * abs(dot(g, x))
                    y = d + q - change
                    if y < limit and (y < d or spare[y] < 1 + (y == d) + (change == 0)):
                        break
                else:
                    b = join(a, d, g)
                    if det(b) <= 0:
                        continue
                    counts = Counter()
                    for q, x in ball(b, limit):
                        if not q:
                            continue
                        counts[q] += 1
                        if (q < d and x[-1]) or (q < limit and counts[q] > target[q]):
                            break
                    else:
                        if rank < 4 or all(n <= counts[y] for y, n in target.items()):
                            pending.append((b, counts))
        trace.append(len(pending))
        states = pending
    maps = []
    for b, _ in states:
        hits = [(j, u) for j, g in enumerate(grams) if (u := iso(g, b)) is not None]
        need(len(hits) == 1, "unexpected final class", b)
        maps.append((b, *hits[0]))
    need({j for b, j, u in maps} == {0, 1, 2})
    return trace, gaps, maps


def check(group):
    ids, grams = group
    prefix = input_prefix(grams[0])
    need(all(input_prefix(g) == prefix for g in grams))
    need(all(iso(g, h) is None for g, h in combinations(grams, 2)))
    model = identify(ids, grams, prefix)
    trace, gaps, maps = recover(grams, prefix)
    return dict(
        ids=ids, model=model, pairs=prefix, trace=trace, continuous=dict(gaps), maps=maps
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--ids", type=int, nargs="+", help="least ID of each requested triple")
    args = ap.parse_args()
    groups = load()
    keys = sorted(groups)
    if args.ids:
        need(set(args.ids) <= set(keys), "unknown group")
        keys = sorted(set(args.ids))
    out = [check(groups[k]) for k in keys]
    count = Counter(row["model"]["kind"] for row in out)
    ranks = [sum(row["trace"][j] for row in out) for j in range(3)]
    variable = [row["ids"][0] for row in out if row["continuous"]]
    start = next(
        j for j in range(1, 35) if len({tuple(r["pairs"][:j]) for r in out}) == len(out)
    )
    normalized = [tuple(Fraction(q, r["pairs"][0]) for q in r["pairs"]) for r in out]
    scaled = [len({v[:j] for v in normalized}) for j in range(1, 5)]
    native = [len({tuple(r["pairs"][:j]) for r in out}) for j in range(1, 5)]
    if not args.ids:
        need((start, ranks) == (4, [1442, 1808, 1566]))
        need(native == [267, 458, 474, 477] and scaled == [1, 453, 473, 477])
        need(count == {"graph": 472, "Conway-Sloane": 3, "modular": 2})
        need(variable == [3480, 3483])
        for r in out:
            if r["continuous"]:
                need(
                    r["continuous"]
                    == {"excess": 72, "0 of 8": 6, "1 of 8": 24, "2 of 8": 6}
                )
        need(Counter(r["pairs"].count(r["pairs"][0]) for r in out) == {1: 473, 3: 3, 4: 1})
    if args.json:
        print(json.dumps(out, indent=2))
        return
    print(len(out), "triples", dict(count))
    print("Rows in ranks 2,3,4", ranks)
    print("Distinct at 1, 3, 5, 7", native, "after scaling", scaled)
    print("Distinct registered lists by observation", 2 * start - 1)
    for row in out:
        if row["continuous"]:
            print(row["ids"][0], row["continuous"])
    print("PASS")


if __name__ == "__main__":
    main()
