"""Classify the real final entry after observation 25 in the triple example.

Use python -I -B early.py --json for all 24 labelled cases.  In the
answer [b,c] denotes b*beta + c*gamma.  Each closed parameter segment
is specified by its two endpoints. A point repeats the same endpoint.
No numerical value of a weight is used in the sign certificates.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import product, permutations
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from indices import det
from short import require, ROWS, matrix as fixed


GOAL = tuple(product((-6, 0, 6), (3, 4)))
EXAMPLES = ((-3, 0, -1, 1), (0, -3, -1, 1), (3, 3, -1, 1))


def matrix(r, p, s, t):
    """Cells of twice the Gram in the order alpha, beta, gamma, x."""
    q = r - p

    def pairing(e, h, delta, axis):
        if e == axis:
            return (2, r + e, 3, 0)
        return (1, h - e - delta, 0, 0)

    xy = (0, r, -1, 0)
    xv, yv = (pairing(s, p, 2, i) for i in (-1, 1))
    xu, yu = (pairing(t, q, -2, i) for i in (-1, 1))
    vu = (1, r, 6, -1)
    return (
        ((4, -2, 2, 0), xy, xv, xu),
        (xy, (4, 2, 2, 0), yv, yu),
        (xv, yv, (8, 2 * p, 6, 0), vu),
        (xu, yu, vu, (8, 2 * q, 6, 0)),
    )


def lower_bound(h):
    # S minus the usual sum of four squares is positive definite.
    g = [[cell[0] - 2 * (i == j) for j, cell in enumerate(row)] for i, row in enumerate(h)]
    require(g[0][0] > 0)
    for j in (2, 3, 4):
        require(det([r[:j] for r in g[:j]]) > 0)
    # |x| <= 6 beta + 4 gamma.  Bound the perturbation by row sums.
    for row in h:
        norm = sum(128 * abs(b) + abs(c) + (6 * 128 + 4) * abs(m) for a, b, c, m in row)
        require(10 * norm < 2 * 128**2)


def label(h, z):
    a = tuple(
        sum(u * v * g[k] for u, row in zip(z, h) for v, g in zip(z, row)) for k in range(4)
    )
    require(all(b % 2 == 0 for b in a))
    return tuple(b // 2 for b in a)


def front(h, key):
    r, p, s, t = key
    q = r - p
    lower_bound(h)
    wanted = Counter(
        (a + b, x, b, 0) for m, n, bs in ROWS[:3] for a, b in {(m, n), (n, m)} for x in bs
    )
    found, seven = Counter(), []
    for z in product(range(-2, 3), repeat=4):
        if z <= (0, 0, 0, 0):
            continue
        u = label(h, z)
        if u[0] < 7:
            found[u] += 1
        if u[0] == 7:
            seven.append(u[1:])
    require(wanted == found)
    check = [(0, 0, 1), (0, 7, -1)]
    if s == t:
        check.append((-s, 7, -1))
    for e, a, d in ((s, p, 2), (t, q, -2)):
        b = 2 * a - 2 * e - d
        check += [(b, 4, 0), (b - 2 * r, 3, 0)]
    require(sorted(check) == sorted(seven))
    return seven


def pieces(seven, j):
    """Exact events of a moving value crossing an observed entry."""
    a, b = (-6, 3), (6, 4)
    events = {a, b}
    for v, w, k in seven:
        if k:
            for u, t in GOAL[:j]:
                d = (k * (u - v), k * (t - w))
                require(d[1] in (3, 4))
                if a <= d <= b:
                    events.add(d)

    def good(y, z):
        # Work in doubled coordinates to include all midpoints exactly.
        line = sorted((2 * u + m * y, 2 * w + m * z) for u, w, m in seven)
        return tuple(line[:j]) == tuple((2 * c, 2 * d) for c, d in GOAL[:j])

    es = sorted(events)
    out = []
    for i, (c, d) in enumerate(es):
        if good(2 * c, 2 * d) and (not out or out[-1][1] != (c, d)):
            out.append([(c, d), (c, d)])
        if i + 1 < len(es):
            y, z = es[i + 1]
            if good(c + y, d + z):
                require(good(2 * c, 2 * d) and good(2 * y, 2 * z))
                out[-1][1] = (y, z)
    return out


def determinant(h, y, z):
    """Expand after alpha = U+128 beta, beta = V+128 gamma.

    y,z give x=y*beta+z*gamma.  Outputs are coefficients of U^i V^j
    gamma^(4-i-j) for i=0,...,4 and j=0,...,4-i.
    """
    out = Counter()
    for pi in permutations(range(4)):
        sign = (-1) ** sum(u > v for i, u in enumerate(pi) for v in pi[i + 1 :])
        partial = {(0, 0): sign}
        for i, j in enumerate(pi):
            a, b, c, m = h[i][j]
            b += m * y + 128 * a
            c += m * z + 128 * b
            nxt = Counter()
            for (u, v), k in partial.items():
                nxt[u + 1, v] += a * k
                nxt[u, v + 1] += b * k
                nxt[u, v] += c * k
            partial = nxt
        out.update(partial)
    return tuple(out[i, j] for i in range(5) for j in range(5 - i))


# Binary Eisenstein Gram times the 2 by 2 block form, with a
# graph of index nine, gives det(2G) = 729*(alpha*(alpha+gamma)-beta^2)^2.
TARGET_H = (
    ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0)),
    ((0, 1, 0, 0), (1, 0, 1, 0), (0, 0, 0, 0), (0, 0, 0, 0)),
    ((0, 0, 0, 0), (0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0)),
    ((0, 0, 0, 0), (0, 0, 0, 0), (0, 1, 0, 0), (1, 0, 1, 0)),
)
REFERENCE = tuple(729 * v for v in determinant(TARGET_H, 0, 0))


@lru_cache(None)
def delta(h, x):
    return tuple(a - b for a, b in zip(determinant(h, *x), REFERENCE))


def sign(v):
    if not any(v):
        return 0
    if v[0] > 0 and min(v) >= 0:
        return 1
    if v[0] < 0 and max(v) <= 0:
        return -1
    raise ArithmeticError(("no sign certificate", v))


def roots(h, a, b):
    left, right = sign(delta(h, a)), sign(delta(h, b))
    if a == b:
        return {"type": "point", "sign": left, "roots": int(left == 0)}
    if left == right == 1:
        return {"type": "above", "roots": 0}  # concave quadratic
    require(left == right == -1)
    # Negative endpoints with an interior positive value give exactly two roots.
    for s in [(0, 0), (0, 4)]:
        if a < s < b and sign(delta(h, s)) == 1:
            return {"type": "cross", "at": s, "roots": 2}
    # Use the quadratic identity at the midpoint.  For an integer-only
    # implementation evaluate the determinant with every matrix doubled.
    double = tuple(tuple((2 * i, 2 * j, 2 * k, m) for i, j, k, m in row) for row in h)
    at = determinant(double, a[0] + b[0], a[1] + b[1])
    # 16 times Delta(mid) minus 4 times the two endpoint values
    # equals eight times the middle Bernstein coefficient.
    v = tuple(
        m - 16 * t - 4 * (l + r)
        for m, t, l, r in zip(at, REFERENCE, delta(h, a), delta(h, b))
    )
    require(sign(v) == -1)
    return {"type": "below", "roots": 0}


def solve():
    table = []
    for r, p, s, t in product((-3, 0, 3), (-3, 0, 3), (-1, 1), (-1, 1)):
        if p == -r:
            continue
        key = (r, p, s, t)
        h = matrix(*key)
        seven = front(h, key)
        stages = []
        for j in range(1, 7):
            entries = []
            for a, b in pieces(seven, j):
                cert = roots(h, a, b)
                entries.append(dict(start=a, end=b, certificate=cert))
            stages.append(entries)
        table.append(dict(key=key, twice_gram=h, seven=seven, answers=stages))
    summary = []
    for j in range(6):
        v = [a["certificate"] for case in table for a in case["answers"][j]]
        rows = Counter(a.get("sign", a["type"]) for a in v)
        summary.append(
            [
                25 + j * 2,
                rows[-1],
                rows[0],
                rows[1],
                rows["below"],
                rows["cross"],
                rows["above"],
                sum(a["roots"] for a in v),
            ]
        )
    require(
        summary
        == [
            [25, 17, 1, 2, 4, 3, 1, 7],
            [27, 14, 2, 0, 2, 1, 1, 4],
            [29, 9, 3, 3, 0, 0, 0, 3],
            [31, 8, 3, 3, 0, 0, 0, 3],
            [33, 6, 3, 3, 0, 0, 0, 3],
            [35, 6, 3, 3, 0, 0, 0, 3],
        ],
        summary,
    )
    for j in (2, 3, 4, 5):
        require(
            sorted(
                tuple(c["key"])
                for c in table
                for x in c["answers"][j]
                if x["certificate"]["roots"]
            )
            == list(EXAMPLES)
        )
    # At 35 observations compare the entire matrix and labels to short.py.
    for item in table:
        r, p, s, t = item["key"]
        ends = [a["start"] for a in item["answers"][5]]
        if (s, t) != (-1, 1):
            require(ends == [])
            continue
        require(sorted(ends) == sorted([(2 * r, 3), (-2 * r, 4)]))
        for i, (y, z) in enumerate([(2 * r, 3), (-2 * r, 4)]):
            h = tuple(
                tuple((a - c - m * z, b + m * y, c + m * z) for a, b, c, m in row)
                for row in item["twice_gram"]
            )
            require(h == fixed(r, p, i))
    return dict(summary=summary, records=table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    answers = solve()
    if args.json:
        print(json.dumps(answers, indent=2))
        return
    print("k  points(-,0,+)  intervals(-,cross,+)  equal volume")
    for row in answers["summary"]:
        print(*row)
    print("PASS")


if __name__ == "__main__":
    main()
