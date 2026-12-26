"""Verify the two short tables and the sharp failure at entry 40.

Lengths count signs separately and omit zero. Run with --json to obtain
the competing matrices as well as the first 42 entries. The matrices in
that output represent twice the squared length to keep all entries integral.
"""

import argparse
from itertools import product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from indices import det, tr


T = ((0, 1, -1, 0), (1, 1, 1, 0), (-1, 1, 1, 0))
ROWS = (
    (1, 1, [-1, 1]),
    (1, 3, [-3, 0, 3]),
    (1, 4, [-2, 2]),
    (3, 4, [-6, 0, 6]),
    (1, 7, [-5, -4, 4, 5]),
    (4, 4, [-4, 4]),
)


def require(ok, *details):
    if not ok:
        raise ArithmeticError(details)


def size(label):
    a, _, c = label
    return a + c


def order(label):
    return size(label), label[1], label[2]


def value(r, label):
    return size(label) * r * r + r * label[1] + label[2]


def graph_label(x):
    u, v, z, t = x
    return u * u + u * v + v * v, (2 * u + v) * z + (u + 2 * v) * t, z * z + z * t + t * t


def graph_vectors(g):
    a, b, c, d = g
    for x in product(range(-3, 4), repeat=4):
        u, v, z, t = x
        if (z - a * u - b * v) % 3 == (t - c * u - d * v) % 3 == 0:
            tag = graph_label(x)
            if 0 < size(tag) <= 9:
                yield x, tag


def plus(*labels):
    return tuple(map(sum, zip(*labels)))


def minus(label):
    return tuple(-e for e in label)


def twice(label):
    return plus(label, label)


def matrix(r, p, tau):
    """Twice the Gram in the order X,Y,V,U with three-component entries."""
    q = r - p
    x, y = (1, -1, 1), (1, 1, 1)
    v, u = (1, p, 3), (1, q, 3)
    xy = (1, r, -1)
    xv = (-1, r - 1, 3)
    yv = (1, p - 1, 0)
    xu = (1, q + 1, 0)
    yu = (-1, r + 1, 3)
    vu = (-2, -r, 3) if tau == 0 else (-1, 3 * r, 2)
    return (
        (twice(x), xy, xv, xu),
        (xy, twice(y), yv, yu),
        (xv, yv, twice(v), vu),
        (xu, yu, vu, twice(u)),
    )


def evaluate(h, x):
    values = tuple(
        sum(a * b * cell[i] for a, row in zip(x, h) for b, cell in zip(x, row))
        for i in range(3)
    )
    require(all(t % 2 == 0 for t in values))
    return tuple(t // 2 for t in values)


def leading(x):
    a, b, c, d = x
    n = (4 * a + 2 * c + d) ** 2 + (4 * b + c + 2 * d) ** 2 + 27 * (c * c + d * d)
    require(n % 8 == 0)
    return n // 8


def candidates():
    for r in (-3, 0, 3):
        for p in (-3, 0, 3):
            if p != -r:
                for tau in (0, 1):
                    yield r, p, tau


def short_tables(r):
    # S >= sum x_i^2 in the moving basis. S <= 8 implies |x_i| <= 2.
    box = [x for x in product(range(-2, 3), repeat=4) if 0 < leading(x) <= 8]
    required = [
        (a, b, c)
        for i, j, bs in ROWS
        for a, c in sorted({(i, j), (j, i)})
        for b in bs
        for _ in range(2)
    ]
    required.sort(key=order)
    require(len(box) == len(required) == 56)
    for g in T:
        tags = [label for x, label in graph_vectors(g) if size(label) <= 8]
        require(sorted(tags, key=order) == required, g)
    result = []
    for ix in candidates():
        h = matrix(*ix)
        for row in h:
            require(sum(abs(a[1]) for a in row) <= 24 and sum(abs(a[2]) for a in row) <= 12)
        tags = []
        for x in box:
            label = evaluate(h, x)
            require(size(label) == leading(x))
            tags.append(label)
        tags.sort(key=order)
        require(tags[:36] == required[:36])
        require(all(value(r, a) < 8 * r * r - 4 * r + 1 for a in tags[:36]))
        require(list(map(lambda a: value(r, a), tags)) == sorted(value(r, a) for a in tags))
        mismatch = next(
            (i + 1 for i, (x, y) in enumerate(zip(tags, required)) if x != y), None
        )
        result.append(
            dict(
                case=ix,
                at_eight=[a[1:] for a in tags[36::2]],
                first_mismatch=mismatch,
                twice_gram=[[value(r, a) for a in row] for row in h],
                first_42=[value(r, a) for a in tags[:42]],
            )
        )
    passing = [e["case"] for e in result if e["first_mismatch"] is None]
    require(passing == [(-3, 0, 0), (0, -3, 0), (3, 3, 0)])
    require([e["case"] for e in result if e["first_mismatch"] == 41] == [(0, -3, 1)])
    require(sum(e["first_mismatch"] == 37 for e in result) == 8)
    return result


def mate_bases():
    """Match the surviving Gram triples to actual index-nine bases in E^2."""
    out = []
    for g in T:
        bank = list(graph_vectors(g))

        def vectors(tag):
            return [x for x, y in bank if y == tag]

        found = []
        for r, p, tau in ((-3, 0, 0), (0, -3, 0), (3, 3, 0)):
            h = matrix(r, p, tau)
            lists = [vectors(a) for a in [(1, -1, 1), (1, 1, 1), (1, p, 3), (1, r - p, 3)]]
            for basis in product(*lists):
                if basis[0] < (0, 0, 0, 0):
                    continue
                if abs(det(basis)) != 9:
                    continue
                ok = True
                for i in range(4):
                    for j in range(i):
                        pair = tuple(a + b for a, b in zip(basis[i], basis[j]))
                        if (
                            plus(
                                graph_label(pair),
                                minus(graph_label(basis[i])),
                                minus(graph_label(basis[j])),
                            )
                            != h[i][j]
                        ):
                            ok = False
                if ok:
                    found.append(dict(case=(r, p, tau), basis_columns=tr(basis)))
        require(len(found) == 1, g, found)
        out.append(found[0])
    require(len({e["case"] for e in out}) == 3)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--R", type=int, default=128)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    if args.R < 128:
        parser.error("R must be at least 128")
    rows = short_tables(args.R)
    matches = mate_bases()
    if args.json:
        print(json.dumps(dict(R=args.R, candidates=rows, graphs=matches), indent=2))
        return
    print(
        "Candidates at entry 36, 37, 41",
        len(rows),
        sum(z["first_mismatch"] != 37 for z in rows),
        len(matches),
    )
    for j, witness in enumerate(matches):
        print("Graph", j, "case", witness["case"])
    (ok,) = [row for row in rows if row["case"] == (0, -3, 0)]
    (rival,) = [row for row in rows if row["case"] == (0, -3, 1)]
    print("Entry 41, graph and rival", ok["first_42"][40], rival["first_42"][40])
    print("PASS")


if __name__ == "__main__":
    main()
