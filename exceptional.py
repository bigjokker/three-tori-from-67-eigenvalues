"""Direct column enumeration for two rank-four triples.

Use Python 3.11 or later. All bounds and tests use integer arithmetic.
Run with --json for every map, writing only to standard output.
"""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt
from pathlib import Path
import argparse
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from indices import (
    I,
    scale,
    tr,
    times,
    cofactor,
    det,
    divide,
    generated_order,
    common_indices,
)

GRAMS = (
    ((22, 7, -4, -9), (7, 26, -5, -6), (-4, -5, 30, -7), (-9, -6, -7, 38)),
    ((22, 1, 4, 7), (1, 26, 9, -4), (4, 9, 30, 1), (7, -4, 1, 34)),
    ((22, -9, -3, -1), (-9, 26, -7, -6), (-3, -7, 34, 15), (-1, -6, 15, 38)),
)
TRIPLE_886 = (
    ((22, 1, -1, 6), (1, 26, -10, 1), (-1, -10, 38, 1), (6, 1, 1, 42)),
    ((22, 5, 10, 1), (5, 26, 9, 10), (10, 9, 42, -5), (1, 10, -5, 46)),
    ((22, -2, 9, 5), (-2, 26, -1, -11), (9, -1, 38, -1), (5, -11, -1, 46)),
)


def need(ok, *diagnostic):
    if not ok:
        raise ArithmeticError(diagnostic)


def shells(g, levels):
    # Projection on each coordinate is bounded via (G inverse)_ii.
    h, D = cofactor(g), det(g)
    M = max(levels)
    b = [isqrt(M * h[i][i] // D) for i in range(4)]
    out = defaultdict(list)
    for x in product(*(range(-r, r + 1) for r in b[:3])):
        w = tuple(sum(t * v for t, v in zip(row, x)) for row in g)
        c = sum(t * v for t, v in zip(w, x))
        for y in range(-b[3], b[3] + 1):
            q = c + y * (2 * w[3] + g[3][3] * y)
            if q in levels:
                out[q].append((x + (y,), tuple(t + row[3] * y for t, row in zip(w, g))))
    return out


def maps(g, h, d, order=None):
    if order is None:
        order = d
    # If the relative index is d, multiplying the second lattice by d
    # puts it inside the first. Enumerate numerator matrices by columns.
    target = scale(d * d, h)
    bank = shells(g, set(target[i][i] for i in range(4)))
    options = [bank[target[i][i]] for i in range(4)]
    if not all(options):
        return
    # The orientation of the first column removes only global negation.
    options[0] = [(x, w) for x, w in options[0] if x > (0, 0, 0, 0)]

    def extend(cols, tests):
        i = len(cols)
        if i == 4:
            m = tr(cols)
            need(times(tr(m), times(g, m)) == target, m, g, h)
            if generated_order([m], d) == order:
                need(common_indices([m], d) == (order, order))
                yield m
            return
        for x, w in options[i]:
            a, b, c, e = x
            for v, req in tests:
                if a * v[0] + b * v[1] + c * v[2] + e * v[3] != req[i]:
                    break
            else:
                yield from extend(cols + [x], tests + [(w, target[i])])

    yield from extend([], [])


def triangle(b, c, d):
    # b/d and c/d are maps into A. In B coordinates the map from C
    # has numerator adj(b) c and denominator det(b), up to sign.
    rel = generated_order([times(tr(cofactor(b)), c)], d**4)
    lo, hi = common_indices([b, c], d)
    need(lo % rel == hi % rel == lo % d == hi % d == 0)
    return rel, lo, hi


def audit(grams=GRAMS, bound=11):
    for g in grams:
        need(
            all(det(tuple(row[:j] for row in g[:j])) > 0 for j in (2, 3, 4)) and g[0][0] > 0
        )
        need(list(maps(g, g, 1)) == [I])
    need(len(set(map(det, grams))) == 1)
    edges = ((0, 1), (0, 2), (1, 2))
    records = []
    for d in range(1, bound + 1):
        sols = [list(maps(grams[i], grams[j], d)) for i, j in edges]
        types = Counter()
        witnesses = {}
        for i, b in enumerate(sols[0]):
            for j, c in enumerate(sols[1]):
                kind = triangle(b, c, d)
                types[kind] += 1
                witnesses.setdefault(kind, [i, j])
        records.append(
            dict(
                index=d,
                counts=list(map(len, sols)),
                maps=sols,
                joined=[[list(k), v, witnesses[k]] for k, v in sorted(types.items())],
            )
        )
    return records


def theta(grams, level, bound, signs):
    # Half the squared norm is the exponent of the usual modular theta.
    rows = []
    for sign, g in zip(signs, grams):
        need(g == tr(g) and det(g) == level**2)
        dual = divide(cofactor(g), level)
        j = ((0, 0, 0, -1), (0, 0, sign, 0), (0, -sign, 0, 0), (1, 0, 0, 0))
        need(abs(det(j)) == 1 and times(tr(j), times(dual, j)) == g)
        need(all(dual[i][i] % 2 == g[i][i] % 2 == 0 for i in range(4)))
        shells_g = shells(g, set(range(0, 2 * bound + 1, 2)))
        rows.append([len(shells_g[2 * i]) for i in range(bound + 1)])
    need(rows[0] == rows[1] == rows[2])
    return rows[0]


def further_checks():
    # 682 = 2*11*31 and the index of Gamma_0(682) is 3*12*32.
    bound = (3 * 12 * 32) // 6
    coeffs = theta(GRAMS, 682, bound, (-1, 1, -1))
    a = GRAMS[0]
    r = {
        sum(a[i][j] * x[i] * x[j] for i in range(4) for j in range(4)) % 8
        for x in product(range(4), repeat=4)
        if any(v % 2 for v in x)
    }
    need(r == {2, 4, 6})
    # An elementary abelian index-25 placement has denominator dividing 5.
    elementary = [
        len(list(maps(GRAMS[i], GRAMS[j], 5, order=25)))
        for i, j in ((0, 1), (0, 2), (1, 2))
    ]
    need(elementary == [0, 0, 3])
    # An index-27 placement with a noncyclic quotient has denominator
    # dividing 9. These two prime-power tests also decide simultaneous
    # indices at the boundary of the claimed range.
    mixed = [
        list(maps(GRAMS[i], GRAMS[j], 9, order=27)) for i, j in ((0, 1), (0, 2), (1, 2))
    ]
    need(list(map(len, mixed)) == [0, 0, 2])
    return dict(
        bound=bound,
        coefficients=coeffs,
        primitive_mod8=sorted(r),
        elementary_25=elementary,
        noncyclic_27=mixed,
    )


def results():
    data = audit()
    extra = further_checks()
    have = {r["index"]: r["counts"] for r in data if any(r["counts"])}
    need(have == {7: [1, 1, 2], 9: [8, 8, 6], 11: [16, 16, 12]})
    expect = {
        7: {(49, 49, 49): 1},
        9: {(9, 27, 27): 12, (81, 81, 81): 52},
        11: {(11, 11, 121): 32, (11, 121, 11): 32, (121, 121, 121): 192},
    }
    for r in data:
        need({tuple(k): n for k, n, w in r["joined"]} == expect.get(r["index"], {}))
    other = audit(TRIPLE_886, 9)
    counts = {r["index"]: r["counts"] for r in other if any(r["counts"])}
    need(counts == {3: [2, 2, 0], 9: [8, 8, 4]})
    need(other[2]["joined"][0][:2] == [[9, 9, 9], 4])
    need(other[8]["joined"][0][:2] == [[81, 81, 81], 64])
    # A shortest maximum at nine permits the two mixed cases as well.
    mixed = []
    for i, j in ((3, 9), (9, 3)):
        tests = Counter(
            triangle(scale(9 // i, b), scale(9 // j, c), 9)
            for b in other[i - 1]["maps"][0]
            for c in other[j - 1]["maps"][1]
        )
        mixed.append([i, j, sorted(tests.items())])
    need(mixed == [[3, 9, [((27, 27, 27), 16)]], [9, 3, [((27, 27, 27), 16)]]])
    # Coprime anchor indices force their product on the opposite edge.
    for i, j in ((7, 9), (9, 7)):
        tests = Counter(
            triangle(scale(63 // i, b), scale(63 // j, c), 63)
            for b in data[i - 1]["maps"][0]
            for c in data[j - 1]["maps"][1]
        )
        need(tests == {(63, 63, 63): 8})
    # 886 = 2*443.
    coeffs = theta(TRIPLE_886, 886, (3 * 444) // 6, (1, -1, 1))
    return dict(
        grams=GRAMS,
        placements=data,
        checks=extra,
        other=dict(grams=TRIPLE_886, placements=other, mixed=mixed, coefficients=coeffs),
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    full = results()
    if args.json:
        print(json.dumps(full, indent=2))
        return
    print("Index   AB AC BC    (BC, lower, upper) and frequency when AB=AC=index")
    for row in full["placements"]:
        print(
            "%5d  %3d%3d%3d   " % (row["index"], *row["counts"]),
            [(tuple(k), count) for k, count, refs in row["joined"]],
        )
    info = full["checks"]
    print("Primitive residues modulo 8", info["primitive_mod8"])
    print("Elementary index 25", info["elementary_25"])
    print("Noncyclic index 27", list(map(len, info["noncyclic_27"])))
    print(
        "Theta agreement through exponent",
        info["bound"],
        "vectors",
        sum(info["coefficients"]),
    )
    other = full["other"]
    print("886 squared, nonempty rows")
    for row in other["placements"]:
        if any(row["counts"]):
            print(row["index"], row["counts"], row["joined"])
    print("Mixed", other["mixed"])
    print(
        "Theta agreement through exponent",
        len(other["coefficients"]) - 1,
        "vectors",
        sum(other["coefficients"]),
    )
    print("PASS")


if __name__ == "__main__":
    main()
