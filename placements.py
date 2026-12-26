"""Finite checks for placements of the Eisenstein graphs.

The proof for all split primes is in the paper. The tests below use the
two primes 7 and 13, individually and together, with actual rational
bases. Option --json writes all data to standard output.
"""

import argparse
from collections import Counter
from itertools import product, combinations
from math import lcm
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from short import T as Phi, require as prove
from indices import times, tr, cofactor, scale, det, generated_order, common_indices


def mul(x, y):
    a, b, c, d = x
    u, v, w, z = y
    return (a * u + b * w, a * v + b * z, c * u + d * w, c * v + d * z)


def vec(x, y):
    a, b, c, d = x
    u, v = y
    return (a * u + b * v, c * u + d * v)


def red(x):
    return tuple(k % 3 for k in x)


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def plane(t):
    return frozenset(x + red(vec(t, x)) for x in product(range(3), repeat=2))


def power(a, n):
    r = (1, 0, 0, 1)
    for _ in range(n):
        r = mul(r, a)
    return r


def planes_and_intersections():
    I = (1, 0, 0, 1)
    omega = (0, -1, 1, 1)
    R = (1, 1, 0, -1)
    acts = []
    for j in [0, 1]:
        for k in range(3):
            h = mul(power(omega, k), power(R, j))
            a, b, c, d = h
            inv = tuple((a * d - b * c) * x for x in (d, -b, -c, a))
            prove(mul(h, inv) == I)
            acts.append((h, inv))
    planes = [[red(mul(mul(g, t), h)) for g, h in acts] for t in Phi]
    values = {t for group in planes for t in group}
    good = set()
    for t in product(range(3), repeat=4):
        if all(
            any(red(sub(vec(t, x), tuple(k * u for u in x))))
            for k in range(3)
            for x in product(range(3), repeat=2)
            if any(x)
        ):
            good.add(t)
    prove(len(values) == 18 and values == good)

    def label(t):
        a, b, c, d = t
        v = 2 * (a + d) % 3
        J = red((a - v, b, c, d - v))
        return v, min(J, red([-u for u in J]))

    J = sorted({label(t)[1] for t in good})
    prove(len(J) == 3 and all(red(mul(t, t)) == (2, 0, 0, 2) for t in J))
    prove(
        all(red(mul(i, j)) == red([-u for u in mul(j, i)]) for i, j in combinations(J, 2))
    )

    def relative(s, t):
        i, x = label(s)
        j, y = label(t)
        actual = 9 // len(plane(s) & plane(t))
        pred = 1 if s == t else 3 if i != j and x != y else 9
        prove(actual == pred, s, t)
        return actual

    for s, t in product(values, repeat=2):
        relative(s, t)

    def plus(U, V):
        return {red([u + v for u, v in zip(a, b)]) for a, b in product(U, V)}

    stats = Counter()
    proj = []
    for u, v in product(planes[1], planes[2]):
        t = red(Phi[0])
        deg = tuple(relative(a, b) for a, b in [(t, u), (t, v), (u, v)])
        a, b, c = map(plane, (t, u, v))
        low = 9 // len(a & b & c)
        high = len(plus(plus(a, b), c)) // 9
        stats[deg, low, high] += 1
        proj.append([u, v, deg, low, high])
    prove(
        stats
        == Counter(
            {
                ((3, 3, 3), 3, 9): 4,
                ((3, 3, 3), 9, 3): 4,
                ((3, 3, 9), 9, 9): 8,
                ((3, 9, 3), 9, 9): 8,
                ((9, 3, 3), 9, 9): 8,
                ((9, 9, 9), 9, 9): 4,
            }
        ),
        stats,
    )
    return dict(
        models=Phi,
        actions=acts,
        J=J,
        planes=planes,
        positions=proj,
        stats=[[a, b, c, k] for (a, b, c), k in sorted(stats.items())],
    )


PRIMES = ((7, (2, 1)), (13, (3, 1)))


def multiplication(a, b):
    return (a, -b, b, a + b)


def factor(valuation):
    """Return numerator matrix of product (pi/conjugate(pi))^e and denominator."""
    M, m = (1, 0, 0, 1), 1
    for (q, (a, b)), e in zip(PRIMES, valuation):
        prove(a * a + a * b + b * b == q)
        if e < 0:
            a, b = a + b, -b
        M = mul(M, power(multiplication(a, b), 2 * abs(e)))
        m *= q ** abs(e)
    return M, m


def basis(t):
    a, b, c, d = t
    return ((1, 0, 0, 0), (0, 1, 0, 0), (a, b, 3, 0), (c, d, 0, 3))


def builds(t, valuation, actions):
    """Place one graph in coordinates of the anchor, clearing 3*m."""
    (u, v, w, z), m = factor(valuation)
    a, b, c, d = Phi[0]
    inv = ((3, 0, 0, 0), (0, 3, 0, 0), (-a, -b, 1, 0), (-c, -d, 0, 1))
    seen = {}
    for h, _ in actions:
        x, y, r, s = mul((u, v, w, z), h)
        prove(abs(x * s - y * r) == m * m)
        diag = ((x, y, 0, 0), (r, s, 0, 0), (0, 0, x, y), (0, 0, r, s))
        M = times(times(inv, diag), basis(t))
        # Scalar parts of the inverse do not matter in conjugation.
        sign = (x * s - y * r) % 3
        adj = (s, -y, -r, x)
        g = red([sign * k for k in mul(mul((x, y, r, s), t), adj)])
        seen[g] = (M, 3 * m)
    prove(len(seen) == 6)
    return seen


def distance(v, w):
    return factor(tuple(x - y for x, y in zip(v, w)))[1]


def cases(uv):
    for j in range(-uv, uv + 1):
        for k in range(-uv, uv + 1):
            if max(0, j, k) - min(0, j, k) == uv:
                yield j, k


def test_pattern(bounds, data):
    zero = (0, 0)
    choices = [list(cases(n)) for n in bounds]
    prove(all(len(row) == (6 * k or 1) for row, k in zip(choices, bounds)))
    results = Counter()
    for (i, j), (u, v) in product(*choices):
        a, b = (i, u), (j, v)
        powers = (distance(zero, a), distance(zero, b), distance(a, b))
        height = lcm(*powers)
        prove(height == 7 ** bounds[0] * 13 ** bounds[1])
        Bs = builds(Phi[1], a, data["actions"])
        Cs = builds(Phi[2], b, data["actions"])
        for n, (x, y, pattern, lo, hi) in enumerate(data["positions"]):
            b1, d1 = Bs[x]
            c1, d2 = Cs[y]
            d = lcm(d1, d2)
            P, Q = scale(d // d1, b1), scale(d // d2, c1)
            prove(abs(det(P)) == abs(det(Q)) == d**4)
            lower, upper = common_indices([P, Q], d)
            # Direct gcd of maximal minors also checks a sample of the sums.
            if n == 0:
                prove(upper == generated_order([P, Q], d, independent=True))
            BC = times(tr(cofactor(P)), Q)
            edges = (
                generated_order([P], d),
                generated_order([Q], d),
                generated_order([BC], d**4),
            )
            prove(edges == tuple(z * m * m for z, m in zip(pattern, powers)))
            prove((lower, upper) == (lo * height**2, hi * height**2))
            results[edges, lower, upper] += 1
    for (edges, lo, hi), count in results.items():
        base = tuple(3 if x % 9 else 9 for x in edges)
        factor2 = 2 ** sum(e > 0 for e in bounds)
        proof_count = (8 if sum(base) == 15 else 4) * factor2
        prove(count == proof_count)
    return dict(
        exponents=bounds,
        total=sum(results.values()),
        counts=[[a, b, c, n] for (a, b, c), n in sorted(results.items())],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    data = planes_and_intersections()
    data["tests"] = [
        test_pattern(k, data) for k in ((0, 0), (1, 0), (2, 0), (0, 1), (1, 1))
    ]
    if args.json:
        print(json.dumps(data, indent=2))
        return
    print("Graph planes", sum(map(len, data["planes"])))
    print("At three", data["stats"])
    print("Split ranges at 7 and 13, configurations checked")
    for row in data["tests"]:
        print(row["exponents"], row["total"])
    print("PASS")


if __name__ == "__main__":
    main()
