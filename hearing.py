"""Recover two triples from partial shells with arbitrary real rivals.

The input Grams are in exceptional.py. All integer balls count one
of each antipodal pair, including both signs only on output for indices.
With --json give the isolated Grams, intervals and dropouts.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
import json
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from indices import det, tr, times
from exceptional import GRAMS, TRIPLE_886, maps, need

DATA_682 = (22, 26, 30, 34, 38, 42, 44, 46, 50, 52, 54, 58, 60, 62, 62)
DATA_886 = (22, 26, 38, 42, 44, 46, 50, 52, 58, 62, 66, 66, 66, 70, 76)


def ball(a, bound):
    """Zero and one of each pair, last nonzero coordinate positive.

    Complete the first square. For u the tail of x, the identity is
    p a[x] = (p*x0+w*u)^2 + (p*C-w^t*w)[u]. Use scaled integer bounds.
    """
    p = a[0][0]
    need(p > 0, "positive pivot")
    if len(a) == 1:
        for k in range(isqrt(bound // p) + 1):
            yield p * k * k, (k,)
        return
    w = a[0][1:]
    b = [[p * z - x * y for z, y in zip(row[1:], w)] for row, x in zip(a[1:], w)]
    for v, tail in ball(b, p * bound):
        shift = sum(x * y for x, y in zip(w, tail))
        r = isqrt(p * bound - v)
        first = -((r + shift) // p) if v else 0
        for k in range(first, (r - shift) // p + 1):
            value = (k * p + shift) ** 2 + v
            need(value % p == 0)
            yield value // p, (k,) + tail


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def join(a, d, g):
    return tuple(row + (t,) for row, t in zip(a, g)) + (tuple(g) + (d,),)


def next_row(a, old, target, limit):
    """Enumerate the choices up to negation of the new vector.

    A None means that both shifts on the corresponding axis exceed
    limit. The entry is then a real variable in an open interval.
    """
    d = next(y for y in target if y < limit and old[y] < target[y])
    r = tuple(row[i] for i, row in enumerate(a))
    need(r[-1] < d and sum(r) < 3 * d)
    options = []
    for y in r:
        col = [n for n in range(-y // 2, y // 2 + 1) if y + d - 2 * abs(n) in target]
        if y + d > limit:
            col.append(None)
        options.append(col)
    for raw in product(*options):
        g = tuple(x or 0 for x in raw)
        if g > tuple(-x for x in g):
            continue
        slots = tuple(i for i, x in enumerate(raw) if x is None)
        widths = tuple((d + r[i] - limit) // 2 for i in slots)
        yield d, r, g, slots, widths


def initial(target, limit):
    states = [(((22,),), Counter([22]))]
    trace = []
    for rank in (2, 3):
        new = []
        for a, old in states:
            for d, r, g, slots, widths in next_row(a, old, target, limit):
                need(not slots)
                b = join(a, d, g)
                if det(b) <= 0:
                    continue
                used = Counter()
                for y, z in ball(b, limit):
                    if not y:
                        continue
                    used[y] += 1
                    if (y < limit and used[y] > target[y]) or (z[-1] and y < d):
                        break
                else:
                    new.append((b, used))
        trace.append(len(new))
        states = new
    return states, trace


def take(left, y, limit):
    """Charge one occurrence. Only a lower bound applies at limit."""
    if y < limit and not left.get(y, 0):
        return False
    if y <= limit and left[y]:
        left[y] -= 1
    return True


def conditions(zlist, target, old, d, r, g, slots, widths, limit):
    """Delivery of each listed norm by a constant or an affine function.

    None means inconsistency. Each moving function is kept separately,
    even if two expressions happen to coincide identically.
    """
    left = {v: max(0, n - old[v]) for v, n in target.items()}
    need(take(left, d, limit))
    multiples = (1, 2) if 4 * d - sum(r) <= limit else (1,)
    moves = []
    for q, z in zlist:
        shift = dot(g, z)
        for m in multiples:
            a = q + m * m * d
            h = 2 * m * shift
            if not slots:
                if not take(left, a + h, limit) or not take(left, a - h, limit):
                    return None
                continue
            v = tuple(2 * m * z[i] for i in slots)
            radius = dot(tuple(map(abs, v)), widths)
            for s in (1, -1):
                b = a + s * h
                if not radius:
                    if not take(left, b, limit):
                        return None
                elif b - radius < limit:
                    if b + radius <= d:
                        return None
                    moves.append((b, tuple(s * t for t in v), radius))
    choices = {
        y: [(y - b, v) for b, v, t in moves if abs(y - b) < t] for y, n in left.items() if n
    }
    if any(len(row) < left[y] for y, row in choices.items()):
        return None
    return left, moves, choices


def solve(widths, left, moves, choices, limit, segments):
    """List every possible point. Record any remaining interval separately."""

    def fits(x):
        todo = left.copy()
        return (
            all(abs(t) < w for t, w in zip(x, widths))
            and all(take(todo, b + dot(v, x), limit) for b, v, _ in moves)
            and not any(todo.values())
        )

    if not widths:
        need(fits(()))
        return {()}
    if not choices:
        # No missing observation. Every moving value must be >= limit.
        need(len(widths) == 1)
        lo, hi = -widths[0], widths[0]
        for b, (v,), _ in moves:
            t = F(limit - b, v)
            if v > 0:
                lo = max(lo, t)
            else:
                hi = min(hi, t)
        if lo < hi:
            segments.append((lo, hi))
        return {(lo,)} if lo == hi and fits((lo,)) else set()

    first = min(choices, key=lambda y: len(choices[y]))
    if len(widths) == 1:
        xs = {(F(y, v),) for y, (v,) in choices[first]}
        return {x for x in xs if fits(x)}
    need(len(widths) == 2)
    points = set()
    for y, (u, v) in choices[first]:
        # Parametrize the line u*x_1+v*x_2=y by h+t*s.
        h = (F(y, u), 0) if u else (0, F(y, v))
        s = (v, -u)
        todo = left.copy()
        moving = []
        for b, c, _ in moves:
            slope = dot(c, s)
            const = b + dot(c, h)
            if slope:
                moving.append((const, slope))
            elif not take(todo, const, limit):
                break
        else:
            need(any(todo.values()), "unresolved line", h, s)
            next_y = next(q for q, n in todo.items() if n)
            for k in {F(next_y - b, w) for b, w in moving}:
                x = (h[0] + k * s[0], h[1] + k * s[1])
                if fits(x):
                    points.add(x)
    return points


def spectrum(a, limit):
    return sorted(y for y, z in ball(a, limit) if y)


def finish(states, target, prefix):
    limit = prefix[-1]
    intervals = []
    total, short, solved = Counter(), Counter(), Counter()
    diagonal = Counter()
    answer = set()
    for a, old in states:
        zlist = [(q, z) for q, z in ball(a, 154) if q]
        for d, r, g, slots, widths in next_row(a, old, target, limit):
            if limit == 62:
                need(sum(r) <= 82 and (d >= 38 or (d == 34 and sum(r) <= 78)))
            else:
                need(limit in (76, 78) and sum(r) <= 90 and d >= 42)
                need(4 * d - sum(r) > limit)
            n = len(slots)
            total[n] += 1
            diagonal[r + (d,)] += 1
            system = conditions(zlist, target, old, d, r, g, slots, widths, limit)
            if system is None:
                continue
            short[n] += 1
            cuts = []
            for x in solve(widths, *system, limit, cuts):
                need(all(F(t).denominator == 1 for t in x))
                fixed = list(g)
                for i, t in zip(slots, x):
                    fixed[i] = int(t)
                b = join(a, d, fixed)
                need(det(b) > 0 and spectrum(b, limit)[: len(prefix)] == list(prefix))
                answer.add(b)
                solved[n] += 1
            for lo, hi in cuts:
                need(slots == (2,) and int(lo) == lo and int(hi) == hi)
                intervals.append(
                    (join(a, d, g[:2] + (int(lo),)), join(a, d, g[:2] + (int(hi),)))
                )
    return (
        sorted(answer),
        intervals,
        dict(
            tried=[total[i] for i in range(4)],
            after_counts=[short[i] for i in range(4)],
            solved=[solved[i] for i in range(4)],
            diagonals=sorted(diagonal.items()),
        ),
    )


def classify(answers, grams, level, pairs):
    # Group only after exhibiting a unimodular change of integral basis.
    bank = defaultdict(list)
    classes = []
    target = spectrum(grams[0], 100)
    need(len(target) >= pairs)
    for b in answers:
        D = det(b)
        for ix in bank[D]:
            c = classes[ix]
            u = next(maps(c["gram"], b, 1), None)
            if u is not None:
                need(abs(det(u)) == 1 and times(tr(u), times(c["gram"], u)) == b)
                c["other_bases"].append((b, u))
                break
        else:
            labels = spectrum(b, 100)
            lost = next(
                (
                    2 * j + 1
                    for j, v in enumerate(target[:pairs])
                    if j >= len(labels) or labels[j] != v
                ),
                None,
            )
            found = [
                k + 1
                for k, a in enumerate(grams)
                if D == det(a) and next(maps(a, b, 1), None) is not None
            ]
            need(
                (not found and D != level**2 and lost is not None)
                or (len(found) == 1 and D == level**2 and lost is None)
            )
            bank[D].append(len(classes))
            classes.append(
                dict(
                    gram=b, determinant=D, first_mismatch=lost, target=found, other_bases=[]
                )
            )
    need(sorted(k for c in classes for k in c["target"]) == [1, 2, 3])
    return classes


def endpoints():
    limit, prefix = 62, DATA_682
    vals = []
    for t in (-1, 0):
        b = ((22, -1, -9, -8), (-1, 26, 2, t), (-9, 2, 30, -7), (-8, t, -7, 38))
        need(det(b) > 0)
        labels = {z: y for y, z in ball(b, limit) if 0 < y < limit}
        need(sorted(labels.values()) == list(prefix[:-2]))
        need((62, (1, 1, 1, 0)) in set(ball(b, limit)))
        vals.append((b, det(b), labels))
    need(vals[0][2] == vals[1][2] and vals[0][1] < 682**2 < vals[1][1])
    need(
        set(z for y, z in ball(vals[0][0], 62) if y == 62)
        & set(z for y, z in ball(vals[1][0], 62) if y == 62)
        == {(1, 1, 1, 0)}
    )
    return [(b, D) for b, D, _ in vals]


def profile(b, stop):
    return {x: q for q, x in ball(b, stop) if q}


def families(intervals):
    """Check both closed segments directly in the original coordinates."""

    def line1(t):
        return ((22, -5, -6, 0), (-5, 26, 11, -10), (-6, 11, 42, t), (0, -10, t, 44))

    def line2(t):
        return ((22, -1, -1, -6), (-1, 26, 10, 1), (-1, 10, 38, t), (-6, 1, t, 42))

    def segment(make, a, b, n, prefix):
        # Witnesses strictly below the last level have identical labels.
        # At least the required number of pairs stay at that level.
        p, q = make(a), make(b)
        need(det(p) > 0 and det(q) > 0)
        u, v = profile(p, n), profile(q, n)
        low = {x: y for x, y in u.items() if y < n}
        need(low == {x: y for x, y in v.items() if y < n})
        need(sorted(low.values()) == [y for y in prefix if y < n])
        need(sum(u[x] == v[x] == n for x in u.keys() & v.keys()) >= prefix.count(n))
        return (p, q)

    first = segment(line1, -5, -3, 76, DATA_886)
    second = segment(line2, -2, 2, 76, DATA_886)
    need(sorted(intervals) == sorted([first, second]))
    # Concavity from the coefficient of t^2. These checks at three
    # different arguments determine both determinant polynomials.
    need([det(line1(t)) for t in (-5, -4, -3)] == [800309, 800992, 800581])
    for t in (-2, 0, 2):
        need(det(line2(t)) - 886**2 == (t + 1) * (1201 - 571 * t))
    need(2 * 571 < 1201)
    # The other root matches 28 entries. Scale the whole matrix to
    # avoid any floating point computation of the 29th entry.
    scaled = tuple(tuple(int(571 * x) for x in row) for row in line2(F(1201, 571)))
    need(det(scaled) == 886**2 * 571**4)
    arr = spectrum(scaled, 76 * 571)
    need(arr[:14] == [571 * y for y in DATA_886[:-1]] and arr[14] == 80 * 571 - 2 * 1201)
    # One interval through observation 34.
    segment(line2, -1, 1, 78, DATA_886 + (78, 78))
    return first, second, line2(-1)


def run(prefix, grams, level, pairs):
    target = Counter(prefix)
    limit = prefix[-1]
    need(spectrum(grams[0], limit)[: len(prefix)] == list(prefix))
    states, ranks = initial(target, limit)
    points, intervals, stats = finish(states, target, prefix)
    if intervals:
        need(prefix == DATA_886)
        first, second, member = families(intervals)
        # A partly open cell of the search can meet a fixed-coordinate
        # cell at an endpoint. Keep only isolated matrices in the list.
        points = [b for b in points if b not in first + second]
        need(all(det(b) != level**2 for b in first + second))
        # Other points are integral. If one is on an interval, its
        # parameter is integral too. Compare all integral parameters.
        for b, c in (first, second):
            for t in range(b[2][3], c[2][3] + 1):
                u = tuple(
                    tuple(t if {i, j} == {2, 3} else y for j, y in enumerate(row))
                    for i, row in enumerate(b)
                )
                need(
                    all(
                        det(h) != det(u) or next(maps(h, u, 1), None) is None
                        for h in points
                    )
                )
        need(sum(det(b) == level**2 for b in points) == 2)
        need(next((u for g in grams for u in maps(g, member, 1)), None) is not None)
        # The class on the segment is included when comparing the
        # determinant slice to all three target classes.
        classes = classify(points + [member], grams, level, pairs)
        special = classes.pop()
        need(special["gram"] == member and len(special["target"]) == 1)
    else:
        classes = classify(points, grams, level, pairs)
    need(len(classes) == len(points))
    loss = sorted(Counter(c["first_mismatch"] for c in classes if not c["target"]).items())
    return dict(
        prefix=prefix,
        ranks=ranks,
        partial_rows=stats,
        points=len(points),
        intervals=intervals,
        loss=loss,
        classes=classes,
    )


def results():
    A = run(DATA_682, GRAMS, 682, 34)
    B = run(DATA_886, TRIPLE_886, 886, 27)
    C = run(DATA_886 + (78, 78, 78), TRIPLE_886, 886, 27)
    need(not A["intervals"] and A["points"] == 202 and A["loss"][-1] == (67, 1))
    need(len(B["intervals"]) == 2 and B["points"] == 10)
    need(not C["intervals"] and C["points"] == 8 and C["loss"][-1] == (53, 1))
    for group, n, last in ((A, 67, (98, 100)), (C, 53, (94, 98))):
        (rival,) = [c["gram"] for c in group["classes"] if c["first_mismatch"] == n]
        ref = GRAMS[0] if n == 67 else TRIPLE_886[0]
        group["last_pair"] = [spectrum(u, 120)[n // 2] for u in [rival, ref]]
        need(tuple(group["last_pair"]) == last, n, group["last_pair"])
    return dict(test_682=A, test_886=B, finite_886=C, segment_682=endpoints())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    out = results()
    if args.json:
        print(json.dumps(out, indent=2))
        return
    for name in ("test_682", "test_886", "finite_886"):
        c = out[name]
        print(name, "ranks", c["ranks"])
        print("Rows", c["partial_rows"])
        print("Points and intervals", c["points"], len(c["intervals"]))
        print("First different entry and isolated classes lost", c["loss"])
    print("682 segment determinants", [D for a, D in out["segment_682"]])
    print("PASS")


if __name__ == "__main__":
    main()
