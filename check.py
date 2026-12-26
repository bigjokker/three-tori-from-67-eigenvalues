"""Start with python -I -B check.py, then add --full to run all six readers."""

import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def need(condition, message):
    if not condition:
        raise ArithmeticError(message)


def read(name, *args):
    command = [sys.executable, "-I", "-B", name + ".py", "--json", *args]
    return json.loads(subprocess.check_output(command, cwd=HERE))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    subprocess.run([sys.executable, "-I", "-B", "audit.py"], cwd=HERE, check=True)

    # Exercise each mechanism of full equality and both open cases.
    keys = (422, 459, 751, 757, 3480, 3483, 4918, 4921, 4924)
    rows = read("register", "--ids", *map(str, keys))
    bank = {row["ids"][0]: row for row in rows}
    need(tuple(bank) == keys, "group keys")
    need(bank[422]["pairs"][:4] == [22, 26, 30, 34], "first list")
    need(bank[757]["pairs"][:4] == [22, 26, 30, 36], "comparison list")
    for k, v in [(751, [3, 1, 5]), (3480, [3, 1, 64]), (3483, [6, 2, 129])]:
        need(bank[k]["model"]["seed"] == v, "graph parameters")
    for k in [3480, 3483]:
        counts = bank[k]["continuous"]
        need(counts == {"excess": 72, "0 of 8": 6, "1 of 8": 24, "2 of 8": 6}, k)
    print("PASS nine groups including both continuous cases", flush=True)

    # A second reader counts ellipsoids in the two printed rivals directly.
    sys.path.insert(0, str(HERE))
    from exceptional import shells
    from indices import det

    fixtures = [
        (422, 67, 465028, 98, 100,
         ((22, -9, -3, -4), (-9, 26, -7, -3), (-3, -7, 34, 15), (-4, -3, 15, 38))),
        (459, 53, 780388, 94, 98,
         ((22, -2, -1, -9), (-2, 26, -7, -1), (-1, -7, 38, 2), (-9, -1, 2, 42))),
    ]
    for key, k, determinant, other, expected, other_gram in fixtures:
        need(det(other_gram) == determinant, "rival determinant")
        levels = shells(other_gram, set(range(1, expected + 1)))
        rival = sorted(q for q, vectors in levels.items() for _ in vectors)
        original = [q for q in bank[key]["pairs"] for _ in range(2)]
        need(rival[:k - 1] == original[:k - 1], "earlier entries")
        need([rival[k - 1], original[k - 1]] == [other, expected], "first disagreement")
    print("PASS rivals at entries 67 and 53", flush=True)

    first = read("early")
    last = read("short")
    need([r[-1] for r in first["summary"]] == [7, 4, 3, 3, 3, 3], "volume")
    need(len(first["records"]) == 24, "early cases")
    need(Counter(c["first_mismatch"] for c in last["candidates"])
         == {37: 8, 41: 1, None: 3}, "eight")
    print("PASS 24 symbolic cases, 12 completions, three classes at 41", flush=True)
    if not args.full:
        return

    all_rows = read("register")
    need(len(all_rows) == 477 and all(r == bank[r["ids"][0]]
           for r in all_rows if r["ids"][0] in bank), "full register")
    need(sum(len(r["maps"]) for r in all_rows) == 1566, "class maps")
    print("PASS 477 triples and 1566 basis changes at 67", flush=True)

    proof = read("hearing")
    for case, n, t in [("test_682", 202, 0), ("test_886", 10, 2), ("finite_886", 8, 0)]:
        row = proof[case]
        need(row["points"] == n and len(row["intervals"]) == t, case)
    need(proof["test_682"]["loss"] == [
        [31, 101], [33, 31], [35, 25], [37, 16], [39, 4], [41, 4],
        [43, 8], [49, 6], [55, 2], [65, 1], [67, 1]], "682 counts")
    need(proof["finite_886"]["loss"] == [[37, 1], [39, 3], [53, 1]], "886 counts")
    print("PASS first finite sets of 202 and 8 classes, both volume cutoffs 29", flush=True)

    special = read("exceptional")
    need(sum(special["checks"]["coefficients"]) == 1073, "level 682")
    need(sum(special["other"]["coefficients"]) == 1101, "level 886")
    print("PASS theta bounds 192 and 222, placement tables at 682 and 886", flush=True)

    field = read("placements")
    need(len(field["positions"]) == 36, "positions")
    need([r["total"] for r in field["tests"]] == [36, 216, 432, 216, 1296], "ranges")
    print("PASS graph placements at 3, 7 and 13", flush=True)


if __name__ == "__main__":
    main()
