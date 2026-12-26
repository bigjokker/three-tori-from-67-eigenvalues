# How to verify the paper

Use the folder containing [check.py](check.py) as the current directory. Keep the subdirectories when extracting the archive. Python 3.11 or later is sufficient. No third-party library, compiler, network access, external solver or unpublished database is required for the mathematical calculations. On Windows `py -3.11` can replace `python`.

## 1. The short route

```sh
python -I -B check.py
python -I -B check.py --full
```

The short route gives the first four lines below. The full run gives all eight. A failed test exits with a nonzero status. The scripts use exact integer or rational arithmetic and write to standard output. They do not change their inputs.

```text
PASS 31 file hashes
PASS nine groups including both continuous cases
PASS rivals at entries 67 and 53
PASS 24 symbolic cases, 12 completions, three classes at 41
PASS 477 triples and 1566 basis changes at 67
PASS first finite sets of 202 and 8 classes, both volume cutoffs 29
PASS theta bounds 192 and 222, placement tables at 682 and 886
PASS graph placements at 3, 7 and 13
```

The first line checks [SHA256SUMS](SHA256SUMS) with [audit.py](audit.py). It covers the 31 payloads, including the two PDFs and the ten data files. It does not authenticate a source or check the mathematics. It checks the listed files only, so a file added to the folder is not reported. Run the individual programs below if working with edited sources.

## 2. A hand-checkable rival

On [page 11](paper.pdf#page=11) take the printed rival and the first matrix of the 682 row on [page 7](paper.pdf#page=7). For either Gram, a vector of squared length at most 100 satisfies $x_i^2\le100(G^{-1})_{ii}$ by Cauchy–Schwarz. Loop over the four bounded integer coordinates, discard zero and order the squared lengths. Keep every copy, including both signs. The first 66 numbers agree. The 67th is 98 for the rival and 100 for the triple. The determinants are 465028 and $682^2=465124$. This proves failure at 66. To prove sufficiency at 67 one has to rule out every other real metric.

## 3. The uniform theorem

```sh
python -I -B register.py --ids 422 459 751 757 3480 3483 4918 4921 4924
python -I -B register.py
python -I -B exceptional.py
```

[register.py](register.py) verifies the original files, extracts the groups and reconstructs Grams from the first 67 entries. In a selected run give the least ID of each requested triple. The full run must give these results.

```text
477 triples {'graph': 472, 'modular': 2, 'Conway-Sloane': 3}
Rows in ranks 2,3,4 [1442, 1808, 1566]
Distinct at 1, 3, 5, 7 [267, 458, 474, 477] after scaling [1, 453, 473, 477]
Distinct registered lists by observation 7
3480 {'excess': 72, '1 of 8': 24, '2 of 8': 6, '0 of 8': 6}
3483 {'excess': 72, '1 of 8': 24, '2 of 8': 6, '0 of 8': 6}
PASS
```

Add `--json` to any of these calculations for detailed data. In `register.py`, each row contains the three IDs, an identification of the model, 34 antipodal pairs, the retained row counts by rank, any necessary real-variable exclusions and a list of congruences. In `maps`, each record $[F,j,U]$ certifies $F=U^tG_jU$ for the zero-based member $j$. In the graph model the maps instead take the indicated graph Gram to the stored Gram. The three models are explained on [pages 4–7](paper.pdf#page=4).

**Data conventions.** IDs are zero based across the ten files in their numerical order. Edge records occur only in steps 3 to 10. Each is `[a, b, label]`: two IDs and a census label, possibly empty, that this proof does not use. There are 3,310 distinct edges, used only to form the groups. A stored Gram $G$ is the Gram matrix of a basis of the frequency lattice $L$, so the eigenvalues of $\mathbb R^4/L^*$ divided by $4\pi^2$ are the numbers $G[x]$ for nonzero integral $x$, counted with both signs. The normalizations used later are as follows.

| Quantity | Value on a vector | Where |
|---|---|---|
| Register Gram $G$, graph Gram $F_i$ | $G[x]$; $F_i[x]=2(aA+bB+cC)$ | data files, Sections 4–17 |
| Theta exponent | $G[x]/2$ | Section 7, `exceptional.py` |
| Varying family | $Q=\alpha S+\beta B+\gamma C$, half the graph Gram | Sections 18–25, `early.py`, `short.py` |
| Matrices in the JSON of `early.py` and `short.py` | $2Q$ | `twice_gram` |

The register script identifies the two exceptional triples by their **literal matrices**. The proof that their complete lists agree also needs [exceptional.py](exceptional.py) and the modular argument on [page 7](paper.pdf#page=7). The equal coefficient arrays have 1,073 and 1,101 vectors through exponents 192 and 222 respectively, including zero: all $x$ with $G[x]\le384$ and $G[x]\le444$, both signs counted.

## 4. Earlier cutoffs and the varying family

```sh
python -I -B hearing.py
python -I -B early.py
python -I -B short.py
```

- [hearing.py](hearing.py) uses the real-variable argument on [pages 12–14](paper.pdf#page=12). For 682 the 29th observation leaves 202 isolated classes. For 886 it leaves ten isolated classes and two intervals. Its row counts `tried` and `after_counts` depend on the order of enumeration; the point outputs, intervals and classes do not. At entry 35 there are eight isolated classes. The JSON fields `loss` count only isolated classes lost at each later entry. The endpoint matrices in `intervals` specify whole closed intervals, with linear interpolation. In `classes` a target member is numbered from one, in the printed order.
- [early.py](early.py) certifies all parameter inequalities used on [pages 21–24](paper.pdf#page=21). Each of the 24 cases has six stages. An endpoint $[u,v]$ means $u\beta+v\gamma$. A point has equal endpoints. The counts with the determinant prescribed at entries 25, 27 and 29 are seven, four and three.
- [short.py](short.py) checks the twelve remaining choices at 35 against the graph labels and computes the matching bases. The actual lengths printed at the end use $R=128$. Try `python -I -B short.py --R 1000` to change the integral example. The reported matrices in its JSON are **twice** ordinary squared-length Grams. The proof for varying real weights uses the symbolic label bounds.

## 5. The placement companion

```sh
python -I -B placements.py
python -I -B exceptional.py --json
```

[placements.py](placements.py) verifies the 36 choices at three and also tries split factors over seven and thirteen. For exponent ranges $(0,0),(1,0),(2,0),(0,1),(1,1)$ the numbers of configurations are 36, 216, 432, 216 and 1,296. In the JSON field `tests` each count row is `[[d01, d02, d12], lower, upper, count]` with $L_0$ as anchor. For exponents $(1,0)$ the edges `[147, 147, 3]` occur in 8 + 8 placements, the example in the companion. The argument in [the companion](placing.pdf#page=10) proves the formula for all split primes.

[exceptional.py](exceptional.py) also lists all small-index positions for the two individual triples. In each `joined` row, the tuple lists the opposite edge, lower index and upper index. This is followed by the count and one pair of zero-based references into the two placement lists from the first lattice. Matrix numerators use the stated denominator. [indices.py](indices.py) computes indices by integer row operations. The placement test compares sample results with maximal minors.

## 6. Rebuilding the PDFs

Copy [paper.tex](paper.tex) and [placing.tex](placing.tex) to an empty directory. Build with `tectonic paper.tex` and `tectonic placing.tex`. The reference build uses Tectonic 0.17.0, UTC and `SOURCE_DATE_EPOCH=1798243200`. Use `--only-cached --keep-logs` for an offline rebuild if the TeX bundle is already cached. Fonts, timestamps and engine versions can change PDF bytes. The mathematical programs do not use either PDF as input.
