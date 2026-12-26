# Three isospectral flat tori from 67 eigenvalues

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25661421.svg)](https://doi.org/10.5281/zenodo.25661421)

**bigjokker · Version 1.0.0 · 26 December 2026**

A listener hears a list of pitches, including repetitions. Which four-dimensional flat tori could have produced it? We start with 477 specific lists. For **each** of them the first 67 positive Laplace eigenvalues leave exactly three possible tori up to isometry. Those three agree on the entire spectrum. A fourth shape in one example agrees through entry 66.

[Read the paper](paper.pdf) · [Read the placement companion](placing.pdf) · [Check the computations](VERIFY.md) · [See the sources and limits](SOURCES.md)

## What is being recovered?

The listener knows the dimension. The listener has no promise of a recorded shape, an integral Gram matrix or a given volume. Frequencies start after the zero eigenvalue. Both signs of a frequency vector contribute. Numerically we divide all eigenvalues by the same factor $4\pi^2$.

The much easier question of telling the **477 lists apart from each other** needs only seven entries, even after normalizing each list by its first entry. The sharp uniform bound of 67 is for the inverse question with all real competitors. It is a statement about these 477 inputs. It gives no bound for other spectra. For group 422 a fourth torus with a different volume agrees with the first 66 entries; section 2 of [VERIFY](VERIFY.md) checks this by hand.

## Three ways to listen

For three examples the paper determines every threshold in the table. “Finite” means that only finitely many isometry classes remain. The last two columns require exactly the three classes sharing the full list. Every column allows all real flat metrics as rivals. Only the middle column is told the volume, which amounts to being told det G.

| Input | Finite | Three, with volume | Three, by sound alone |
|---|---:|---:|---:|
| [Group 422](paper.pdf#page=15) | 29 | 29 | 67 |
| [Group 459](paper.pdf#page=16) | 35 | 29 | 53 |
| [Eisenstein graphs with α ≥ 128β, β ≥ 128γ > 0](paper.pdf#page=18) | 29 | 29 | 41 |

In the first row the 29th entry leaves **202** possible classes. Telling the listener the volume at that point removes 199 of them. One entry earlier a real metric with the right volume still agrees, and it is irrational. In the second row the same observation still leaves two whole intervals of possibilities until further information is supplied.

## Can the three lattices fit together?

The [companion](placing.pdf) asks for representatives in a common Euclidean space. For group 422 each pair can be placed with intersection index seven, but the three sevens are incompatible. The best maximum is nine. Minimizing the index of the common intersection instead leads to three elevens. The note also gives an exact count of all simultaneous placements in an infinite family.

## Try a short test

Use Python 3.11 or later from the directory of an extracted copy. No package installation, solver or network connection is needed.

```sh
python -I -B check.py
python -I -B check.py --full
```

The first command checks the file hashes, selected groups, both last rivals and the varying family. The second also runs every registered triple, the real-parameter recovery calculations, both modular coefficient checks and the placement tests. For a hand calculation start with the [last rival](paper.pdf#page=11) or the [count at three](placing.pdf#page=9).

The package contains the [paper source](paper.tex), [companion source](placing.tex), all ten input files from the [earlier register](https://doi.org/10.5281/zenodo.25095734), the programs, [SHA-256 list](SHA256SUMS), [citation metadata](CITATION.cff) and [licenses](LICENSE.md).

AI systems assisted with the mathematics, programming, writing and internal checks. This edition has no independent human referee report.
