# Sources, data and scope

## Inputs

The ten JSON files under `data/register_deltas/` are unchanged copies of the project data in **bigjokker, Rank-four isospectral census: exact two-class fibres for 909 named spectra**, version 2026-12-11, [Zenodo](https://doi.org/10.5281/zenodo.25095734), [GitHub tree at the recorded commit](https://github.com/bigjokker/rank4-isospectral-census/tree/884c295641d18c16b7dab9185e4ddcbaff492ae2/data/register_deltas). The original data use [CC BY 4.0](LICENSES/CC-BY-4.0.txt). The list in [register.py](register.py) gives the ten exact byte digests. [SHA256SUMS](SHA256SUMS) independently covers the package.

Concatenate the `grams` arrays in numerical file order. The `first_id` fields start at zero. An edge record `[a, b, label]` contains two IDs and a census label, possibly empty, which this proof does not need. Edge records occur only in steps 3 to 10. The program checks 5,189 vertices and 3,310 distinct undirected edges. The components are 1,879 pairs and 477 triples. We use the **triples only**. A group label is the least ID in that component. The original file names are retained to allow byte comparison.

This use of the data does not rely on a previous proof that a connected component contains all the possible lattices. The edges specify candidate inputs. Congruences to graph models, two-pair identities and modular forms prove equality of complete series. A separate enumeration proves recovery from 67 entries for every input triple. No claim of completeness of the register as a search for examples is made. Thus only the matrices and their grouping come from the public data. The equality of complete spectra for the 477 triples, the recovery theorem, the sharp thresholds and the placement counts are proved in this edition.

## Relation to earlier results

- The graph matrices and their interpretation come from [Exactly three theta mates for a family of rank-four lattices](https://doi.org/10.5281/zenodo.23853936) and [Indecomposable isospectral lattice triples in every dimension at least four](https://doi.org/10.5281/zenodo.25068466). These are earlier works of bigjokker. To compare formulas, the graph Gram in the register normalization represents twice the squared length in the varying family of the present paper.
- The two row lattices in the overlap calculation are the pair of [Conway and Sloane, Theorem 1](https://doi.org/10.1155/S1073792892000102), with common rescaling. The paper gives a coordinate sign proof of the identity.
- The proof for groups 422 and 459 uses the classical modular transformation theorem for even integral lattices and the valence bound, as described in [Zagier's chapter in The 1-2-3 of Modular Forms](https://doi.org/10.1007/978-3-540-74119-0). The calculations use the exponent $G[x]/2$. Elsewhere the ordinary divided eigenvalues are $G[x]$.
- For the geometry and the convention of dual lattices see [Nilsson, Rowlett and Rydell](https://doi.org/10.1090/bull/1770).

## Limits of the results

The additional 41-entry bound is proved for the stated range of weights. The full placement count at every index uses rationally independent parameters. The last page of the companion gives a bounded statement for dependent weights. A count of placements distinguishes possible simultaneous images of the same three named lattices. It does not create more isometry classes of tori.

The programs reproduce the finite calculations. They require the mathematical reductions established in the texts. AI systems assisted with the mathematics, programming, writing and internal checks, including exploratory calculations, proof development and internal challenges. This edition has no independent human referee report.
