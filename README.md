# ML degrees of graphical scattering equations: inequalities, 3-trees, joins, and minimal kinematics

**Author:** Patrick S J Loughran

## Abstract

Betti, Borovik, Finkel, Sturmfels and Zacovic study the scattering equations of a graph G on n vertices
and the number μ(G) of their solutions for generic kinematics
([arXiv:2511.07316v3](https://arxiv.org/abs/2511.07316v3), cited below as BBFSZ). This paper proves:

- two general inequalities, μ(G) ≥ (deg v − 2) μ(G − v) and μ(G) ≥ μ(G − e) + μ(G/e) for an edge whose
  ends have two common neighbours;
- copious graphs of treewidth at most three have μ = 1;
- Conjecture 8.3 of BBFSZ fails for inclusion-maximal graphs with μ = 1: three graphs on 8 vertices and
  three infinite families have fewer than 3n − 6 edges;
- a copious graph with μ = 1 has at most 3n − 6 edges, with equality exactly for the 3-trees. The
  dimension bound used is due to Cattani and Dickenstein
  ([arXiv:2105.00302](https://arxiv.org/abs/2105.00302), Proposition 4.17);
- Conjecture 8.7 of BBFSZ: the bipyramid on n vertices has μ = n − 4;
- Conjecture 7.1 of BBFSZ for a class of joins, using the Euler characteristic formula of Yang
  ([arXiv:2608.11487](https://arxiv.org/abs/2608.11487)).

## Contents

| Path | What it is |
|---|---|
| [paper/main.pdf](paper/main.pdf) | The manuscript (23 pages). Source in [paper/main.tex](paper/main.tex). |
| `supplement/certificates.json` | Certificates for the six graphs F4, A2, C2, F5, A3, C3 and all their one-edge extensions. |
| `supplement/verify.py` | Checker for `certificates.json`. Python standard library only. |
| `supplement/octahedron_hyperplane.py` | Exact elimination for Lemma 3.4. Needs `sympy`. |
| `supplement/prove.py` | Exact check of the hypotheses of Proposition 6.3 (three graphs on 9 vertices). Standard library only. |
| `supplement/crosscheck.py` | Gröbner basis cross-check of Proposition 6.3 over a function field. Needs `sympy`. |
| `supplement/census/` | `graph{5..9}.g6` and `census{5..9}.jsonl`: one record per graph of minimum degree at least 3. |
| `supplement/census_check.py` | Checker for the census. Standard library only. |
| `supplement/quad_search.py` | Enumeration for the equality case, n ≤ 9. Standard library only. |
| `supplement/data_rows.py` | Locates F4, A2, C2 and their extensions in the published `Data8.csv`. Needs `networkx`. |
| `supplement/recompute.m2`, `supplement/recompute.sing` | Scripts for Macaulay2 and Singular. They have not been run. |
| `logs/` | Recorded outputs of the runs reported in the manuscript. `out_check_t4_9.txt` and `out_seeds_and_errata.txt` come from scripts that are not included. |
| [SHA256SUMS.txt](SHA256SUMS.txt) | SHA-256 digests of every other file in the repository. |

## How to verify

All commands are run inside `supplement/`. Python 3.9 or later.

1. **Theorems E and F (counterexamples).**

   ```
   python verify.py certificates.json --mutate
   ```

   Expected: `PASS` for each of the 6 graphs, 8 corrupted certificates rejected, final line `ALL PASS`.
   For each graph the checker verifies:
   - a critical point over a prime field with nonzero weights, invertible Hessian and scattering matrix of
     rank `kappa + n - 3` (copious, Lemma 2.4);
   - the elimination sequence of Section 5 in exact rational arithmetic, including "exactly three pairs
     are not identically zero" at each step and the terminal condition (at most one critical point);
   - for every non-edge `e`, two distinct nondegenerate critical points of `G + e` of maximal rank over
     one weight vector (ML degree at least 2 for every graph containing `G + e`).

2. **Lemma 3.4 (octahedron on a face hyperplane).**

   ```
   python octahedron_hyperplane.py
   python octahedron_hyperplane.py --generic
   ```

   The first run prints the factorisation with one linear factor in `a`; the second, without the hyperplane
   condition, prints a quadratic factor.

3. **Proposition 6.3 (three graphs on 9 vertices).**

   ```
   python prove.py
   python crosscheck.py
   ```

   `prove.py` prints `N(G) <= 1 PROVED` for the three graphs and reports that the method does not apply
   to four control graphs with larger ML degree. `crosscheck.py` prints `CROSSCHECK PASSED`.

4. **Census, n = 5 to 9 (Table 2).**

   ```
   python census_check.py 8
   python census_check.py 9 6
   ```

   The second argument is the number of processes. The run for `n = 9` is resumable; it stores finished
   records in `census_check_9.json`. For every record the checker verifies, without using any other script:
   - `mu>=2`: both stored points are nondegenerate critical points of maximal rank and no edge is forced
     zero, so the graph is copious with ML degree at least 2;
   - `mu1`: the stored elimination sequence, replayed exactly, and a critical point of maximal rank
     constructed by the checker, so the graph is copious with ML degree 1;
   - at least `3n - 5` edges: a vertex whose deletion is copious, by constructing a point for the deletion.

   Records with status `noncopious` are counted and not checked. See "Certification status" below.

5. **Equality case, n ≤ 9 (Section 6.2).**

   ```
   python quad_search.py 8
   python quad_search.py 9 first0
   ```

   Enumerates the families of `n - 3` quadruples whose union has `3n - 6` edges and reports that every
   family with independent kinematic spaces is a 3-tree.

6. **Published rows (Table 1).** Download `Data8.csv` from the Zenodo record of BBFSZ and run

   ```
   python data_rows.py Data8.csv
   ```

## Certification status

| Claim | Status |
|---|---|
| F4, A2, C2, F5, A3, C3 are copious with ML degree 1; every proper supergraph has ML degree at least 2 | Proved; computer-checked by `verify.py` |
| The same for all F_t, A_m, C_m | Proved in Section 5 from the six checked graphs |
| Soft and collinear inequalities, 3-tree and trilateration theorems | Proved by hand (Sections 4 and 6); tested against published data |
| Bipyramid, joins | Proved by hand (Section 7); compared with published data |
| `n <= 8` census | Agrees with the published tables apart from the errata listed in Section 8 |
| `n = 9`: copious, ML degree at least 2 | Certified for each graph by stored points |
| `n = 9`: ML degree 1 | Proved for all 3,499 graphs: 3,496 by stored elimination sequences, 3 by Proposition 6.3 |
| `n = 9`: not copious, 3,982 graphs | 421 proved (forced-zero edge or too few edges). 3,561 by a randomised rank test with one-sided error: not certified |
| `n = 9`: every copious graph with at least 22 edges has a copious vertex deletion | Certified by constructed points |
| Edge bound `|G| <= 3n - 6` for ML degree 1 (Theorem R) | Proved (Section 6.1) from Huh's theorem on varieties of ML degree one and a dimension bound of Cattani and Dickenstein (arXiv:2105.00302v2, Proposition 4.17). A direct proof of that bound is included and was tested on about 565,000 matrices with no violation |
| Equality only for 3-trees (Theorem S, Section 6.2) | Proved by hand; independent of the census. Cross-check: `supplement/quad_search.py N` (standard library; `N = 9 first0` takes about 15 minutes) enumerates all families of `n - 3` quadruples with `3n - 6` edges and independent kinematic spaces for `n <= 9`; all are 3-trees |
| Smoothness of `M_G` for F5, A3, C3 | Not determined |
| Recomputation in Macaulay2 or Singular | Not done; scripts supplied |

The 3,561 uncertified verdicts matter in one way only: a graph wrongly classified as not copious would be
missing from the census. The lists of graphs with ML degree 1 and at least 2 do not depend on them.

Five records of `census/census9.jsonl` carry the field `"replaced": true`: their stored pair of points was
replaced by a pair in which both points have maximal rank.

## Checksums (SHA-256)

Graph lists (B. McKay's lists of all graphs on `n` vertices, graph6 format):

```
9481bb6227eb9eb8e3de2a9d98ba29428dce99fb640bdb8f5752914b40ddc0fb  graph5.g6
3e854c54447bbde07316b94338a0b39ddb7d2c094dd63fb8867df829fdcc8043  graph6.g6
5a878f1a46606da4733df250bf9a412d6ae0b3c73c2112e25d66ba00ae565b56  graph7.g6
546a249902101c97d3aa590f93e53366854bd0a6f405aa59bdb32d25c57f845a  graph8.g6
839f67ecc73b1f539128694badebe27adf4f0fb1ee6d0663b7ad9868100d5123  graph9.g6
```

Published tables of BBFSZ as used here: Zenodo version 2, doi:10.5281/zenodo.17629175 (all-versions DOI
10.5281/zenodo.17546339). `Data8.csv` differs between versions 1 and 2, and row numbers in the manuscript
refer to version 2. SHA-256, then MD5:

```
db580a6e035d064020b3e915315e68b3d0156fefd368ef451b596156cfd456a1  aed6f2bd9188a902eb5b8d437dfe7308  Data4.csv
3a8c91a5b8b70ab88a36d92a9fbf9edc19f887f2f397e300f39a4853d0f239c5  ec7c6bea8b51f8acf9689dcccc5946c0  Data5.csv
142ae3218567be8efe7657f788e7ad00f9025b6e1adaa35105fb78b0011d9fc1  1d676dc103794d1a50ff8f2b990898fa  Data6.csv
05edd51a3ed538059b86e0b73c535d8209928ef6db385560623d8e0b8d816250  1157f7b64dad64a64f011fadb72a1abf  Data7.csv
fdcf1e3a7cb7e9bf1374d31c5592c459769292b5f779ad64eaf2e2b232cf2457  a035c9415a708c49677daa75fddecabf  Data8.csv
```

## Building the PDF

`paper/main.tex` uses only `geometry`, `amsmath`, `amssymb` and `hyperref`. Compile with
`pdflatex main.tex` (twice). `paper/main.pdf` (23 pages) was built with MiKTeX pdflatex.

Census records (SHA-256):

```
037f845091b9a8bacf52bab86d2f813915b007b94c13a422b9f3424371247597  census5.jsonl
4fa3e0553da67d67401440a7bc302032e8c9c7f3fa902e41a531d63a290c0d4a  census6.jsonl
61647539b5e22b718edfd7cc8b1dc66de33a54b6de312edb24365886c0b59d7a  census7.jsonl
0f93d1e1badda6c1c8b7265a4a9da90231dad04fa59a27a7d6de405c2ea33374  census8.jsonl
d3c8ec651c252f6174eb92ea84bde731965c0996a0874b5936d63b1809dbac18  census9.jsonl
```

## Status

The proofs are written arguments. They are not machine-checked and have not been peer reviewed.

## AI provenance

Under my direction, AI systems assisted with the arguments, developed the proofs, wrote the verification
code and helped draft and check this paper. I take responsibility for its contents.

## Licence

- Manuscript and exposition (`paper/`, this README): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Code, certificates, census records and recorded outputs (`supplement/`, `logs/`):
  [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0).
- `supplement/census/graph{5..9}.g6` are B. McKay's lists of graphs on 5 to 9 vertices, unmodified.
