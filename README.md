# Cyclic Latin squares, ring walks and difference profiles

Archived version: [doi:10.5281/zenodo.25810748](https://doi.org/10.5281/zenodo.25810748).

For a permutation `pi = (pi_1, ..., pi_n)` of `Z_n = {0, ..., n-1}` let `L_pi` be the Latin square with entries
`L_pi(i, c) = (pi_i + c) mod n` (the rows of the cyclic Latin square, reordered). Count the ascents in every
column read downwards and let `Sigma(L_pi)` be their total; `T_n^c(m)` is the number of `pi` with `Sigma = m`.
Read as a walk on the ring `Z_n`, `pi` has directed differences `delta_j = pi_{j+1} - pi_j (mod n)`; its *profile*
records how often each difference occurs, and `D_n(m)` counts the permutations with profile `m`. Profiles with
every difference once are sequencings of `Z_n`; *balanced* profiles are those in which `delta` and `n - delta`
together occur twice (the diameter once).

`cyclic_sequencing_counts.py` recomputes all of the following by exhaustive enumeration and prints `PASS` or
`FAIL` for each item.

## What the script checks

| claim | range checked |
|---|---|
| `Sigma = n(n-1) - sum delta_j = n asc(pi) + pi(1) - pi(n)` | every permutation, `n <= 8` |
| `n` divides every `D_n(m)` | every permutation, `n <= 8` |
| the rows `T_n^c(n-1), ..., T_n^c((n-1)^2)` | `n <= 10` |
| support sizes `R_n` = 1, 1, 2, 5, 16, 59, 234, 979, 4258, 18119, 75050 | `n <= 11` |
| reversal symmetry, `n | T_n^c(m)`, total `n!`, boundary values `T(n-1) = n`, `T(n) = 0`, `T(n+1) = n` | `n <= 11` |
| invariance of `D_n` under multiplication by units; endpoint congruence, coset bound and generation on every realizable profile | `n <= 11` |
| the lists of nonzero profiles for `n = 4, 5` and the 59 profiles for `n = 6` grouped by `Sigma` | |
| one step size: `D_n = n` iff `gcd(delta, n) = 1`; two step sizes `a`, `b` with `d = gcd(a, n) >= 2`: `n` iff `gcd(b mod d, d) = 1` | `n <= 11` |
| sequencing counts 2, 8, 24, 192, 2880, 46272 (OEIS A141598, A141599) and 0 for odd `n` | `n <= 12` |
| balanced profiles: `3^h`, the number `Z_n` failing the endpoint congruence, the number realizable, and the exceptions (two at `n = 6`, six at `n = 7`, none otherwise) | `n <= 14` |
| the values of `D_n` on balanced profiles | `n = 5..8` |
| the congruence of `sum delta m_delta` on balanced profiles | `n <= 16` |
| Williams orderings with signs: 2, 4, 2, 6, 2 sign patterns give a ring walk | `n = 5, 7, 9, 11, 13` |
| column-ascent vectors: the cyclic counts for `n = 4, 5` and the two vectors for `n = 6`; invariance under cyclic shifts | |
| the rows `T_n(m)` over all Latin squares (12, 576 and 161280 squares) and the full counts for `n = 4` | `n <= 5` |
| endpoint-refined Eulerian numbers `E(n, j, a, b)`: the insertion recursion, the explicit inclusion-exclusion formula, the two boundary marginals, `n!/(n-1)` permutations per nonzero residue of `Sigma`, and every row `T_n^c` from the formula | `n <= 8`; rows `n <= 10` |

A remark one might expect, that for `n <= 5` the cyclic count of a column-ascent vector depends only on the
multiset of its entries, does not hold for `n = 4`: `(1,1,2,2)` occurs twice and `(1,2,1,2)` never. The script
prints this as an `INFO` line; the counts themselves are invariant only under cyclic shifts of the columns.

Not rerun here: `R_12`, the sequencing count for `n = 14`, and the balanced profiles for `n = 16`. The balanced
profiles for `n = 15` (145 failing the congruence, 2042 realizable, no exceptions) were checked once with the same
code, in about four minutes, and are left out of the default run.

## Running

```bash
python3 cyclic_sequencing_counts.py          # all checks, about 70 seconds
python3 cyclic_sequencing_counts.py --quick  # smaller ranges, under a second
python3 -m unittest discover -s tests        # unit tests (they run the quick checks)
```

Python 3.8 or later, standard library only. The exit status is 0 exactly when every check passes. The output of a
full run is in `RESULTS.txt`.

## The game

The research game StepRing at https://stepring.arith.land asks players to walk around a ring of `n` points with
prescribed step lengths; its sequencing levels (including the impossible odd one), its balanced-profile levels
(including the exceptions at `n = 6` and `n = 7`) and its Latin-square totals rely on the values recomputed here.

## License

MIT. See `LICENSE`.
