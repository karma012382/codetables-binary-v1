# New bounds for binary linear codes over GF(2): data and exact verification

Status: **v1.0**

This archive publishes **10141** improved minimum-distance bounds for binary linear codes over GF(2) (lengths n <= 256), independently verified in exact arithmetic using only Python's standard library.

## Summary of results

| Component | Count | Details |
|---|---:|---|
| Explicit binary lower bounds | 1587 | 204 RREF generator matrices (1,549 new and 38 updated cells) |
| Exact rational LP upper bounds | 8554 | 8549 even-weight Delsarte LP + 14 linear-only two-branch certificates |
| **Total improved bounds** | **10141** | **0** contradictions across all 13575198 lower-upper pairs |

## Two-sided interval squeeze

| Field | Cells touched | Lower side | Upper side | Both sides | Total squeeze | Mean squeeze | Largest single squeeze | Contradictions |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| GF(2) | 8703 | 1587 | 8554 | 1438 | 24418 | 2.806 | 10 at [228, 69] | 0 |

## Linear-only two-branch binary upper bounds (14 cells)

For these 14 binary cells, exact rational certificates split on whether the all-one codeword belongs to the even-weight code and prove both linear programs infeasible, strictly improving upon the even-weight Delsarte LP bound:

| Cell [n, k] | Public table upper bound | Even-weight LP bound | Two-branch bound |
|---|---:|---:|---:|
| [85, 37] | 23 | - | 22 |
| [86, 37] | 24 | - | 23 |
| [105, 51] | 25 | - | 24 |
| [106, 51] | 26 | - | 25 |
| [163, 44] | 56 | 55 | 54 |
| [164, 44] | 56 | - | 55 |
| [195, 83] | 52 | 49 | 48 |
| [196, 83] | 52 | 50 | 49 |
| [215, 73] | 66 | 63 | 62 |
| [216, 73] | 67 | 64 | 63 |
| [233, 113] | 53 | 51 | 50 |
| [234, 113] | 54 | 52 | 51 |
| [235, 71] | 76 | 73 | 72 |
| [236, 71] | 76 | 74 | 73 |

## Verify everything (one line, Python standard library only)

    python verify_all.py

The last line must read `BAD = 0`. It checks every SHA-256 checksum, every rational LP certificate, every RREF generator matrix and derived recipe, all 13575198 lower-upper dominance pairs, and both quick checks in about 10 to 15 seconds.

## Quick checks

Exact rational LP certificates (under 0.2 seconds):

    python quickcheck/lp_quickcheck.py

- [256, 49]_2: upper bound 100 -> 94 (binary_even)
- [256, 52]_2: upper bound 98 -> 92 (binary_even)
- [85, 37]_2: upper bound 23 -> 22 (linear_branch)
- [163, 44]_2: upper bound 56 -> 54 (linear_branch)
- [233, 113]_2: upper bound 53 -> 50 (linear_branch)
- [235, 71]_2: upper bound 76 -> 72 (linear_branch)

Magma, in a web browser: open the free Magma Online Calculator at https://magma-maths.org/calc/, paste the whole file `quickcheck/magma_online_binary.m` (35734 bytes, well below the online input limit), and press Submit. Every matrix matches `magma/verify_binary_mothers.m` entry for entry:

- M148 [234, 16, 104] over GF(2)
- M083 [204, 20, 82] over GF(2)
- M118 [219, 19, 90] over GF(2)
- M001 [144, 37, 40] over GF(2)

## Archive layout

- `lower_bounds/`: `binary_tier_a.tsv`, `binary_tier_b.tsv`, `binary_update.tsv`
- `magma/`: `verify_binary_mothers.m` (204 RREF generator matrices and 1,549 derived recipes)
- `lp/`: `certificates/binary_even.jsonl.gz`, `certificates/linear_branch.jsonl.gz`, `final_bounds.tsv`, `STATUS.json`, `verify_all_lp_bounds.py`
- `quickcheck/`: `lp_quickcheck.py` (6 representative exact binary LP certificates) and `magma_online_binary.m` (4 representative mothers)
- `summary.json`: machine-readable summary counts
- `verify_all.py`: one-command complete verifier
- `MASTER_CHECKSUMS.sha256`: SHA-256 of every file in the release

## Citation and license

See `CITATION.cff` (version `1.0.0`, author `KangSu Kim`). Data: CC BY 4.0. Verification code: MIT License (see `LICENSE`).

If you build on these results, please cite this release and let us know: https://thebenchmarque.com/karma-research#krForm
