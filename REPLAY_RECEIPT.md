# Replay receipt (release 0.1.0-candidate, 2 December 2026)

Replayed by the Evidence Press publication agent from a fresh copy of the approved candidate (before the DOI line was
added to the title page; code and results are byte-identical to the shipped files), working directory = package root, on
one CPU of a macOS arm64 host. Environment and comparison policy: `ENVIRONMENT.txt`.
Interpreter printed inside the run: CPython 3.11.14 (uv-managed); numpy 2.3.5, scipy 1.17.0, mpmath 1.3.0,
python-flint 0.7.1, matplotlib 3.10.7.

| Run (`python3 -I -B -O`) | Exit | Comparison with `results/` |
|---|---|---|
| `code/certify_constants.py --output constants.json > certify_constants.txt` | 0 | both byte-identical (ALL CHECKS PASSED) |
| `code/kink_check.py --densities 1024 4096 16384 65536 262144 > kink_check.txt` | 0 | byte-identical |
| `code/strip_check.py > strip_check.txt` | 0 | byte-identical (strip_check: PASSED) |
| `code/check.py --order 20 > quadrature-20.txt` | 0 | byte-identical |
| `code/check.py --order 30 > quadrature-30.txt` | 0 | byte-identical |
| `code/check.py --order 18 --case lens --densities 4096 16384 65536 > lens-18.txt` | 0 | byte-identical |
| `code/check.py --order 26 --case lens --densities 4096 16384 65536 > lens-26.txt` | 0 | byte-identical |
| `code/tangency_check.py > tangency.txt` | 0 | byte-identical |
| `code/flat_contact.py > flat_contact.csv` | 0 | byte-identical |
| `code/wall_acceleration.py > wall-acceleration.txt` | 0 | byte-identical |
| `code/sampling_check.py > sampling.txt` | 0 | byte-identical |

Negative controls (copies of the programs, each with one exact change; run under `-O`):

| Change | Result |
|---|---|
| `certify_constants.py`: quoted coefficient `2.27201407718` -> `2.27201407818` | exit 1, `FAILED: ['2 K_j, m=2']` |
| `strip_check.py`: acceptance tolerance `1e-2` -> `1e-9` | exit 1, `strip_check: FAILED` |
| `tools/compare_outputs.py`: one quadrature-table value changed by 1e-5 (CI) | exit 1, `COMPARISON FAILED` |

The comparison policy is byte-for-byte for the certificate, strip and sampling outputs, with declared per-file
tolerances only for floating-point quadrature tables if a platform prints them differently. The figure was not
regenerated; the shipped figure is the approved one. This is a producer replay, not independent reproduction.
