# What the causal set action measures at a spacetime boundary

Curved two-dimensional regions, kinked and tangent joints, and timelike walls.

Author: Anonymous. Text CC0-1.0; code MIT. Unrefereed research candidate.

DOI: [10.5281/zenodo.24749935](https://doi.org/10.5281/zenodo.24749935) (this version, 0.1.0-candidate; all versions:
[10.5281/zenodo.24749934](https://doi.org/10.5281/zenodo.24749934)). Code: https://github.com/ipitchford/causal-set-action-boundary-joints.
Evidence Press page: https://evidencepress.org/releases/causal-set-action-boundary-joints/

## What this is about

Causal set theory treats spacetime at the smallest scales as a scatter of events together with the knowledge of which
event can influence which. To test the idea, physicists scatter points at random through a known spacetime (a Poisson
"sprinkling" of density lambda), keep only the cause-and-effect order between them, and ask whether that order "knows"
the geometry it came from. The key quantity is the Benincasa-Dowker-Glaser (BDG) action, a signed count of pairs of
events with 0, 1 or 2 events between them. In a sum over histories, the action decides which discrete universes dominate.

In two dimensions the bulk curvature term of the action is almost topological, so what the action records at boundaries
and corners is most of the story. For a flat causal diamond the answer was known: one unit per corner. In 2025 Dowker,
Liu and Lloyd-Jones found from flat examples that a corner (joint) between two spacelike edges contributes coth of the
Lorentzian angle instead, and conjectured a general formula (their Eq. 67). They also found that timelike edges make the
action grow like the square root of the density.

## What is shown

All results are for two-dimensional regions in one double-null chart, ds^2 = -2 f(u,v) du dv, with f > 0 smooth but
otherwise arbitrary.

- **Finite-angle joints.** The coth-angle formula holds for every lens-shaped region bounded by one past and one future
  spacelike face that are piecewise smooth and meet transversally at two joints: the mean action tends to half the
  integrated scalar curvature plus coth(theta) at each joint, with error of order log(lambda)/lambda, and this order is
  attained. Kinks inside a face add nothing, so the class contains the flat lozenges and triangles from which the
  conjecture was guessed. Null rectangles give the known value one per joint. (Theorems 1 and 2, Proposition 1.)
- **Tangent joints.** When the two faces meet with a common tangent and contact of order m >= 2, the mean action grows
  like lambda^((m-1)/(2m)) with an explicit positive coefficient: lambda^(1/4) for quadratic contact, with coefficient
  2.2720 in an exact flat family with quadratic contact at both joints. A second exactly solvable family shows how a small opening angle cuts
  the growth off, and edges that touch to infinite order can give different laws even though every derivative agrees.
  (Theorems 3 and 4, Proposition 2.)
- **Timelike walls.** For two timelike walls closed by null end caps, counting interval points outside the region (the
  "embedded" regime), the mean action is sqrt(pi/8) x lambda^(1/2) x proper time plus the curvature term, with no net
  contribution from the four corners; in flat space the next term penalises accelerating walls. (Theorem 5,
  Proposition 3.)
- **One sample is enough.** A variance bound for the smeared action shows that one dense random sample recovers these
  limits at an intermediate smearing scale. (Theorem 6, Corollary 1.)

Credit: Dowker, Liu and Lloyd-Jones (the conjecture, the flat examples, the coefficient sqrt(pi/8) and the use of
smearing); Benincasa, Dowker and Schmitzer and Buck, Dowker, Jubb and Surya (the flat diamond and joint-volume results);
Sorkin (smearing and Lorentzian angles).

Limits: two dimensions and one double-null chart only (this chart order equals the true causal order under the convexity
condition of Lemma 1). Faces with null pieces other than null rectangles, joints between null and spacelike faces, the
individual corner terms of timelike walls and the "isolated" regime (outside points removed) are open. The variance bound
is not sharp and says nothing about the unsmeared action. The quadrature tables are floating-point values; the quoted
closed-form constants are interval-certified. Assurance is internal AI-assisted review and computation only (see
`REVIEW_SUMMARY.md`), not peer review.

## Files

- `manuscript.tex`, `manuscript.pdf`, figure `boundaries.pdf`: the paper (build: `pdflatex manuscript.tex` twice).
- `code/`: the checks (below); `results/`: their archived outputs; `requirements.txt`: pinned packages.
- Records: `AI_INDEX.md` (machine-oriented map of claims and evidence), `REVIEW_SUMMARY.md` (internal review),
  `RESEARCH_GATES.json` (positioning, searches, sources and limitations), `REPLAY_RECEIPT.md` and `ENVIRONMENT.txt`
  (release replay and comparison policy), `CITATION.cff`, `LICENSE.md`, `MANIFEST.sha256`; CI in
  `.github/workflows/replay.yml`; comparison tool `tools/compare_outputs.py`.

## Reproduce (a few minutes on one CPU)

From the package root, with uv:

    RUN() { uv run --python 3.11 --with numpy==2.3.5 --with scipy==1.17.0 --with matplotlib==3.10.7 --with mpmath==1.3.0 --with python-flint==0.7.1 python3 -I -B -O "$@"; }
    RUN code/certify_constants.py --output results/constants.json > results/certify_constants.txt   # "ALL CHECKS PASSED"
    RUN code/kink_check.py --densities 1024 4096 16384 65536 262144 > results/kink_check.txt
    RUN code/strip_check.py > results/strip_check.txt                                               # "strip_check: PASSED"
    RUN code/check.py --order 20 > results/quadrature-20.txt
    RUN code/check.py --order 30 > results/quadrature-30.txt
    RUN code/check.py --order 18 --case lens --densities 4096 16384 65536 > results/lens-18.txt
    RUN code/check.py --order 26 --case lens --densities 4096 16384 65536 > results/lens-26.txt
    RUN code/tangency_check.py > results/tangency.txt
    RUN code/flat_contact.py > results/flat_contact.csv
    RUN code/wall_acceleration.py > results/wall-acceleration.txt
    RUN code/sampling_check.py > results/sampling.txt
    RUN code/figures.py      # redraws boundaries.pdf (Figure 1)

Every script exits non-zero on any failed check (the checks are explicit, not `assert` statements, so they also run
under `-O`). `certify_constants.py` certifies the quoted closed-form constants with ball arithmetic (Arb, via
python-flint) or exact rationals. The other programs are deterministic floating-point quadrature at finite density,
plus one seeded sampling check; they test the theorems numerically, and the asymptotic statements rest on the proofs.

Comparison policy (also in CI, `ENVIRONMENT.txt` and `REPLAY_RECEIPT.md`): regenerated outputs are compared with
`results/` by `tools/compare_outputs.py`. The certificate outputs (`constants.json`, `certify_constants.txt`), the
multiple-precision strip check and the seeded sampling check must match byte for byte. The floating-point quadrature
outputs may differ across platforms in trailing digits, so each has a declared tolerance on |x - y| / max(1, |x|):
quadrature and lens tables 1e-6, kinked-lens table 5e-4, wall acceleration 1e-6, tangency and flat contact 1e-8, each
below the precision quoted in the paper; labels and integers are compared exactly. No output prints interpreter,
environment or timing fields (`results/interpreter.txt` and `results/exit_codes.txt` record the archived run and are not
compared). The macOS release replay matched every file byte for byte.
