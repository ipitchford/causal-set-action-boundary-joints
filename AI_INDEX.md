# AI index: What the causal set action measures at a spacetime boundary (v0.1.0-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) ("What
this is about") and the paper [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex); Section 1
states the problem, why it matters, what was known, what is new, the method and a roadmap; Section 7 reports the
numerical checks and certified constants; Section 8 discusses physical scope, open problems and the AI-use statement).
Figure 1: [boundaries.pdf](boundaries.pdf). DOI 10.5281/zenodo.24749935 (concept 10.5281/zenodo.24749934).
Status: unrefereed candidate; internal AI-assisted review (Claude review panel; Codex gpt-6-astra adversarial review and
proof audit), interval-certified constants, floating-point finite-density checks and clean replays only.

## Notation

Two-dimensional double-null chart ds^2 = -2 f(u,v) du dv, f > 0 smooth, dV = f du dv, R = 2 f^{-1} d_u d_v log f.
Poisson sprinkling of numerical density lambda; product order x <= y iff u_x <= u_y and v_x <= v_y (Lemma 1: equal to
the ambient causal order when the chart's product domain is causally convex). BDG action in 2D:
S = 2 (N - 2 N_0 + 4 N_1 - 2 N_2), N_j = number of ordered pairs with exactly j elements strictly between them.
Lens: region between a past and a future spacelike face meeting at two joints; joint angle theta_j is the Lorentzian
angle between the face tangents (Sorkin); coth(theta) = 1 for a null joint. Conjecture of Dowker-Liu-Lloyd-Jones (DLL,
CQG 42 (2025) 205006, Eq. (67) of arXiv:2501.00139v2): lim E S = (1/2) int R dV + sum_joints coth(theta_j).
Contact of order m at a joint: r(a+x) - l(a+x) = c x^m + O(x^{m+1}); delta = (m-1)/(2m). Embedded regime: interval
points outside D are counted (DLL Sec. 2.4); isolated regime: they are removed. T: total proper time of the two walls;
H_D = (1/2) int_D R dV. Smeared action S_{rho,K} = E[S(Y) | X] for independent thinning of a density-rho sprinkling
X to density K (Sorkin; DLL Eqs. (16)-(17)). Z(s): geometric zeta function (Mellin transform in the density).

## Claims and where they are proved

| ID | Claim | Location | Status / dependence |
|---|---|---|---|
| ORDER | Causally convex product chart: product order = ambient causal order; intervals are coordinate rectangles | Lemma 1 | written proof |
| MELLIN | Mean action as a contour integral of Z(s) times the transformed kernel W-hat(s); Z meromorphic on Re s > 0 with at most double poles at integers; W-hat(3/2) = sqrt(pi)/8, W-hat(5/2) = -9 sqrt(pi)/16, W-hat(3) = -4, W-hat'(3) = 4 gamma - 12 | Section 2, Lemma 2 | written proof; constants certified (`certify_constants.py`, Arb balls of radius < 1e-59) |
| LENS | Null rectangle or spacelike lens: E S = (1/2) int R dV + J_D + O(log(lambda)/lambda), J_D = 2 (null rectangle) or coth(theta_a) + coth(theta_b) | Theorem 1 | written proof; curved diamond limit 2 + log 2 = 2.693147 and lens limit 4.116719 (certified), finite-density tables in `results/quadrature-20.txt`, `quadrature-30.txt`, `lens-18.txt`, `lens-26.txt` (floating point; orders agree within 1e-7) |
| KINK | Kinks inside either face add nothing; same error order; covers DLL's flat lozenges and spacelike triangles for any smooth positive f | Theorem 2, Remark 1 | written proof; `kink_check.py` curved kinked lens: 4.1262 ... 4.1410 at lambda = 1024 ... 262144 toward the certified limit 4.1415164 (floating point) |
| CORR | First correction (-8 D_3 log(lambda) + 8 C_3 + (24 - 8 gamma) D_3)/lambda; log term present for f = 1 + eta u v, small eta != 0, so the error order is attained | Proposition 1 | written proof |
| CUSP | Tangential joint with contact order m >= 2: E S = K_j lambda^((m-1)/(2m)) + lower order, explicit K_j > 0 | Theorem 3 | written proof; flat family: two-joint coefficient 2 K_j = 2.2720140772 (m = 2), 1.5948248162 (m = 3), 1.2333327710 (m = 4), certified; Mellin ratios 2.51963145, 2.31292973, 2.27602329 at lambda = 1e5, 1e8, 1e12 and direct mean 44.80608725 at 1e5 (`tangency_check.py`, floating point) |
| CROSS | Crossover family F_eps = G^m + eps G: E S / lambda^delta -> Phi_m(eta) when eps lambda^delta -> eta; Phi_m(0) is the tangential coefficient; eta Phi_m(eta) -> 4 | Proposition 2, eq. (cuspDawson) | written proof; Phi_2(1) = 1.947375983 +/- 6e-10 certified with a proved Dawson tail bound; finite-density value 1.9494302915 at 1e12 (`tangency.txt`) |
| FLAT | Infinitely flat contact with regularly varying width distribution: E S ~ 2 L^{1-nu} ell(L) I_nu, L = sqrt(lambda); identical Taylor series can give different laws | Theorem 4 | written proof (normalised slowly varying ell); I_0 = pi^{3/2}/4 certified; `flat_contact.py` ratios -> 1 |
| WALL | Two timelike walls with null caps, embedded regime: E S = sqrt(pi/8) T sqrt(lambda) + H_D + O(lambda^{-1/2}); no net corner term | Theorem 5, Remark 2 | written proof; exact flat strip E S = sqrt(pi lambda) - 3/(2 lambda) + O(lambda^-2) (`strip_check.py`, mpmath 40 digits); curved strip limit H_D = 0.794771 certified |
| ACC | Flat walls: lambda^{-1/2} coefficient is an acceleration functional C[d]; example int (g')^2 = 2/105, sum C = -sqrt(pi)/70 = -0.0253 | Proposition 3 | written proof; exact rational and certified ball; residuals -0.03807, -0.02937, -0.02660 at 1e5, 1e6, 1e7 (`wall_acceleration.py`, floating point) |
| VAR | Var(S_{rho,K}) <= C K^2 (1 + log K)^2 / rho for all regions above; E S_{rho,K} = E S_K exactly | Theorem 6 | written proof (Poincare inequality, Last-Penrose Thm 18.7; Mecke formula Thm 4.4); `check.py` enumerates all 128 thinnings of a seven-element order; `sampling_check.py` seeded: sd 1.935, 0.922, 0.466, 0.269 at rho = 32 ... 256, K = 8, 900 replicates; the bound is not sharp |
| REC | One sprinkling recovers the limits (K = rho^{1/4} gives RMS error O(rho^{-1/4} log rho)); two smearing scales separate T from H_D | Corollary 1 | written proof |

## Evidence

- [code/certify_constants.py](code/certify_constants.py) -> [results/constants.json](results/constants.json), [results/certify_constants.txt](results/certify_constants.txt): Arb ball and exact-rational certification of every quoted closed-form constant and table limit; ALL CHECKS PASSED.
- [code/check.py](code/check.py) -> [results/quadrature-20.txt](results/quadrature-20.txt), [results/quadrature-30.txt](results/quadrature-30.txt), [results/lens-18.txt](results/lens-18.txt), [results/lens-26.txt](results/lens-26.txt): thinning enumeration, flat-diamond exact mean, curved diamond, lens and strip tables (Gauss-Legendre quadrature).
- [code/kink_check.py](code/kink_check.py) -> [results/kink_check.txt](results/kink_check.txt): curved kinked and smooth lenses.
- [code/strip_check.py](code/strip_check.py) -> [results/strip_check.txt](results/strip_check.txt): exact flat strip, zero corner constant.
- [code/tangency_check.py](code/tangency_check.py) -> [results/tangency.txt](results/tangency.txt): Mellin, direct and Dawson evaluations of the tangential and crossover families.
- [code/flat_contact.py](code/flat_contact.py) -> [results/flat_contact.csv](results/flat_contact.csv): infinitely flat contact.
- [code/wall_acceleration.py](code/wall_acceleration.py) -> [results/wall-acceleration.txt](results/wall-acceleration.txt): accelerating walls at two quadrature orders.
- [code/sampling_check.py](code/sampling_check.py) -> [results/sampling.txt](results/sampling.txt): seeded smeared-action sampling.
- [code/figures.py](code/figures.py) -> [boundaries.pdf](boundaries.pdf): Figure 1 (illustrative).
- [results/interpreter.txt](results/interpreter.txt), [results/exit_codes.txt](results/exit_codes.txt): archived run. [requirements.txt](requirements.txt): pins.
- [tools/compare_outputs.py](tools/compare_outputs.py): comparison policy; [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay; [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md): internal review; [RESEARCH_GATES.json](RESEARCH_GATES.json): positioning, searches, sources and limitation records.

## Credit and limits

- Credit: Dowker, Liu and Lloyd-Jones (the conjecture, flat lozenge and triangle examples, the timelike coefficient
  sqrt(pi/8), the embedded and isolated regimes, use of smearing); Benincasa, Dowker and Schmitzer (flat diamond limit);
  Buck, Dowker, Jubb and Surya (flat joint-volume law in all dimensions); Benincasa-Dowker (the action); Sorkin
  (smearing, Lorentzian angles); Last and Penrose (Mecke formula, Poincare inequality).
- Two dimensions, one double-null chart, the chart's product order (equal to the causal order under Lemma 1).
- Open: faces with null pieces other than null rectangles; null-spacelike joints; individual corner terms of timelike
  walls and their orientation dependence; the isolated regime for walls; a sharp variance bound or central limit
  theorem; nothing is claimed about the raw (unsmeared) action's fluctuations; infinitely flat contacts outside the
  regularly varying class; higher dimensions.
- Implied constants in Theorem 1 are not uniform as an opening angle closes (Theorem 3 describes that regime).
- Quadrature tables are floating-point values with declared order agreement, not interval-certified; closed-form
  constants and table limits are certified. Universal statements rest on the written proofs.
- No human referee, independent reproduction or proof-assistant formalisation. Literature search of limited scope
  (arXiv, Semantic Scholar including works citing DLL, web, to 2 December 2026).

## Replay and records

Commands in [README.md](README.md). CI: [.github/workflows/replay.yml](.github/workflows/replay.yml). Hashes:
[MANIFEST.sha256](MANIFEST.sha256). Licences: [LICENSE.md](LICENSE.md); citation: [CITATION.cff](CITATION.cff).
