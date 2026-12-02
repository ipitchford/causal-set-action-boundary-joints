# Review summary (internal, AI-assisted)

This release has had internal AI-assisted review only. It is not peer review, independent reproduction or formal
verification.

## What was done (December 2026)

1. A five-role Claude review panel (editor, methodology, domain, perspective, devil's advocate), with recomputation of
   the load-bearing constants and finite-density checks, and verification of every citation against Crossref records and
   the source texts.
2. An AI-assisted adversarial review of the original manuscript by Codex (model gpt-6-astra), asked for the strongest
   counterexample or gap, with no desired verdict. It reported no error.
3. A clean replay of every shipped script from a fresh copy.
4. One revision round with extensions (below) and a restructure for readability; every `assert`-based check was
   converted into an explicit check that also fails under `python -O`.
5. A re-review of the changes with a proof audit.
6. A Codex (gpt-6-astra) audit of the new and rewritten proofs. It found no gap in Theorem 2 or the other new proofs,
   one certificate-bookkeeping gap and one false side remark about units; both were fixed before freezing.

No reviewer, model or the lead editor found a correctness defect in the main results.

## Main objections and how they were resolved

| Objection | Resolution |
|---|---|
| The first draft's smooth faces excluded the lozenges and spacelike triangles from which the conjecture was inferred, so the title and abstract overclaimed | Extension: Theorem 2 (kinks inside a face contribute nothing), a curved kinked lens test (`code/kink_check.py`), and a remark listing the covered flat examples; the abstract and introduction now state exactly the class proved and list the excluded cases |
| No formal statements; analytic continuation asserted | Formal Theorems 1-6, Lemma 2 (analytic structure of the zeta function), Propositions 1-3 and Corollary 1 |
| The order of one chart may differ from the ambient causal order | Lemma 1: under causal convexity of a product chart they coincide; every result is stated for the chart order |
| Corners of timelike walls versus the -1/2 heuristic of Dowker, Liu and Lloyd-Jones | Remark 2 with an exact flat strip, E S = sqrt(pi lambda) - 3/(2 lambda) + O(lambda^-2) (`code/strip_check.py`); individual corner terms listed as open |
| "Embedded" and "smeared" qualifiers missing in places | Added in the abstract, introduction, Theorem 5, Section 5 and the discussion; nothing is claimed about the raw action |
| Missing literature (Buck et al. 2015 and others) | Six references added after reading them; the normalisation of Benincasa, Dowker and Schmitzer stated |
| Physical meaning | Discussion: no extrinsic-curvature term, coth versus the Hayward boost term, the mesoscopic scale lambda^(-1/(2m)), nonlocality |
| Quoted numbers were not certified | `code/certify_constants.py` (Arb ball arithmetic and exact rationals) certifies every quoted closed-form constant and table limit; quadrature values are labelled floating point with declared order agreement |
| A suggested correction to the finite-angle limit of the crossover family (4/eps - 2) | Checked and found wrong; the correct value 4/eps exactly was restored (Codex concurs) |
| A standard reference on regular variation was not obtained | Theorem 4 now assumes a normalised slowly varying function and proves the needed domination in-line; the reference was removed |
| Codex audit: a Mellin certificate integrated from 1e-30 without enclosing the omitted pieces | Rigorous enclosures of [0, 1e-30] and [60, infinity) added; the certified ball now contains 0 (radius 7.5e-22) |
| Codex audit: a side sentence claimed a logarithmic coefficient was unit-independent | The sentence was false and was corrected; no theorem used it |

## Not done (stated as limitations or open problems in Section 8)

Faces with null pieces and joints between null and spacelike faces; individual corner terms of timelike walls; the
isolated regime; a sharp variance bound or central limit theorem; a numerical test of curved tangency; framing of the
overlap function and Mellin bookkeeping against the covariogram and Mellin-asymptotics literature (optional).
