# Enthalpy release acceptance audit

November 29 scheduled contribution, continued into November 30 Europe/Paris.
The original November 11 target was missed; no intervening development is claimed.
This audit binds numerical commit `48345d887b4e38091c8755e885d33a12b5b7062e`.
Numerical sources, fixed benchmark parameters, results, paper and snapshot
manifests are unchanged. The companion JSON binds fresh local reports and tests.

| Gate | Evidence and verdict |
| --- | --- |
| 1. Constitutive/uniform | PASS: endpoint, inverse, monotonicity and independent event-traversal tests; 30 schedules give zero scaled temperature error and maximum scaled energy error 1.393264e-14 (limit 1e-12). |
| 2. Step conservation | PASS: explicit iteration-failure tests and independent signed energy ledger; full refinement residual maximum 2.976727e-13 (limit 1e-10), conservative cumulative defect 6.433068e-13. Comparison step defects meet 1e-9. |
| 3. Native equivalence | PASS: 36 assembly/state cases, endpoint directions, finite differences and native invariants. Scaled residual/Jacobian differences 5.614165e-13/1.430239e-16 (limit 1e-11); state 2.842171e-14 (limit 1e-9). Both paths share the nonlinear safeguard. |
| 4. Heat limits | PASS: independent incidence-matrix/exponential and cosine checks; four-level temporal orders 0.985297–0.996265 and spatial orders 1.983004–1.998943 meet the prescribed windows. Algebraic error 2.842171e-13 K is separate. |
| 5. Stefan reference | PASS: all four prescribed positive times at refined settings meet 2%; maximum front errors 0.213862% enthalpy and 1.542954% frozen. All eleven mesh/time/width/domain settings retained. No Stefan order asserted. |
| 6. Matched comparison | PASS: both backends reproduce 30 uniform, five slab and four coarse-front cases plus eleven refinement cases. Transient energy defects, unfavorable front comparisons and nonmonotonicity retained. |
| 7. Regression/provenance/CI | PASS for numerical baseline: 445 Python tests and three CTests freshly passed locally. All 598 imported hashes across three suites pass. Stored Linux/Windows ZIP digests, source hashes and complete histories rechecked; GitHub connector confirms all prior jobs succeeded. Candidate CI remains a publication prerequisite. |
| 8. Manuscript | PASS: original four-page synthesis including references; all 34 input hashes checked. Four committed pages freshly rendered and visually inspected. Existing independent pdfLaTeX build/log/page evidence rechecked; its prior visual review retained. No new compile claimed this run. |
| 9. Publication | CONDITIONAL: merge/release only after candidate CI passes and its numerical/manuscript inputs match this audited baseline. No physical validation, calibration, speedup or new-method claim. |

## Reproduce and assess

Run `python suite.py verify`, `python suite.py native`, `python suite.py test`
and `python manuscript.py check-report`. Use the README comparison/refinement
commands for both backends. CI executes the complete campaigns on Linux and Windows.
The November 29 audit rechecked downloaded full campaigns rather than claiming
fresh local execution of every long campaign. Fresh local test/native output is
in `validation/tests.json` and `validation/native.json`.

Prior hosted evidence: https://github.com/racostacme-come/transport-verification-lab/actions/runs/42921361324.
The JSON embeds its digest-verified numerical review; private lecture inventories
and local artifact caches are deliberately outside this public repository.
Original component histories and the v0.1.0 synthesis remain preserved.

The schedule now permits contributions every three days at 23:00 Europe/Paris,
anchored November 14. December 2 is the next slot if publication gates remain open.
Retain this project until accepted; do not declare a release from this audit alone.
