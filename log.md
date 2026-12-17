# Research log — PC-90149

17 December 2026 UTC. See [actions.jsonl](trace/actions.jsonl) for
timestamped research calls and outputs. These are the relevant
research events from a shared, multi-problem session, redacted to
omit private data, local administration, unrelated activity and
repeated or lengthy external excerpts. Some lookups and output
collection calls are labeled in prose. Step numbers have gaps.
The scripts in the repository, not the recorded orchestration
helpers, are for replay.

- 02:44–02:45. Screened the open problems and accepted solutions,
  searched all issue states, read Chen's #1636 and the pinned
  statement. The two marginal streams carry no clock information
  separately. The one-round TV example does not give a uniform
  sample-size threshold. Downloaded the example unchanged, checked
  related adaptive estimation work and the proposer’s context.
- 02:46. Ran `python3 demo.py` (joint TV 0.004608). Computed
  the score scale as a rational and evaluated the tentative threshold
  from the carrier-subtracted energy. The initial floating computation
  is not a last-place bound. Checked Bessel notation in the DLMF.
- 02:47–02:48. Wrote the channel reduction, moderate-deviation and
  normal estimates, spectral estimates and packing proof. The carrier
  is shared by a large packing at fixed carrier frequency and phases.
  Comparing each alternative with the **carrier alone** isolates
  exactly the energy searched over in the second step. A direct
  change of measure handles even randomized estimators. Used a slack
  smaller than the information standard deviation to retain the
  critical window.
- 02:50–02:51. Wrote out the continuous upper bound: net all four
  parameters but scan carriers first, and protect irregular
  modulations instead of assuming orthogonal harmonics. The
  short deterministic lists are counting devices, never oracle inputs.
  Re-read the upstream statement and the website. Built the PDF.
- 02:51–02:52. Independently pushed the 64 errors through bit masks.
  Recovered the same score variance, strictly smaller than the
  information from observing the middle bits. The first rational
  test rejected a guessed upper endpoint 61.97225570774852.
  Decimal arithmetic and 80-place phase quadrature located the
  discrepancy. Used alternating series and rational inequalities
  to prove the corrected enclosure, including its last digit.
  A perturbation preserving both marginals was rejected.
- 02:52–02:53. Tested detunings just outside the closed success
  box, including shared lines, endpoints, wrap-around phases and
  resonances. At f = 4 nu the energy discrepancy changes sign with
  phase, a check against extrapolating the regular energy identity.
  Title searches found no matching solution in the results inspected;
  one further Crossref query was rate limited. No inference of
  priority from a negative search.
- 02:53. Expanded the grid counts and the window calculation.
  Fixed a math delimiter lost in an edit; rebuilt and checked the
  four-page PDF. Captured both scripts' output. Checked signs
  independently: an increase c in the scaled strength moves the
  residual mean up by c times r times sqrt(E); against the carrier
  law the log likelihood mean increases by the same multiple of
  the leading standard deviation. Thus both error limits have the
  negative sign. In the last comparison the factor 1/2 comes from
  expanding the two squared distances; the list is deterministic
  for this union bound, so no independence between tests is needed.

No official checker; the proof covers a minimax limit, not a finite
sample risk, and does not depend on the floating-point checks.
