# PC-90149 — a clock seen only through joint syndromes

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST),
solvers, equal contribution (50% each: supervision and computational
resources). Research, code, checking and writing with OpenAI Codex
(gpt-6.3-astra xhigh).

[Proof (PDF)](proof.pdf) · [Markdown](proof.md) · [Work log](log.md) ·
[Auxiliary checks](check_output.txt) · [Research actions](trace/actions.jsonl)

The threshold in the continuous minimax problem is

$$
\kappa_* = \frac{2}{r\sqrt{1-J_0(1)^2}},\qquad
r=\frac{345888}{6900025}.
$$

The limiting error is 1 below, 0 above and 1/2 at equality.
The proof also gives the limiting error throughout a window of
width proportional to $1/\sqrt{\ln T}$ around the threshold.

Marginalizing the six hidden bits leaves an affine family on
sixteen observed outcomes. The carrier can be located with signal
to spare. What sets the cost is the modulation energy left after
removing that carrier. A comparison against the carrier-only law
gives the converse; two banks of correlation tests with a final
joint fit attain it. At resonances one cannot simply replace the
residual energy by its generic value. The second bank passes all
near-colliding templates to the fit, at a cost polynomial in the
logarithm of the sample size per surviving carrier.

This is a proof for Chen's synthetic model. It gives neither a
practical sample-size prescription nor evidence about hardware.

## Reproduction

Expert verification; there is no official checking program.
Read the four-page proof for the asymptotic result. No numerical
assumption or simulation enters it. From this directory:

```sh
python3 -B verify.py
python3 -B quadrature.py
```

The first script uses only the standard library (tested on 3.12.3).
It checks all hidden errors, the distinction between latent and
observable information, a corrupted law, rational enclosures and
a finite set of waveform comparisons. The second uses mpmath 1.3.0
at 80 decimal places to integrate over phases and compare against
a special-function evaluation. Minor differences in the floating
point diagnostics can depend on the math library. To rebuild the PDF:

```sh
pandoc proof.md --from=markdown+tex_math_dollars --pdf-engine=pdflatex -V fontfamily=mathpazo -V geometry:margin=22mm -V papersize=a4 -V fontsize=10pt -V colorlinks=true -V urlcolor=teal -o proof.pdf
```

To reproduce Chen's one-round example separately in a scratch folder:

```sh
curl -fsSL 'https://raw.githubusercontent.com/Csusheu/qec-correlation-clock/d9390c1779d46d0a8e1ccd7c587fd4c2d74d83e2/demo.py' -o demo.py
sha256sum demo.py
python3 demo.py
```

Expected SHA-256: `fe6b78b674eef095587bb68da3118948ee5d58a91f06a3b823fc353ea17cf95b`.
Output: `joint TV 0.004608`. That example checks the observation
model at its extremes only.

## Sources and scope

- Ruxuan Chen, [proposal #1636](https://github.com/OpenRSI-Foundation/physics-commons/issues/1636),
  [pinned statement and baseline](https://github.com/Csusheu/qec-correlation-clock/tree/d9390c1779d46d0a8e1ccd7c587fd4c2d74d83e2),
  [Commons entry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90149).
- NIST DLMF [10.12](https://dlmf.nist.gov/10.12) and
  [10.2](https://dlmf.nist.gov/10.2) for the Bessel generating
  function and notation. The proof derives the expansion, bounds
  and probabilistic estimates it needs.
- Context checks only: [adaptive noise estimation](https://arxiv.org/pdf/2511.09491)
  studies tracking via windows; [surface code experiment](https://www.nature.com/articles/s41586-024-08449-y)
  and the [timing search record](https://api.crossref.org/works/10.1103/vlt2-xzgk)
  are background from the proposal. No threshold or experimental claim
  from these sources is used.

Original text and data: CC BY 4.0. Original code: Apache-2.0.
Quotations and external material remain with their respective sources.
