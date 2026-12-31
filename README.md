# Multicolor Ramsey bounds by simultaneous common neighborhoods

**Smaller exponential bases for multicolor diagonal Ramsey bounds.** For sufficiently large clique size k, the manuscript gives bases 19.19, 184.82 and 2,571 for three, four and five colors, respectively, against the classical Erdős–Szekeres bases 27, 256 and 3,125. The fixed-color construction is backed by a 95-stage hierarchy and 2,576-leaf exact witness.

**Taken forward by other researchers.** [Tao's open-problem ledger, constant 17c](https://teorth.github.io/optimizationproblems/constants/17c.html) records the three-color result and subsequent improvements: G. Du adapted the framework to 19.15, and A. Lebedev cites the 19.19 result and obtained a base below 18.75. Those later bounds are their work; ledger entries are provisional.

The AI-assisted manuscript is unrefereed. The included standalone suite checks finite inequality obligations in exact arithmetic with primary and separate recount implementations; the analytic proofs require separate mathematical review. See the full scope, attribution and reproduction instructions below.

Author: Thomas Shanahan (Independent, ORCID: [0009-0002-8914-5603](https://orcid.org/0009-0002-8914-5603), GitHub: `tee-20190`).

This repository contains the manuscript source, exact witness files, and standalone pure-Python verification suite for multicolor diagonal Ramsey upper bounds obtained through simultaneous common neighborhoods, together with general-palette constructions and conditional obstructions for scalar recursive page estimates.

## Summary of results

Write $R_r(k)$ for the least positive integer $N$ such that every $r$-edge-coloring of the complete graph $K_N$ contains a monochromatic clique of order $k$. All logarithms below are natural.

### Fixed-color bounds ($r = 3, 4, 5$)

For each row in the table below, the manuscript and certified finite witnesses establish
$$\log R_r(k) \le H_r k + O(1)$$
for all positive integers $k$, and
$$R_r(k) \le e^{\gamma_r k} < b_r^k$$
for all sufficiently large $k$. All terminating decimals in the table are exact rational numbers, and the strict inequalities $H_r < \gamma_r < \log b_r$ absorb the bounded additive term in the eventual bound.

| $r$ | Exact $H_r$ | Exact $\gamma_r$ | Eventual base $b_r$ | Erdos-Szekeres $r^r$ |
|---:|---:|---:|---:|---:|
| 3 | `2.9539` (`29539/10000`) | `295391/100000` | `19.19` (`1919/100`) | 27 |
| 4 | `5.219339` (`5219339/1000000`) | `521934/100000` | `184.82` (`9241/50`) | 256 |
| 5 | `7.852` (`1963/250`) | `785201/100000` | `2571` | 3125 |

The fixed-color hierarchy is encoded in `code/stack.json` as 95 stages (59 two-fixed-color supports, 25 three-fixed-color supports, 8 four-fixed-color supports, and 3 diagonal stages at $r = 3, 4, 5$ with 117, 78, and 34 leaves respectively, totaling 2,576 leaves), supported by piecewise-affine profile certificates (`retained.json`, `boot.json`) and pointwise polynomial price certificates (`schur2.json`, `pair.json`, `schur3.json`, `triple.json`, `schur4.json`, `schur_low.json`). An additional degree-seven five-column certificate (`schur5.json`) is verified independently and is unused in the selected trees. Baseline three-color and stacked-profile certificates (`surface.json`, `diagonal.json`, `retained.json`) are also included and verified independently.

### General palettes ($r \ge 2^{36}$ and all $r \ge 2$)

For each fixed integer $r \ge 2^{36}$, a product-polynomial construction with geometrically spaced roots gives
$$\limsup_{k \to \infty} \frac{\log R_r(k)}{k} \le r \log r - \frac{2^{-27}}{(\log r)^2},$$
with eventual bound $R_r(k) \le \exp\bigl((r \log r - 2^{-28}/(\log r)^2) k\bigr)$ for all sufficiently large $k$ depending on $r$. A rational eventual exponent is $\gamma_r = r L_r - 2^{-28}/L_r^2 < r \log r - 2^{-29}/(\log r)^2$, where $m = 2^{30} r^3$ and $L_r = \sum_{j=m}^{rm-1} 1/j$.

For every fixed integer $r \ge 2$, an elementary simultaneous-column argument gives
$$R_r(k) \le \frac{(r(k-1))!}{((k-1)!)^r} \exp\left(-\frac{k-1}{40000000 r}\right) \le \exp\left[\left(r \log r - \frac{1}{40000000 r}\right) k\right]$$
for all sufficiently large $k$ depending on $r$, with rational alternative $\gamma_r = r \sum_{j=m}^{rm-1} 1/j - 1/(40000000 r)$ for $m = 80000000 r^2$. Both general bounds are asymptotically weaker in $r$ than the $c k \log r$ saving reported by Yang and Mao (arXiv:2608.01962v3).

### Conditional obstructions and single-projection comparison

The manuscript also analyzes the limitations of scalar recursive page estimates under a specified accounting model in which each page is valued only through its own pivot count and the charge is maximized over the product of individual count ranges (allowing changing active sets, pooling, Gram-positive remainders, and unattained infima).

1. For every integer $r \ge 2$, any surface satisfying the recursive model has normalized diagonal rate at least
   $$r \log r - (2^{36} + 2^{15}) \log r,$$
   precluding a linear-in-$r$ saving proportional to $r k$ within that model.
2. For a single entropy-page projection at the exact balanced degree vector $p_i = 1/r$ with $r \ge 2^{36}$, the supremum saving in the coefficient of $k$ over allowed price certificates lies in
   $$\left[\frac{2^{-36}}{r^2 \log^4 r},\ \frac{2^{48}}{r^2}\right].$$

## Scope and non-claims

1. No effective starting threshold for $k$ follows from these arguments.
2. No claim of global optimality is made for any constant, profile, or certificate.
3. No uniform bound of the form $R_r(k) \le (c r)^{r k}$ with an absolute constant $c < 1$ is established here.
4. No claim of publication priority, peer review, or external acceptance is asserted.
5. The obstructions are conditional on the specified proof-accounting rules. They give no lower bound on Ramsey numbers and do not exclude a uniform saving obtained by methods outside that model.
6. No new two-color bound or clique-multiplicity bound is claimed, and no fixed-color bound stronger than the table above is asserted.
7. The software suite verifies the finite inequality obligations in exact arithmetic. External references and the floating-point search used to locate candidate witnesses are unnecessary for replay, and the analytic proofs in `src/` require separate mathematical review.

## Repository layout

- `paper.pdf`: Compiled camera-ready manuscript PDF.
- `src/`: LaTeX manuscript sources and bibliography (`pdfLaTeX`-compatible).
- `code/`: Self-contained pure-Python verification suite (43 `.py` modules, 12 integer-only `.json` witness files, and `SHA256SUMS.txt`).
- `LICENSE`, `LICENSE-DATA`, `LICENSE-MANUSCRIPT`: License texts for code, data/documentation, and manuscript.
- `CITATION.cff`, `.zenodo.json`: Citation and archive metadata.

## Reproduction

Run the verification suite from `code/` using standard Python 3.10 or later, with no third-party packages and no network access:

```sh
cd code && python -B -S verify_all.py
```

In Windows PowerShell:

```powershell
Set-Location code
python -B -S verify_all.py
```

The entry point `verify_all.py` checks:

1. Exact SHA-256 inventory integrity over all 55 regular files listed in `code/SHA256SUMS.txt`.
2. Static AST constraints across all 43 Python modules: maximum 120 physical lines per module (actual maximum 114), zero `float` or `complex` literals or calls, zero `eval`/`exec` calls, and zero `assert` statements.
3. Independent verification of all 15 proof obligations by both primary (`*.py`) and separate recount (`*_recount.py`) implementations in exact integer and rational arithmetic:
   - `general`, `construction`, `barrier`: scalar endpoint and constant inequalities for the general-palette estimates and conditional obstructions.
   - `retained`, `boot`: piecewise-affine profiles and self-bounding contraction tests.
   - `schur2`, `pair`, `schur3`, `triple`, `schur4`, `schur5`, `schur_low`: pointwise polynomial price certificates for two through five active columns.
   - `surface`, `diagonal`: baseline off-diagonal and three-color certificates.
   - `stack`: 95-stage induction, ordered-simplex density covers, and final rational comparisons for $r = 3, 4, 5$.
4. Negative-control suite (`negative_controls.py`): 47 deliberately mutated witnesses tested in memory (bypassing the SHA-256 gate), each required to be rejected separately by both the primary and recount implementations.

A full run uses up to four worker processes and typically completes in about two minutes.

## Transparent AI-assistance note

Thomas Shanahan directed the research and verification workflow, ran and checked the exact-arithmetic verification programs and the outputs of the audits by several AI models, and takes responsibility for the content. The constructions, analytic proofs, programs and text were produced with AI systems (`GPT-6.3 Astra Pro`, `Gemini`, `Claude`), and separate AI sessions examined the proofs for errors. The analytic proofs have not yet been checked line by line by a human mathematician, and the paper has not been peer reviewed.

The finite numerical and polynomial inequalities are checked by the programs in `code/`, which use only the Python standard library and exact integer and rational arithmetic and do not rely on the floating-point search that found the certificates.

## Licence

| Material | Terms | File |
|---|---|---|
| Verification code, scripts and build helpers | MIT License | `LICENSE` |
| Certificates, witness data, tables and documentation | CC BY 4.0 | `LICENSE-DATA` |
| Manuscript (LaTeX, PDF and its Markdown copy) | All rights reserved | `LICENSE-MANUSCRIPT` |

Copyright (c) 2026 Thomas Shanahan.
