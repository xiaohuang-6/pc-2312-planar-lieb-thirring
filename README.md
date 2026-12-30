# PC-2312: Planar Lieb–Thirring One-Bound-State Optimality ($0 < \gamma \le 1$) — Partial Result

Companion repository for OpenRSI Physics Commons submission **PC-2312** (`PC-002312`):
*"One-bound-state optimality for the planar Lieb–Thirring inequality at $0 < \gamma \le 1$"*.

> **Scope:** Strictly a **partial result**. A major post-cutoff breakthrough by **R. L. Frank and P. Ivanisvili** (`arXiv:2612.36743v1`, 22 Dec 2026 — posted 17 days after PC-2312's `2026-12-05` check date) proves Theorem 1.1: there exists $\gamma_0 > 0$ such that $L_{\gamma,2} = L_{\gamma,2}^{(1)}$ for all $0 < \gamma \le \gamma_0$, with equality for nonzero $V$ iff $V$ is a one-particle optimizer. Because their proof does not determine the optimal $\gamma_0$, whether $L_{\gamma,2} = L_{\gamma,2}^{(1)}$ holds across the remaining interval $\gamma \in (\gamma_0, 1]$ (including $\gamma = 1$) remains **open**.

## Summary of Contributions

1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Symbolic (`SymPy 1.14.0`) and 80-dps `python-flint 0.9.0` Arb proofs of 2D Keller–Lieb–Thirring duality $L_{\gamma,2}^{(1)} = \gamma / ((\gamma+1)\|Q_s\|_2^2)$ ($s=1+2/\gamma$), dual kinetic constant $K_{\gamma,2}^{(1)}$, Pohozaev/Nehari identities, the FGL critical exponent $\gamma + d/2 = 2$ ($\gamma=1$ in $d=2$), Aizenman–Lieb Beta-function monotonicity, HLW (2000) + Read–Schulz Thm. 1 slicing ($L_{1/2,2} \le (4/\sqrt{3}) L_{1/2,2}^{\mathrm{cl}} \approx 2.309401\, L_{1/2,2}^{\mathrm{cl}}$, improving Frank 2020 Sec. 4.5 `2.912`), OpenAI (5 Oct 2026) matrix 1D slicing with explicit finite-matrix-to-operator-valued proof ($L_{\gamma,2} \le R(\gamma) R(\gamma+1/2) L_{\gamma,2}^{\mathrm{cl}}$ for $1/2 < \gamma < 1$: `1.416886` at $\gamma=0.75$, `1.237009` at $\gamma=0.90$; $R(\gamma) L_{\gamma,2}^{\mathrm{cl}}$ for $1 < \gamma < 3/2$: `1.091589` at $\gamma=1.15$), Laptev–Weidl (2000) `1.000000` for $\gamma \ge 3/2$, Baur (`arXiv:2611.21347v1`) Proposition 2.1 vs Corollary 2.2 gap, Read–Schulz (`arXiv:2609.10478v2`) $L_{1,2} \le (2/\sqrt{3}) L_{1,2}^{\mathrm{cl}} \approx 0.045944075$, and globally optimized Lieb Birman–Schwinger upper bounds (confirming the factor-$e$ small-$\gamma$ ratio `2.718844` at $\gamma=10^{-4}$).
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`):** Radial ground-state solitons $Q_s$ across $\gamma \in [0.05, 1.5]$, 45-dps `mpmath` RK4 shooting with positive Bessel-$K_0$ tail matching (Townes soliton at $\gamma=1$: $Q_3(0) = 2.206200834$, $\|Q_3\|_2^2 = 11.700896564$, $A_{K_0} = 2.806067$, $L_{1,2}^{(1)}/L_{1,2}^{\mathrm{cl}} = 1.073966473$), critical crossover $\gamma_{\mathrm{c},2} = 1.165378075091$, Baur three-term asymptotic verification down to $\gamma=0.05$ (`+0.83%`), and zero-quadrature-error exact rational-Laguerre certified variational lower bounds at $\gamma \in \{1, 2/3, 1/2, 1/3, 1/4\}$.
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** Exact $2\times 2$ Rayleigh–Ritz and dual-kinetic two-soliton analysis around $\gamma = 1$, giving explicit overlap ratios $2 S I_{1,3}/I_{2,2}$ (`1.5996` at $L=4$ to `2.0490` at $L=14$) and unequal-scale two-well checks at $\gamma = 1$, plus a **numerical illustration** (not a new disproof) of the known theorem of Frank, Gontier, and Lewin (`arXiv:2002.04964`, Theorem 2) at $\gamma = 1.15 < \gamma_{\mathrm{c},2}$ ($L = 9.0$: `+1.189e-8`), $\gamma = 1.20$ (`+1.110e-6`), and $\gamma = 1.50$ (`+1.808e-4`). Does **not** prove $L_{\gamma,2} = L_{\gamma,2}^{(1)}$ on $(\gamma_0, 1]$.
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `data/results_t4.json`, `data/radial_candidates_t4.json`):** Symbolic proof of Levitt monotonic ascent for $\gamma \ge 1$ (zero violations across all runs), radial multi-bound-state SCF ($N \le 16$, $m \le 3$; max ratio/$L_{\gamma,2}^{(1)}$ on $\gamma \le 1$ is `0.972881`), anti-aliased 2D FFT non-radial SCF (`dimer`, `dimer_asym`, `triangle`, `square4`, `ring_pert`; **5/5 `well_resolved = true` at $\gamma = 1.00$** plus 6/6 larger-box/finer-mesh convergence runs, max `0.996719` across all 16 resolved runs on $\gamma \le 1$ and `0.997274` on convergence checks, plus explicit Nyquist aliasing probe on $\gamma = 0.50$ `ring_pert` from $M=44$ to $M=128$ collapsing to `0.991036`), and 2D square/triangular Bloch-band sweeps (max `0.987573`).
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `data/results_t5.json`):** Choquet/mediant proof that the single hinge $f(s)=(s-a)_+$ is globally optimal among all nonnegative convex Birman–Schwinger functions with at-most-linear growth, numerical check showing superlinear power hinges $(s-a)_+^p$ ($1 \le p < 1+\gamma$) yield `0.00%` improvement, and updated unified known-bounds synthesis reporting both preprint-based OpenAI matrix slicing (`1.416886` at $\gamma=0.75$, `1.237009` at $\gamma=0.90$, `1.091589` at $\gamma=1.15$) and peer-reviewed/arXiv baselines (`4/sqrt(3) ≈ 2.309401` on $1/2 \le \gamma < 1$, `2/sqrt(3) ≈ 1.154701` on $1 \le \gamma < 3/2$, Laptev–Weidl `1.000000` on $\gamma \ge 3/2$, vs Frank 2020 Sec. 4.5 `2.912`).
6. **Independent ISO C++17 Cross-Check (`scripts/cpp_crosscheck.cpp`):** Zero-dependency `-std=c++17 -O2 -Wall -Wextra -Werror` check achieving `CPP_T1_REL_ERR=1.695e-19` (including `HLW_RS_UB=0.122517532315954`, `OAI075_R`, `OAI090_R`, `OAI115_R`, and `LW150_UB`), independent `long double` RK4 soliton shooting (`Q0=2.206200864`, `M=11.700896525`, `gamma_c2=1.165378075`), and exact Sturm-sequence tridiagonal eigenvalue verification (`CPP_T4_MAX_REL_ERR=2.375e-13`).
7. **Primary-Source Audit (`scripts/verify_sources.py`, `data/sources_audit.json`):** Audits 19 real sources (all 4 card sources, post-cutoff breakthroughs `arXiv:2612.36743v1` and `arXiv:2612.37724v1`, classic `arXiv:1206.1473`, `arXiv:2002.04963v2`, and `arXiv:math-ph/9906013v1`, OpenAI Math Release preprints `OAI:matrix-LT-2026-10-05` and `OAI:scalar-LT-2026-09-23`, plus 7 Crossref-verified DOIs). Zero PDFs, HTMLs, or `.tex` sources are redistributed.

## Quick Verification

```bash
./verify.sh
```

`verify.sh` refuses `PYTHONOPTIMIZE` / `python3 -O`, verifies `manifest.json` SHA-256 digests, recomputes dynamic checks across `results_t1.json`–`results_t5.json`, compiles and executes `scripts/cpp_crosscheck.cpp` with `-Werror`, runs `scripts/verify_sources.py`, checks Markdown math balance and leak hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`), and runs 32 adversarial tamper tests in temporary directories.

## Key Files

- `proof.md` — full mathematical derivations, tables, caveats, and literature synthesis
- `log.md` — chronological research log and caught-bug register
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log
- `scripts/` — theorem proofs, independent C++17 cross-check, source audit, and master verifier
- `data/` — deterministic JSON outputs and audited source metadata
- `manifest.json` — SHA-256 inventory of tracked repository files

## Licensing

Text and data: CC BY 4.0. Code: Apache-2.0. See `LICENSE`.
