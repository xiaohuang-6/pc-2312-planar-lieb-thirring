# Research Log — PC-2312 (`PC-002312`)

Chronological engineering and scientific log, including caught bugs and numerical artifacts.

## 2026-12-29 — Setup, Collision Check, and Primary-Source Discovery

- Verified live GitHub collision check on `OpenRSI-Foundation/physics-commons` (`--state all`): zero prior solutions or active submissions for `PC-2312` or `PC-002312` (`acc=0, active=0`). Hit `#9277` is an unrelated challenge referencing `arXiv:2312.07604`. Noted distinct LT problems `#4051` (PC-1623), `#4401` (PC-2802), `#4106` (PC-2824), `#2805` (PC-002809), `#3854` (PC-2810), `#804` (PC-579).
- Fetched full problem statement from `https://openrsi.foundation/openrsi-physics/commons/p/PC-002312/` (last checked `2026-12-05`).
- Downloaded all 4 card sources (`arXiv:2007.09326`, `arXiv:2002.04964v3`, `arXiv:2609.10478v2`, `arXiv:2611.21347v1`) plus classic `arXiv:1206.1473` (Levitt 2012/2014) and `arXiv:2002.04963v2` (GLN Part I) to private scratch (zero redistribution).
- **Major literature catch:** Recent arXiv search surfaced two landmark preprints posted **22 Dec 2026** (17 days after PC-2312's `2026-12-05` check date):
  - `arXiv:2612.36743v1` (R. L. Frank & P. Ivanisvili): proves Theorem 1.1 — existence of $\gamma_0 > 0$ such that $L_{\gamma,2} = L_{\gamma,2}^{(1)}$ for all $0 < \gamma \le \gamma_0$, with equality for nonzero $V$ iff $V$ is a one-particle optimizer.
  - `arXiv:2612.37724v1` (J. W. Peteranderl): compensated dimensional lifting down to $\gamma = 1$ in large dimensions (does not settle $d=2, \gamma \le 1$).
- Extracted all 8 PDFs via Ghostscript `txtwrite` on compute node (`RC=0` for both extraction tasks), and parsed official arXiv HTML versions of the four 2026 papers to preserve exact LaTeX inequalities (verified `0 < \gamma \le \gamma_0` directly from raw `<annotation>` MathML in `arXiv:2612.36743v1`).
- Verified published DOIs via Crossref API and confirmed HTTP `200` on all 16 sources (initial `doi.org/10.1007/bf01208265` redirect hit a transient Springer `503 Backend is unhealthy`; switched DOI live checks in `verify_sources.py` to `api.crossref.org/works/<doi>`).

## Caught Bugs & Artifacts (Fixed Before Final Run)

1. **`prove_theorem_1.py` — `sp.solve` root ordering:** `sp.solve(sp.numer(dg_c), c)[0]` returned the trivial zero $c = T/I_\rho$ instead of the maximizer $(\gamma+1)T/I_\rho$. Fixed by solving `sp.diff(log g_c, c) == 0` and explicitly asserting equality with `sp.diff(g_c, c)/g_c`.
2. **`prove_theorem_1.py` — inverted `al_ratio` draft:** Removed an upside-down Aizenman–Lieb Beta ratio draft; kept the verified identity `al_check` matching `Tr(H_-^g)`.
3. **`prove_theorem_1.py` — `python-flint` `(z, s)` argument order:** `arb.gamma_upper(arb(0), a)` and `arb.expint(arb(1), a)` gave $999.42$ and $0.36766$ instead of $E_1(0.001) = 6.331539\ldots$ because `python-flint` uses `(z, s)` order. Fixed `arb_E1(a)` to `-(-a).ei()` and asserted agreement with both `arb.gamma_upper(a, 0)` and `arb.expint(a, 1)` to $< 10^{-75}$.
4. **`prove_theorem_2.py` — `eval()` replaced & `mpmath` tail overshoot:** Replaced `eval(rb["gamma"])` with `float(Fraction(rb["gamma"]))`. In the first compute run, `high_precision_mpmath` integrated the midpoint `alpha = (lo+hi)/2` to `r_stop = 18.0`, slightly overshooting zero and producing negative `A_tail_K0 = -0.0854` and `-2.3e-35j`. Fixed by integrating the strictly positive lower bracket `lo` to `r_safe = 14.0` with an explicit assertion `im(q) == 0 and q > 0 and qp < 0`, recovering the exact positive Townes tail amplitude `A_tail_K0 = +2.806067`. Also tightened `r0` for small $\gamma$ (`g=0.05` Pohozaev residual dropped from `1.71e-5` to `5.68e-8`).
5. **`prove_theorem_5.py` — $c_f$ exponent mismatch caught by T1 cross-check:** `T5` initially wrote `s^{-2}` instead of `s^{-1}` in $c_f = \int_0^\infty e^{-s} f(s) s^{-1}\,ds$, giving `7.5943` vs T1's `6.0340` at $\gamma=1$. Checked Baur (`arXiv:2611.21347v1`) raw MathML directly, confirmed $s^{-1}$, proved via Leibniz rule in SymPy, added a cross-check assertion comparing T5 against T1 to $< 10^{-6}$, and reproduced `6.033978` exactly.
6. **`prove_theorem_4.py` — `g=0.50 ring_pert` Nyquist spike aliasing:** Initial $M = 44$ FFT run gave `ratio = 1.111473`. Immediate test of the exact single-state soliton $Q_5^4$ rescaled to $\lambda = 2.35$ reproduced an artificial `1.067936` at $M = 88$ due to band-limited FFT undersampling of sharp $s=5$ spikes. Added automatic $2M$ zero-padded refinement + Nyquist diagnostic $h\sqrt{|E_1|}$ and ran a dedicated $M = 44, 64, 88, 128$ convergence probe showing `fine_2M` converging strictly below $1$ (`0.847 -> 0.872 -> 0.959 -> 0.991036`, `nyq=0.290`).
7. **`cpp_crosscheck.cpp` — `-Werror=range-loop-construct` & string parsing:** Caught via `-fsyntax-only` before compute launch; changed `const std::string& tag` to `const char* tag_c` and added `extract_string(...)` for safe JSON field parsing.
8. **Compute-job packaging incident:** Two attempts to pack `run_compute2.sbatch` without `#SBATCH -e` hit an empty-path wrapper error (`RC=1`, 0 bytes output). Adding explicit `#SBATCH -e` resolved it; the final compute run succeeded cleanly with `RC=0` and zero stderr (`307s`).

## 2026-12-29 — Revision 1 (`pc-intake:revision-1`)

Addressed all three reviewer points against primary sources:

1. **Corrected $1/2 \le \gamma < 1$ upper bounds in `d = 2` (Theorem 1, Theorem 5, `proof.md`, `README.md`, `results_t1.json`, `results_t5.json`, `cpp_crosscheck.cpp`):**
   - Downloaded and extracted **Hundertmark, Laptev, and Weidl (2000)** (`arXiv:math-ph/9906013v1`, DOI `10.1007/s002220000077`, *Invent. Math.* 140, 693–704) into private scratch (never redistributed), verifying **Corollary 3.5, Eq. (3.9)** ($L_{1/2,1}^{\mathrm{op}} = 2 L_{1/2,1}^{\mathrm{cl}} = 1/2$) and the **proof of Theorem 4.1, Eq. (4.11)ff.** ($L_{1/2,2} \le \frac{1}{2} L_{1,1}$, i.e. $L_{1/2,2}/L_{1/2,2}^{\mathrm{cl}} \le 2 L_{1,1}/L_{1,1}^{\mathrm{cl}}$).
   - Verified **Frank's survey (`arXiv:2007.09326`, Section 4.5, p. 19)**: $L_{\gamma,d} \le 2.912\, L_{\gamma,d}^{\mathrm{cl}}$ for $1/2 \le \gamma < 1, d \ge 2$ (from HLW + FHJN `1.456` + Aizenman–Lieb; `2.89310` with Corso–Ried 2025 `1.44655`), far below the `6.10–6.85` Lieb BS hinge values mistakenly placed in Revision 0's table.
   - Plugging in **Read–Schulz (`arXiv:2609.10478v2`, Theorem 1)** ($L_{1,1}/L_{1,1}^{\mathrm{cl}} = 2/\sqrt{3}$) yields $L_{\gamma,2} \le (4/\sqrt{3}) L_{\gamma,2}^{\mathrm{cl}} \approx 2.309401\, L_{\gamma,2}^{\mathrm{cl}}$ for $1/2 \le \gamma < 1$ (cross-checked symbolically in `SymPy`, at 80 dps in `flint.arb`, and in C++17 `HLW_RS_UB=0.122517532315954`). Added regression tamper test #29 rejecting any `6.85 * L_cl` relapse at $\gamma = 0.50$.
   - Expanded `data/sources_audit.json` from 16 to **17** verified sources (`LIVE_URLS_OK=17/17`).
2. **Corrected FGL Theorem 2 attribution and novelty scope (Claim, Theorem 3, `results_t3.json`, `proof.md`, `README.md`):**
   - Explicitly stated that the violation at $\gamma = 1.15$ (and $1.20, 1.50$) is a **numerical illustration of the known theorem of Frank, Gontier, and Lewin (`arXiv:2002.04964`, Theorem 2)**, **not a new disproof**, and stated clearly that no new theorem here resolves the open range $\gamma \in (\gamma_0, 1]$.
3. **Upgraded non-radial 2D FFT runs at $\gamma = 1.00$ to 5/5 `well_resolved = true` + 6/6 convergence checks (Theorem 4, `results_t4.json`):**
   - Upgraded `dimer`, `dimer_asym`, `triangle`, `square4` to `Lbox=28.0, M=80` and `ring_pert` to `Lbox=16.0, M=64`; all **5/5** now pass `well_resolved = true` (max ratio `0.996719`, total `16` resolved runs on $\gamma \le 1$), plus **6/6** larger-box/finer-mesh convergence runs (`Lbox=36.0, M=96` and `ring_pert` `M=88`/`Lbox=20, M=80`, max ratio `0.997274`). Noted honestly that `dimer` continues slowly separating (`rim = 2.7e-2`–`2.8e-2`, below `0.05`).
- Recompute verified on compute node (`RC=0`, zero stderr; `T2` unchanged SHA-256 `e389f61932c34eff6732f5b6a5e83d6dc0efade6119cf2de306d5a57a6a7146d`).

## Remaining Known Limitations

- `T4` radial benchmark at $\gamma = 0.25$ remains slightly under-resolved (`single = 0.736710`) due to the steep $s = 9$ peak; all $\gamma \ge 0.50$ single-state benchmarks match Theorem 2 within $0.3\%$.
- `T4` `dimer` at $\gamma = 1.00$ (`L=28, 36`) passes `well_resolved = true` (`rim = 2.7e-2`–`2.8e-2 < 0.05`), but the bumps continue separating slowly during SCF iterations, reflecting repulsive interaction rather than a localized multi-well extremizer.
- `T3` two-soliton midpoint quadrature has a $\sim 4\text{–}12\times 10^{-12}$ spline-tail floor at $L \ge 14$ across $\gamma \in [0.75, 1.10]$; all FGL-illustration beats ($\gamma = 1.15, L=9$: `+1.189e-8`; $\gamma = 1.20, L=7$: `+1.110e-6`; $\gamma = 1.50, L=5$: `+1.808e-4`) exceed this floor by $10^3\text{–}10^7\times$.
- Strictly a partial result: the interval $\gamma \in (\gamma_0, 1]$ (including $\gamma = 1$) remains open.
