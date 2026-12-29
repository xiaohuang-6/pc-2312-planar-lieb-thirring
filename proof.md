# Planar Lieb–Thirring One-Bound-State Optimality ($0 < \gamma \le 1$): Certified Partial Result for PC-2312

## Scope and Status Update (Post-2026-12-05)

**PC-2312** (`PC-002312`) asks whether, for every $0 < \gamma \le 1$, the sharp two-dimensional Lieb–Thirring constant
$$L_{\gamma,2} := \sup_{\substack{0 \le V \in L^{\gamma+1}(\mathbb{R}^2) \\ V \not\equiv 0}} \frac{\sum_{j=1}^\infty |E_j(-\Delta - V)|^\gamma}{\int_{\mathbb{R}^2} V(x)^{\gamma+1}\,dx}$$
equals the one-bound-state (Keller–Lieb–Thirring) constant
$$L_{\gamma,2}^{(1)} := \sup_{\substack{0 \le V \in L^{\gamma+1}(\mathbb{R}^2) \\ V \not\equiv 0}} \frac{|E_1(-\Delta - V)|^\gamma}{\int_{\mathbb{R}^2} V(x)^{\gamma+1}\,dx},$$
where $E_1 \le E_2 \le \cdots < 0$ are the negative eigenvalues of $H = -\Delta - V$ on $L^2(\mathbb{R}^2)$ counted with multiplicity.

This submission is strictly a **partial result**:

1. **Major post-cutoff breakthrough (`arXiv:2612.36743v1`, 22 Dec 2026):** Seventeen days after PC-2312's `2026-12-05` check date, **Rupert L. Frank and Paata Ivanisvili** proved (*Theorem 1.1*) that there exists $\gamma_0 > 0$ such that for all $0 < \gamma \le \gamma_0$ and all $0 \le V \in L^{\gamma+1}(\mathbb{R}^2)$,
   $$\sum_{j=1}^\infty k_j(V)^{2\gamma} \le L_{\gamma,2}^{(1)} \int_{\mathbb{R}^2} V(x)^{\gamma+1}\,dx,$$
   with equality for nonzero $V$ if and only if $V$ is a one-particle optimizer. They also establish a quantitative decomposition of almost optimizers into disjoint single-bound-state wells (*Theorem 2.1*). However, they explicitly note that their proof yields an in-principle explicit $\gamma_0$ that is probably far from optimal, and **no prediction of the optimal $\gamma_0$ is known**.
2. **Remaining open interval:** Whether $L_{\gamma,2} = L_{\gamma,2}^{(1)}$ holds for all $\gamma \in (\gamma_0, 1]$ — in particular at the critical exponent $\gamma = 1$ — remains **open**.
3. **Related late-2026 progress:** **M. Baur** (`arXiv:2611.21347v1`, 16 Nov 2026) established the three-term small-$\gamma$ expansion of $L_{\gamma,2}^{(1)}$ and left open a factor-$e$ gap with Lieb's upper bound (now closed for $0 < \gamma \le \gamma_0$ by Frank–Ivanisvili). **L. Read and M. R. Schulz** (`arXiv:2609.10478v2`, 14 Sep 2026) proved $L_{1,1} = 4/(3\sqrt{3}\pi)$ and the universal dimensional-lifting bound $L_{1,d} \le (2/\sqrt{3}) L_{1,d}^{\mathrm{cl}}$ for all $d \ge 1$. **J. W. Peteranderl** (`arXiv:2612.37724v1`, 22 Dec 2026) settled the Lieb–Thirring conjecture down to $\gamma = 1$ in sufficiently large dimensions via compensated dimensional lifting, which does not resolve $d=2$, $\gamma \le 1$.

Our independent results below comprise **five analytical/numerical theorems**, an **ISO C++17 cross-check**, and a **dynamic primary-source audit** covering 17 verified sources. **Scope of novelty on the open range $\gamma \in (\gamma_0, 1]$:** we prove **no** new theorem resolving $L_{\gamma,2} = L_{\gamma,2}^{(1)}$ on $(\gamma_0, 1]$; our contributions on that range are explicit certified/numerical computations, an explicit corollary combining HLW (2000) and Read–Schulz (2026) for $1/2 \le \gamma < 1$, anti-aliased multi-bound-state numerical evidence (now including 5/5 well-resolved non-radial 2D runs at $\gamma = 1$), and exact extremality checks of Lieb's convex Birman–Schwinger hinge. Numerical non-violation on $\gamma \le 1$ is reported strictly as evidence, never as a proof on $(\gamma_0, 1]$.

---

## Theorem 1: Exact Duality, Scaling, Critical Exponent, and Analytic Bounds

Verified symbolically in `SymPy 1.14.0` and numerically at 80 decimal digits in `python-flint 0.9.0` Arb (`scripts/prove_theorem_1.py`, `data/results_t1.json`).

### 1.1 Pohozaev/Nehari Identities and Keller–Lieb–Thirring Duality in $d=2$

Let $s = 1 + 2/\gamma$ (so $2(\gamma+1)/\gamma = s+1$) and let $Q_s > 0$ be the unique positive radial vanishing solution of $-\Delta Q + Q = Q^s$ on $\mathbb{R}^2$. Put $T = \int_{\mathbb{R}^2} |\nabla Q|^2$, $M = \int_{\mathbb{R}^2} Q^2$, and $U = \int_{\mathbb{R}^2} Q^{s+1}$. Stationarity of the scaled energy functional $E(\lambda) = \frac{1}{2}\lambda^{2-d}T + \frac{1}{2}\lambda^{-d}M - \frac{1}{s+1}\lambda^{-d}U$ at $\lambda = 1$ together with the Nehari identity $T + M = U$ gives, in $d=2$,
$$T = \frac{1}{\gamma} M, \qquad U = \frac{\gamma + 1}{\gamma} M.$$
By Hölder's inequality and the sharp Gagliardo–Nirenberg inequality $\|u\|_{L^{s+1}}^{s+1} \le C_{s,2} \|\nabla u\|_2^{s-1} \|u\|_2^2$ (attained at $Q_s$, with $C_{s,2} = U / (T^{1/\gamma} M)$), minimizing $x - A x^{\theta}$ with $\theta = 1/(\gamma+1)$ yields the exact identity
$$L_{\gamma,2}^{(1)} = \frac{\gamma}{(\gamma + 1)\, \|Q_s\|_{L^2(\mathbb{R}^2)}^2}, \qquad L_{1,2}^{(1)} = \frac{1}{2\, \|Q_3\|_{L^2(\mathbb{R}^2)}^2},$$
with the equivalent variational characterization for every nonzero $u \in H^1(\mathbb{R}^2)$:
$$L_{\gamma,2}^{(1)} \ge \frac{\gamma^\gamma}{(\gamma + 1)^{\gamma+1}} \cdot \frac{\left(\int_{\mathbb{R}^2} |u|^{s+1}\right)^\gamma}{\left(\int_{\mathbb{R}^2} |\nabla u|^2\right) \left(\int_{\mathbb{R}^2} |u|^2\right)^\gamma}.$$
The dual kinetic Lieb–Thirring constant satisfies $L_{\gamma,2} K_{\gamma,2} = \frac{1}{\gamma+1}\left(\frac{\gamma}{\gamma+1}\right)^\gamma$, giving
$$K_{\gamma,2}^{(1)} = \frac{\gamma^{\gamma-1}}{(\gamma + 1)^\gamma}\, \|Q_s\|_{L^2(\mathbb{R}^2)}^2, \qquad K_{1,2}^{(1)} = \frac{1}{2}\,\|Q_3\|_{L^2(\mathbb{R}^2)}^2.$$
In $d=2$, the semiclassical constant simplifies to
$$L_{\gamma,2}^{\mathrm{cl}} = \frac{1}{4\pi}\,\frac{\Gamma(\gamma+1)}{\Gamma(\gamma+2)} = \frac{1}{4\pi(\gamma+1)}, \qquad L_{1,2}^{\mathrm{cl}} = \frac{1}{8\pi} = 0.03978873577297383\ldots$$

### 1.2 Critical FGL Exponent, Aizenman–Lieb Lifting, and HLW Slicing ($1/2 \le \gamma < 1$)

In the dual density-matrix formulation, the potential exponent $p = (\gamma + d/2)/(\gamma + d/2 - 1)$ equals $2$ iff $\gamma = 2 - d/2$ (giving $3/2, 1, 1/2, 0$ for $d = 1, 2, 3, 4$). Thus $\gamma = 1$ is precisely the critical Frank–Gontier–Lewin exponent in $d = 2$ where the quadratic overlap $Q_1^2 Q_2^2$ collides with the orthogonalization rate $e^{-2L}$.

By the Aizenman–Lieb Beta-function identity verified symbolically,
$$\frac{B(\gamma_0 + 1 + d/2,\, \gamma - \gamma_0)}{B(\gamma_0 + 1,\, \gamma - \gamma_0)} = \frac{L_{\gamma,d}^{\mathrm{cl}}}{L_{\gamma_0,d}^{\mathrm{cl}}} \qquad (\gamma > \gamma_0),$$
so Read–Schulz (`arXiv:2609.10478v2`, Theorem 2) extends from $\gamma = 1$ to all $\gamma \ge 1$ as $L_{\gamma,2} \le (2/\sqrt{3}) L_{\gamma,2}^{\mathrm{cl}}$ (giving $L_{1,2} \le 1/(4\sqrt{3}\pi) = 0.04594407461848267\ldots$), but cannot lift downward to $\gamma < 1$.

For **$1/2 \le \gamma < 1$**, dimensional slicing via **Hundertmark–Laptev–Weidl** (`arXiv:math-ph/9906013v1`, DOI `10.1007/s002220000077`, Corollary 3.5 & proof of Theorem 4.1) gives the operator-valued constant $L_{1/2,1}^{\mathrm{op}} = 2 L_{1/2,1}^{\mathrm{cl}} = 1/2$ and hence, because $L_{1/2,1}^{\mathrm{cl}} L_{1,1}^{\mathrm{cl}} = \frac{1}{4}\cdot\frac{2}{3\pi} = \frac{1}{6\pi} = L_{1/2,2}^{\mathrm{cl}}$ (verified symbolically in `SymPy`),
$$L_{1/2,2} \le \frac{1}{2}\, L_{1,1}, \qquad \frac{L_{1/2,2}}{L_{1/2,2}^{\mathrm{cl}}} \le 2\,\frac{L_{1,1}}{L_{1,1}^{\mathrm{cl}}}.$$
(Note that Frank's survey `arXiv:2007.09326`, Section 4.5, p. 19 writes the shorthand $L_{1/2,d} \le 2 L_{1,d-1}$ for the ratio factor `2` — giving $L_{\gamma,d} \le 2.912\, L_{\gamma,d}^{\mathrm{cl}}$ for $1/2 \le \gamma < 1, d \ge 2$ when combined with FHJN's `1.456` and Aizenman–Lieb; exact $2\times 1.45579 = 2.91158$. With Corso–Ried 2025 `1.44655`, this becomes `2.89310`.) Plugging in the sharp scalar 1D constant $L_{1,1} = \frac{4}{3\sqrt{3}\pi} = \frac{2}{\sqrt{3}} L_{1,1}^{\mathrm{cl}}$ from Read–Schulz (`arXiv:2609.10478v2`, Theorem 1) and applying Aizenman–Lieb monotonicity gives
$$L_{\gamma,2} \le \frac{4}{\sqrt{3}}\, L_{\gamma,2}^{\mathrm{cl}} \approx 2.309401\, L_{\gamma,2}^{\mathrm{cl}} \qquad \left(\frac{1}{2} \le \gamma < 1\right),$$
in particular $L_{1/2,2} \le \frac{2}{3\sqrt{3}\pi} = 0.12251753231595379\ldots$ (cross-checked in 80-dps Arb and C++17).

### 1.3 Optimized Lieb Birman–Schwinger Bound and Baur Lower Bound (80-dps Arb)

For $f(s) = (s - a)_+$, $c_f = e^{-a} - a E_1(a)$ satisfies $c_f'(a) = -E_1(a)$ (verified in `flint.arb` via `-(-a).ei() == arb.expint(a, 1) == arb.gamma_upper(a, 0)` to $< 5\times 10^{-80}$). Stationarity of Lieb's bound
$$L_{\gamma,2}^{\mathrm{Lieb}}(a) = \frac{\Gamma(1+\gamma)\, a^{-\gamma}}{4\pi\gamma(1+\gamma)(e^{-a} - a E_1(a))}$$
holds iff $a E_1(a) / (e^{-a} - a E_1(a)) = \gamma$ (solved by log-space bisection to residual $< 10^{-35}$). Across all 25 grid exponents $\gamma \in [0.001, 1.5]$, Baur's Proposition 2.1 lower bound strictly exceeds Corollary 2.2 (with log-ratio remainder series $\frac{1}{2}\gamma^2 + \frac{5}{2}\gamma^3 - \frac{47}{12}\gamma^4 + O(\gamma^5)$) and stays strictly below $L_{\gamma,2}^{\mathrm{Lieb}}(a_*)$. At $\gamma = 10^{-4}$, $L_{\gamma,2}^{\mathrm{Lieb}}(a_*) / L_{\gamma,2}^{\mathrm{Baur,Prop2.1}} = 2.718844347$ (within $5.63\times 10^{-4}$ of $e = 2.718281828$).

| $\gamma$ | $L_{\gamma,2}^{\mathrm{cl}}$ | Baur Prop. 2.1 LB | Baur Cor. 2.2 LB | $a_{\mathrm{opt}}$ | Lieb BS UB | Lieb/Baur | RS+AL UB ($\gamma \ge 1$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.001$ | $0.07949797$ | $29.4732437$ | $29.4725602$ | $0.00011795$ | $80.2637248$ | $2.72327$ | — |
| $0.01$ | $0.07878958$ | $3.06027808$ | $3.05720108$ | $0.00170445$ | $8.44779269$ | $2.76047$ | — |
| $0.05$ | $0.07578807$ | $0.67254445$ | $0.66574967$ | $0.01226148$ | $1.95459119$ | $2.90626$ | — |
| $0.10$ | $0.07234316$ | $0.35827264$ | $0.34978119$ | $0.02973511$ | $1.10845391$ | $3.09388$ | — |
| $0.25$ | $0.06366198$ | $0.14921462$ | $0.13852489$ | $0.09879997$ | $0.56805487$ | $3.80697$ | — |
| $0.50$ | $0.05305165$ | $0.06283932$ | $0.04504578$ | $0.24721890$ | $0.36323697$ | $5.78041$ | — |
| $0.75$ | $0.04547284$ | $0.03026432$ | $-0.00097825$ | $0.42065479$ | $0.28432667$ | $9.39478$ | — |
| $0.90$ | $0.04188288$ | $0.01982750$ | $-0.02160371$ | $0.53274957$ | $0.25533854$ | $12.8780$ | — |
| $1.00$ | $0.03978874$ | $0.01498735$ | $-0.03379588$ | $0.61005779$ | $0.24008437$ | $16.0191$ | $0.04594407$ |
| $1.10$ | $0.03789403$ | $0.01133533$ | $-0.04510242$ | $0.68912038$ | $0.22713674$ | $20.0379$ | $0.04375626$ |
| $1.165$ | $0.03675634$ | $0.00945402$ | $-0.05207373$ | $0.74134982$ | $0.21970253$ | $23.2391$ | $0.04244256$ |
| $1.20$ | $0.03617158$ | $0.00857360$ | $-0.05572245$ | $0.76972519$ | $0.21597188$ | $25.1903$ | $0.04176734$ |
| $1.50$ | $0.03183099$ | $0.00370041$ | $-0.08469906$ | $1.01915407$ | $0.18992770$ | $51.3262$ | $0.03675526$ |

---

## Theorem 2: Radial Ground-State Solitons, Crossover $\gamma_{\mathrm{c},2}$, and Exact Rational Lower Bounds

Computed in `scripts/prove_theorem_2.py` (`data/results_t2.json`) with adaptive `DOP853` (`rtol=1e-13, atol=1e-15`), 45-dps `mpmath` RK4 shooting matched to a strictly positive Bessel-$K_0$ tail at $r_{\mathrm{stop}} \approx 14.0$, and zero-quadrature-error exact rational-Laguerre variational bounds certified in 80-dps `flint.arb`.

### 2.1 High-Precision `mpmath` Key Solitons

- **2D Townes soliton ($\gamma = 1, s = 3$):**
  $$Q_3(0) = 2.2062008342, \qquad \|Q_3\|_2^2 = 11.7008965636, \qquad A_{K_0} = 2.806067,$$
  $$L_{1,2}^{(1)} = 0.042731768227, \qquad \frac{L_{1,2}^{(1)}}{L_{1,2}^{\mathrm{cl}}} = 1.0739664731, \qquad K_{1,2}^{(1)} = 5.8504482818,$$
  with Pohozaev residual $2.26\times 10^{-8}$ and Nehari residual $3.39\times 10^{-8}$. (Independent `DOP853`: $Q_3(0) = 2.20620086$, $\|Q_3\|_2^2 = 11.70089652$, Pohozaev residual $2.62\times 10^{-13}$; C++17 `long double` RK4: $Q_3(0) = 2.2062008643$, $\|Q_3\|_2^2 = 11.7008965249$.)
- **$\gamma = 0.5$ ($s = 5$):** $Q_5(0) = 2.0002887031$, $\|Q_5\|_2^2 = 3.9834480463$, $A_{K_0} = 1.247467$, $L_{0.5,2}^{(1)} = 0.083679598543$, $L_{0.5,2}^{(1)} / L_{0.5,2}^{\mathrm{cl}} = 1.5773232722$.
- **Critical one-particle crossover:** $\gamma_{\mathrm{c},2} = 1.165378075091$ (`DOP853`, ratio $L_{\gamma,2}^{(1)} / L_{\gamma,2}^{\mathrm{cl}} = 0.999999999999987$), sharpening Levitt's (2014) $\gamma_{\mathrm{c},2,1} \approx 1.165$. Across all 27 grid values $\gamma \in [0.05, 1.5]$, $L_{\gamma,2}^{(1)} / L_{\gamma,2}^{\mathrm{cl}}$ is strictly decreasing and strictly exceeds $1$ for all $\gamma \le 1$.

### 2.2 Small-$\gamma$ Agreement with Baur (2026) and Selected Grid Values

| $\gamma$ | $Q_s(0)$ | $\|Q_s\|_2^2$ | $L_{\gamma,2}^{(1)}$ | $L_{\gamma,2}^{(1)}/L_{\gamma,2}^{\mathrm{cl}}$ | Baur 3-term | Rel. diff. | Pohozaev res. |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $1.64447263$ | $0.07062147$ | $0.6742857394$ | $8.89699073$ | $0.66867716$ | $+8.3178\times 10^{-3}$ | $5.68\times 10^{-8}$ |
| $0.10$ | $1.68132732$ | $0.25113383$ | $0.3619945957$ | $5.00385408$ | $0.35563618$ | $+1.7565\times 10^{-2}$ | $6.31\times 10^{-8}$ |
| $0.25$ | $1.82049537$ | $1.25319233$ | $0.1595924225$ | $2.50687191$ | $0.15316235$ | $+4.0291\times 10^{-2}$ | $7.40\times 10^{-12}$ |
| $0.50$ | $2.00028994$ | $3.98344747$ | $0.0836796108$ | $1.57732350$ | $0.07432069$ | $+1.1184\times 10^{-1}$ | $9.45\times 10^{-13}$ |
| $0.75$ | $2.12066182$ | $7.56892834$ | $0.0566224714$ | $1.24519318$ | $0.04293413$ | $+2.4175\times 10^{-1}$ | $3.63\times 10^{-13}$ |
| $0.90$ | $2.17513707$ | $9.99591806$ | $0.0473877644$ | $1.13143520$ | $0.03109114$ | $+3.4390\times 10^{-1}$ | $3.63\times 10^{-13}$ |
| $0.95$ | $2.19113127$ | $10.84057906$ | $0.0449403564$ | $1.10123749$ | $0.02779634$ | $+3.8148\times 10^{-1}$ | $3.27\times 10^{-13}$ |
| $1.00$ | $2.20620086$ | $11.70089652$ | $0.0427317684$ | $1.07396648$ | $0.02475395$ | $+4.2071\times 10^{-1}$ | $2.62\times 10^{-13}$ |
| $1.10$ | $2.23387153$ | $13.46411687$ | $0.0389041130$ | $1.02665535$ | $0.01930240$ | $+5.0385\times 10^{-1}$ | $2.22\times 10^{-13}$ |
| $1.15$ | $2.24660478$ | $14.36507429$ | $0.0372350125$ | $1.00600428$ | $0.01684397$ | $+5.4763\times 10^{-1}$ | $1.86\times 10^{-13}$ |
| $1.165$ | $2.25029404$ | $14.63768810$ | $0.0367616957$ | $1.00014576$ | $0.01613682$ | $+5.6104\times 10^{-1}$ | $1.90\times 10^{-13}$ |
| $1.20$ | $2.25867990$ | $15.27777591$ | $0.0357024837$ | $0.98703141$ | $0.01453735$ | $+5.9282\times 10^{-1}$ | $1.45\times 10^{-13}$ |
| $1.50$ | $2.31979877$ | $20.96161543$ | $0.0286237481$ | $0.89924157$ | $0.00312569$ | $+8.9080\times 10^{-1}$ | $3.81\times 10^{-14}$ |

### 2.3 Zero-Quadrature-Error Certified Rational-Laguerre Lower Bounds

Using radial trial functions $u(r) = e^{-r^2/2} \sum_{k=0}^{5} c_k r^{2k}$ with exact `Fraction` coefficients and exact polynomial moments evaluated in 80-dps `flint.arb` (zero quadrature error):

| $\gamma$ | $p = s+1$ | Certified $L_{\gamma,2}^{(1)}$ LB | Certified LB$/L_{\gamma,2}^{\mathrm{cl}}$ | Gap to ODE $L_{\gamma,2}^{(1)}$ |
|---:|---:|---:|---:|---:|
| $1/1$ | $4$ | $0.042647427485$ | $1.0718467590$ | $8.434\times 10^{-5}$ |
| $2/3$ | $5$ | $0.062995694800$ | $1.3193787466$ | $4.827\times 10^{-4}$ |
| $1/2$ | $6$ | $0.082209527836$ | $1.5496130922$ | $1.470\times 10^{-3}$ |
| $1/3$ | $8$ | $0.116670591037$ | $1.9548345156$ | $5.850\times 10^{-3}$ |
| $1/4$ | $10$ | $0.145956415497$ | $2.2926780133$ | $1.364\times 10^{-2}$ |

---

## Theorem 3: Exact Two-Soliton Interaction Around the Critical Exponent $\gamma = 1$

Verified symbolically in `SymPy` and integrated across 2D midpoint grids in `scripts/prove_theorem_3.py` (`data/results_t3.json`).

For two identical optimizers placed at $\pm \frac{L}{2} e_1$ with $V_L = Q_1^{s-1} + Q_2^{s-1}$, put $S = M^{-1}\int Q_1 Q_2$, $I_1 = \int Q_1 Q_2^s$, and $I_2 = \int Q_1^2 Q_2^{s-1}$. The exact $\mathbb{Z}_2$-symmetric $2\times 2$ Rayleigh–Ritz eigenvalues are
$$E_\pm(L) = -1 - \frac{I_2 \pm I_1}{M(1 \pm S)}.$$
At the critical exponent $\gamma = 1$ ($s=3$, $L_{1,2}^{(1)} = 1/(2M)$), the potential-form excess over $L_{1,2}^{(1)} \int V_L^2 = 2 + I_2/M$ simplifies exactly to
$$-(E_+ + E_-) - L_{1,2}^{(1)} \int_{\mathbb{R}^2} V_L^2 = \frac{I_2(1 + S^2) - 2 S I_1}{M(1 - S^2)},$$
and the dual kinetic ansatz $\psi_\pm = (Q_1 \pm Q_2)/\sqrt{2M(1 \pm S)}$ gives numerator
$$M(1 - S^2)^2\!\left(K_{1,2}^{(1)}\int \rho^2 - T\right) = I_2(1 + 2S^2) - 2 S I_1 - 2 S^3 I_1 + 2 M S^4.$$

Since $Q_3(r) \sim A_{K_0} \sqrt{\pi/(2r)}\, e^{-r}$, we have $S \sim C_S \sqrt{L}\, e^{-L}$ and $I_1 \sim C_1 L^{-1/2} e^{-L}$, so $2 S I_1 \sim C e^{-2L}$ dominates $I_2 \sim C' L^{-1/2} e^{-2L}$ asymptotically. Numerically at $\gamma = 1$:

| $L$ | $S$ | $I_{1,3}$ | $I_{2,2}$ | $2 S I_{1,3}/I_{2,2}$ | Optimal-$\alpha$ excess |
|---:|---:|---:|---:|---:|---:|
| $2.0$ | $4.417\times 10^{-1}$ | $5.328$ | $2.787$ | $1.6892$ | $-5.886\times 10^{-2}$ |
| $4.0$ | $9.060\times 10^{-2}$ | $5.519\times 10^{-1}$ | $6.251\times 10^{-2}$ | $1.5996$ | $-1.558\times 10^{-3}$ |
| $6.0$ | $1.538\times 10^{-2}$ | $6.159\times 10^{-2}$ | $1.137\times 10^{-3}$ | $1.6665$ | $-3.234\times 10^{-5}$ |
| $8.0$ | $2.432\times 10^{-3}$ | $7.251\times 10^{-3}$ | $2.002\times 10^{-5}$ | $1.7616$ | $-6.516\times 10^{-7}$ |
| $10.0$ | $3.705\times 10^{-4}$ | $8.802\times 10^{-4}$ | $3.508\times 10^{-7}$ | $1.8597$ | $-1.288\times 10^{-8}$ |
| $12.0$ | $5.519\times 10^{-5}$ | $1.090\times 10^{-4}$ | $6.150\times 10^{-9}$ | $1.9554$ | $-2.424\times 10^{-10}$ |
| $14.0$ | $8.096\times 10^{-6}$ | $1.368\times 10^{-5}$ | $1.081\times 10^{-10}$ | $2.0490$ | $+3.866\times 10^{-12}$ (tail floor) |

At $L \ge 14$ the `r_stop = 16` spline-tail floor reaches $\sim 4\text{–}12\times 10^{-12}$ across all $\gamma \in [0.75, 1.10]$ (all flagged `beats=False`). Unequal-scale pairs $Q_1^2 + \lambda^2 Q_2(\lambda(x - L e_1))^2$ at $\gamma = 1$ ($\lambda \in \{0.5, 0.25\}$, $L \in \{5, 8, 12\}$) are strictly negative throughout (e.g., $-2.363\times 10^{-6}$ at $\lambda=0.5, L=12$ and $-4.014\times 10^{-4}$ at $\lambda=0.25, L=12$).

By contrast, for **$\gamma > 1$**, Frank, Gontier, and Lewin (`arXiv:2002.04964v3`, Theorem 2) **already proved** that $L_{\gamma,2}^{(1)} < L_{\gamma,2}^{(2)} \le L_{\gamma,2}$ for all $\gamma > 1$ in $d = 2$ (disproving Levitt's 2014 conjecture that $L_{\gamma,2} = L_{\gamma,2}^{(1)}$ up to $\gamma_{\mathrm{c},2} \approx 1.165$). Our variational two-soliton evaluation below is strictly a **numerical illustration of FGL Theorem 2, NOT a new disproof**:

- $\gamma = 1.15 < \gamma_{\mathrm{c},2}$: switches from $-4.581\times 10^{-8}$ at $L=8.0$ to **$+1.189\times 10^{-8}$** at $L = 9.0$ and $+4.282\times 10^{-9}$ at $L = 10.0$ (`beats=True`).
- $\gamma = 1.20$: **$+1.110\times 10^{-6}$** at $L = 7.0$ (`beats=True`).
- $\gamma = 1.50$: **$+1.808\times 10^{-4}$** at $L = 5.0$ (`beats=True`).

On the remaining open interval $\gamma \in (\gamma_0, 1]$, this section does **not** prove $L_{\gamma,2} = L_{\gamma,2}^{(1)}$; its new content consists solely of explicit numerical values of the equal-scale overlap ratio $2 S I_{1,3}/I_{2,2}$ and unequal-scale checks at $\gamma = 1$, all consistent with one-bound-state optimality.

---

## Theorem 4: Multi-Bound-State 2D Optimization and Anti-Aliasing Audit

Executed in `scripts/prove_theorem_4.py` (`data/results_t4.json`, `data/radial_candidates_t4.json`).

### 4.1 Monotonicity of Levitt's Fixed-Point Map

For $A \mapsto \operatorname{Tr} A_-^\gamma$, $f(t) = (-t)^\gamma$ ($t<0$) has $f''(t) = \gamma(\gamma-1)(-t)^{\gamma-2}$, which is nonnegative iff $\gamma \ge 1$. Combined with Hölder's inequality for conjugate exponents $((\gamma+1)/\gamma,\, \gamma+1)$ (verified in `SymPy`), the fixed-point map $V_{\mathrm{new}} = c\,(\sum_j |E_j|^{\gamma-1} |\psi_j|^2)^{1/\gamma}$ is strictly monotone for $\gamma \ge 1$ (`monotone_violations_ge1 = 0` across every $\gamma \ge 1$ radial run). For $0 < \gamma < 1$, $f$ is concave, so we use damped updates with line search.

### 4.2 Summary Across Three Distinct 2D Potential Families

Across $\gamma \le 1$, **no** well-resolved multi-bound-state potential in any family exceeded $L_{\gamma,2}^{(1)}$:

- **Radial multi-bound-state SCF** ($m = 0, \dots, 3$, $N = 2\text{–}16$, modes `two_s`, `ring_sp`, `ring_wide`, `multi_disk`, `double_shell`): max ratio on $\gamma \le 1$ is **$0.972881$** ($\gamma = 1.00$, `ring_sp`, $N = 8$). The radial multi-state branch stays below $1$ at $\gamma = 1.150$ ($0.993753$), $1.160$ ($0.996867$), and $1.165$ ($0.998603$), crossing above $1$ at $\gamma = 1.200$ ($1.010661$) and $\gamma = 1.250$ ($1.027245$), matching Levitt (2014) Table 1. (Caveat: at $\gamma = 0.25$, the sharp $s=9$ spike under-resolved the single-state benchmark to $0.7367$; all $\gamma \ge 0.50$ single-state benchmarks agree with Theorem 2 within $0.3\%$.)
- **Full 2D FFT non-radial SCF** (`dimer`, `dimer_asym`, `triangle`, `square4`, `ring_pert`, re-evaluated on a $2\times$ finer zero-padded grid $2M$; at $\gamma = 1.00$ upgraded to $L_{\mathrm{box}}=28, M=80$ for the four multi-center geometries and $L_{\mathrm{box}}=16, M=64$ for `ring_pert`): **all 5/5 runs at $\gamma = 1.00$ now satisfy `well_resolved = true`** (`nyq_c < 0.45`, `rim < 0.05`, $|Q_{2M} - Q_M|/Q_{2M} < 0.02$), with max ratio **`0.996719`** across all 16 resolved runs on $\gamma \le 1$ (and also `0.996719` across all 25 runs after $2M$ refinement). Table below gives both the 5 baseline $\gamma = 1.00$ runs and 6 larger-box / finer-mesh convergence runs (6/6 `well_resolved = true`, max **`0.997274`**):

| Geometry | $L_{\mathrm{box}}$ | $M$ | $N$ | Coarse/$L_{1,2}^{(1)}$ | $2M$-refined/$L_{1,2}^{(1)}$ | Rel. diff. | $h\sqrt{|E_1|}$ | Rim prob. | `well_resolved` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `dimer` | $28$ | $80$ | $4$ | $0.996719$ | $0.996719$ | $2.33\times 10^{-7}$ | $0.346$ | $2.83\times 10^{-2}$ | `True` |
| `dimer` | $36$ | $96$ | $4$ | $0.997282$ | $0.997274$ | $7.96\times 10^{-6}$ | $0.376$ | $2.69\times 10^{-2}$ | `True` |
| `dimer_asym` | $28$ | $80$ | $4$ | $0.977596$ | $0.977596$ | $1.88\times 10^{-7}$ | $0.326$ | $1.07\times 10^{-5}$ | `True` |
| `dimer_asym` | $36$ | $96$ | $4$ | $0.976881$ | $0.976881$ | $5.21\times 10^{-7}$ | $0.351$ | $3.67\times 10^{-7}$ | `True` |
| `triangle` | $28$ | $80$ | $4$ | $0.985365$ | $0.985363$ | $2.32\times 10^{-6}$ | $0.383$ | $7.85\times 10^{-8}$ | `True` |
| `triangle` | $36$ | $96$ | $4$ | $0.985444$ | $0.985437$ | $7.43\times 10^{-6}$ | $0.411$ | $3.73\times 10^{-10}$ | `True` |
| `square4` | $28$ | $80$ | $5$ | $0.987937$ | $0.987936$ | $7.39\times 10^{-7}$ | $0.375$ | $4.23\times 10^{-8}$ | `True` |
| `square4` | $36$ | $96$ | $5$ | $0.987993$ | $0.987990$ | $2.97\times 10^{-6}$ | $0.402$ | $1.62\times 10^{-10}$ | `True` |
| `ring_pert` | $16$ | $64$ | $4$ | $0.995548$ | $0.995547$ | $5.68\times 10^{-7}$ | $0.336$ | $4.52\times 10^{-7}$ | `True` |
| `ring_pert` | $16$ | $88$ | $4$ | $0.995547$ | $0.995547$ | $4.48\times 10^{-10}$ | $0.245$ | $2.94\times 10^{-7}$ | `True` |
| `ring_pert` | $20$ | $80$ | $4$ | $0.995548$ | $0.995547$ | $5.76\times 10^{-7}$ | $0.336$ | $2.40\times 10^{-9}$ | `True` |

  *(Caveat: on `dimer`, the two bumps continue to repel outward slowly during 30 SCF iterations, leaving `rim` at $2.7\text{–}2.8\times 10^{-2}$ — below the $0.05$ cutoff so `well_resolved = True`, but representing a non-stationary separating-bump snapshot consistent with Theorem 3 and Levitt 2014 rather than a localized multi-well extremizer.)*
- **2D periodic square and triangular Bloch-band lattices** ($a \in \{4.0, 5.5, 7.5\}$, $v_0 \in \{1.5, 3.0, 5.0\}$, $5\times 5$ Monkhorst–Pack grid): max on $\gamma \le 1$ is **$0.987573$** ($\gamma = 0.90$, square lattice, $a=7.5, v_0=1.5$).

### 4.3 Caught Nyquist Aliasing Probe ($\gamma = 0.50$, `ring_pert`)

An initial coarse run at $M = 44$ ($h = 0.3636$) gave an apparent ratio $1.111473$ for $\gamma = 0.50$ `ring_pert`. Testing the exact single-state soliton $Q_5^4$ rescaled to $\lambda = 2.35$ reproduced the same artifact (`1.067936` at $M=88$), confirming undersampling of narrow $s=5$ spikes on a band-limited FFT Laplacian. Systematic refinement collapses the ratio strictly below $1$:

| $M$ | $h = 16/M$ | Coarse ratio/$L_{0.5,2}^{(1)}$ | $2M$-refined ratio/$L_{0.5,2}^{(1)}$ | $h\sqrt{|E_1|}$ | $E_1$ |
|---:|---:|---:|---:|---:|---:|
| $44$ | $0.3636$ | $1.032774$ | $0.847366$ | $0.876$ | $-5.805$ |
| $64$ | $0.2500$ | $1.110114$ | $0.871924$ | $0.647$ | $-6.687$ |
| $88$ | $0.1818$ | $0.997179$ | $0.958526$ | $0.423$ | $-5.418$ |
| $128$ | $0.1250$ | $0.994669$ | $0.991036$ | $0.290$ | $-5.393$ |

---

## Theorem 5: Extremality of Lieb's Hinge Function and Unified Bounds Synthesis

Verified in `scripts/prove_theorem_5.py` (`data/results_t5.json`).

In Lieb's 2D Birman–Schwinger inequality, for any nonnegative convex $f$ with $f(0) = 0$,
$$L_{\gamma,2} \le \frac{\Gamma(1+\gamma)}{4\pi}\,\frac{I_\gamma(f)}{c_f(f)}, \qquad I_\gamma(f) = \int_0^\infty f(s) s^{-2-\gamma}\,ds, \qquad c_f(f) = \int_0^\infty e^{-s} f(s) s^{-1}\,ds.$$
By the exact mediant identity
$$\frac{A_1 + w A_2}{B_1 + w B_2} - \frac{A_1}{B_1} = \frac{w(A_2 B_1 - A_1 B_2)}{B_1(B_1 + w B_2)} \ge 0 \qquad (A_2/B_2 \ge A_1/B_1,\, w > 0)$$
and the Choquet representation of convex functions as positive superpositions of hinges $(s - a)_+$, **no** nonnegative convex function with at-most-linear growth at infinity can beat $\inf_{a>0} L_{\gamma,2}^{\mathrm{Lieb}}(a)$. Testing superlinear power hinges $f(s) = (s - a)_+^p$ ($1 \le p < 1 + \gamma$, for which $I_\gamma = a^{p-1-\gamma} B(p+1, 1+\gamma-p)$) at $\gamma \in \{0.10, 0.25, 0.50, 0.75, 1.00\}$ yields **0.00%** improvement over $p = 1$ at every tested $\gamma$, and matches Theorem 1's 80-dps Arb bound to $< 10^{-6}$ (e.g., `6.033978` $\times L_{1,2}^{\mathrm{cl}}$ at $\gamma = 1$).

### Current Best Rigorous Bounds in $d = 2$

By exponent regime (all ratios expressed as $L_{\gamma,2} / L_{\gamma,2}^{\mathrm{cl}}$):

- **$\gamma \ge 1$:** Historical upper bounds at $\gamma = 1$ progressed from Dolbeault–Laptev–Loss (2008) $\pi/2 \approx 1.570796$, to Frank–Hundertmark–Jex–Nam (2021) $(0.471851)^{-1/2} \approx 1.45579$, to Corso–Ried (2025, cited in `arXiv:2609.10478v2`) $1.44655$, to **Read–Schulz (2026)** `arXiv:2609.10478v2` Theorem 2: **$2/\sqrt{3} \approx 1.154701$** (extended to $\gamma > 1$ via Aizenman–Lieb).
- **$1/2 \le \gamma < 1$:** Frank's survey (`arXiv:2007.09326`, Section 4.5, p. 19) **already established $2.912$** (via Hundertmark–Laptev–Weidl 2000 `arXiv:math-ph/9906013v1` Cor. 3.5 & Thm. 4.1 + FHJN $1.456$ + Aizenman–Lieb; exact $2\times 1.45579 = 2.91158$, or `2.89310` with Corso–Ried 2025 `1.44655`). Replacing FHJN with Read–Schulz (`arXiv:2609.10478v2`, Theorem 1: $L_{1,1}/L_{1,1}^{\mathrm{cl}} = 2/\sqrt{3}$) in the same HLW slicing + Aizenman–Lieb argument yields **$4/\sqrt{3} \approx 2.309401$** (far below the Lieb Birman–Schwinger hinge bound `6.096490–6.846856` mistakenly listed in Revision 0 of this table).
- **$0 < \gamma < 1/2$:** Optimized Lieb Birman–Schwinger hinge bound (`Lieb BS (a_opt)`) is shown below; for $0 < \gamma \le \gamma_0$, Frank & Ivanisvili (`arXiv:2612.36743v1`) close the entire gap by proving $L_{\gamma,2} = L_{\gamma,2}^{(1)}$. (Note: we do not assert that no tighter specialized constant exists for $0 < \gamma < 1/2$ outside the sources audited here.)

Our corrected unified bracket is:

| $\gamma$ | Lower bound $/L_{\gamma,2}^{\mathrm{cl}}$ | Upper bound $/L_{\gamma,2}^{\mathrm{cl}}$ | Upper-bound source | Frank (2020) Sec. 4.5 | Lieb BS ($a_{\mathrm{opt}}$) | UB/LB factor |
|---:|---:|---:|---|---:|---:|---:|
| $0.05$ | $8.896991$ | $25.790223$ | Lieb BS ($a_{\mathrm{opt}}$) | — | $25.790223$ | $2.898758$ |
| $0.10$ | $5.003854$ | $15.322167$ | Lieb BS ($a_{\mathrm{opt}}$) | — | $15.322167$ | $3.062073$ |
| $0.25$ | $2.506872$ | $8.922985$ | Lieb BS ($a_{\mathrm{opt}}$) | — | $8.922985$ | $3.559410$ |
| $0.50$ | $1.577324$ | $2.309401$ | HLW (2000) + Read–Schulz (2026) + AL | $2.912$ | $6.846856$ | $1.464126$ |
| $0.75$ | $1.245193$ | $2.309401$ | HLW (2000) + Read–Schulz (2026) + AL | $2.912$ | $6.252670$ | $1.854653$ |
| $0.90$ | $1.131435$ | $2.309401$ | HLW (2000) + Read–Schulz (2026) + AL | $2.912$ | $6.096490$ | $2.041125$ |
| $1.00$ | $1.073966$ | $1.154701$ | Read–Schulz (2026) | — | $6.033978$ | $1.075174$ |
| $1.10$ | $1.026655$ | $1.154701$ | Read–Schulz + AL | — | $5.993997$ | $1.124721$ |
| $1.15$ | $1.006004$ | $1.154701$ | Read–Schulz + AL | — | $5.980570$ | $1.147809$ |
| $1.20$ | $1.000000$ | $1.154701$ | Read–Schulz + AL | — | $5.970762$ | $1.154701$ |
| $1.50$ | $1.000000$ | $1.154701$ | Read–Schulz + AL | — | $5.966755$ | $1.154701$ |

For $0 < \gamma \le \gamma_0$, Frank & Ivanisvili (`arXiv:2612.36743v1`) close the entire factor-$e$ gap by proving $L_{\gamma,2} = L_{\gamma,2}^{(1)}$. (For completeness, replacing FHJN with Corso–Ried 2025 `1.44655` in HLW slicing gives `2.89310` on $1/2 \le \gamma < 1$, also strictly looser than $4/\sqrt{3} \approx 2.309401$.)

---

## Independent Zero-Dependency ISO C++17 Cross-Check

Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror` (`scripts/cpp_crosscheck.cpp`):

- **T1:** Composite 64-panel 16-pt Gauss–Legendre $E_1(a)$, Baur Prop. 2.1, Read–Schulz ($L_{1,2} \le 0.0459440746184827$), and HLW + Read–Schulz ($L_{1/2,2} \le 0.122517532315954$) agree with 80-dps Flint/Arb to relative error **`1.695496e-19`**.
- **T2:** Independent `long double` RK4 + bisection shooting recovers Townes $Q_3(0) = 2.20620086431896$, $\|Q_3\|_2^2 = 11.7008965248876$, $L_{1,2}^{(1)} = 0.0427317683680484$, $L_{1,2}^{(1)}/L_{1,2}^{\mathrm{cl}} = 1.07396647663969$, and crossover $\gamma_{\mathrm{c},2} = 1.16537807503883$ (`MAX_POH=1.27e-6`, `MAX_NEH=2.18e-6`).
- **T4:** Exact Sturm-sequence symmetric tridiagonal eigensolver confirms exported radial multi-bound-state potentials at $\gamma \in \{0.50, 1.00, 1.15, 1.20\}$ ($N = 4, 8, 15, 13$) with max relative error **`2.375434e-13`** (`CPP_CROSSCHECK=PASS`).

---

## Literature Audit Summary

All 17 sources listed in `data/sources_audit.json` passed HTTP `200` verification (OpenRSI problem page, 9 arXiv pages including Hundertmark–Laptev–Weidl `arXiv:math-ph/9906013v1`, and 7 Crossref DOI API records). All 4 card sources plus `arXiv:2612.36743v1`, `arXiv:2612.37724v1`, `arXiv:1206.1473`, `arXiv:2002.04963v2`, and `arXiv:math-ph/9906013v1` were downloaded into private scratch and audited from full extracted PDF/HTML text without redistributing any PDF, HTML, or `.tex` files. Note that `arXiv:2612.36743v1` (22 Dec 2026) cites an additional preprint (OpenAI, Sep 2026) for 1D $1/2 < \gamma < 1$; because we did not open or audit it, it is not relied upon for any theorem or numerical bound here.
