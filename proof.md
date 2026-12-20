# Primordial Contribution to Mergers in the Upper Pair-Instability Mass Gap (PC-007596): Certified Analytical Bounds and Exploratory Simulation Audit

**Claim type:** Partial result (`partial_result`).

This work does **not** perform a full-strain hierarchical Bayesian mixture fit to the LIGO-Virgo-KAGRA (LVK) catalog simultaneously modeling stellar-collapse, hierarchical-merger, and primordial black hole (PBH) populations with measured spins, parameter-estimation uncertainties, and injection-based selection functions. As documented in the primary 2026 literature [4, 5, 6, 7], no published catalog-wide fit simultaneously includes all three subpopulations to uniquely identify the intrinsic upper-gap primordial merger-rate fraction
$$f_{\mathrm{PBH,gap}}(z) \;\equiv\; \frac{R_{\mathrm{PBH,gap}}(z)}{R_{\mathrm{ABH,gap}}(z) + R_{\mathrm{H,gap}}(z) + R_{\mathrm{PBH,gap}}(z)},$$
for binary black hole (BBH) mergers with at least one source-frame component mass in the upper pair-instability mass gap $I_{\mathrm{gap}} = [m_L, m_U]$ (fiducially $[60, 120]\,M_\odot$, with sensitivity checks $[50, 120]\,M_\odot$ and $[45, 120]\,M_\odot$).

Instead, we contribute:
1. **A complete audit** of the exploratory 4-run early-binary Monte Carlo dataset (`data/pc7596_audit_data.json.gz`, 2,048 parameter cells, 61,440 bin records, SHA-256 `8d5055cce1d75ab6c81a8a110b1f4d1da95726144b65419caa34cdc5c0b07902`) and its generating formalism (**Theorem 1** & **Section 1**).
2. **Certified analytical properties** of the canonical early-binary two-body merger kernel and initial-state suppression factor $S_1$ [12, 15], including a strict two-sided sandwich refuting the invalid candidate upper bound $e^{-\bar N(y)} S_{1,\max}$ at small $f_{\mathrm{PBH}}$, and an exact `2 cosh` factorization explaining the gap-fraction tilt and broad-$\sigma$ selection bias (**Theorem 2**).
3. **A rigorous universal upper bound** on the canonical two-body intrinsic gap merger-rate density $R_{\mathrm{PBH,gap}}(z=0)$ over **all** Borel probability measures $\psi_\rho \in \mathcal{P}((0,\infty))$ (certified via 2D `flint.arb` interval branch-and-bound), matched within `12.6%–15.8%` at $f_{\mathrm{PBH}} = 10^{-4}$ by an explicit bimodal witness, together with monochromatic sharpness and O4a-benchmarked log-normal tables under both number-median and mass-median conventions (**Theorem 3**).
4. **An exact redshift-evolution and non-monotonicity theorem** for $R_{\mathrm{PBH},2}(z)/R_{\mathrm{SFR}}(z)$ relative to the Madau–Dickinson (2014) cosmic star-formation history [16] and power-law $(1+z)^\kappa$ evolution (**Theorem 4**).
5. **An exact mass-ratio accretion sign-reversal theorem** contrasting the exploratory growth prescription with binary Bondi–Hoyle–Lyttleton (BHL) accretion ([14, Sec. 2.2] gives the global binary BHL rate; [1, label `M1M2dotFIN`] gives the $(\dot M_1, \dot M_2)$ split) (**Theorem 5**).

All reported intervals are strictly outward-rounded non-degenerate enclosures produced by `python-flint` (`arb`/`arf` at 80 decimal digits) using exact `arf.man_exp()` to `Decimal` `ROUND_FLOOR`/`ROUND_CEILING` conversion, reproduced by `sh verify.sh` (`check_output.txt`, `215` outward intervals, `8/8` tamper tests rejected, runtime `~1.6 s`). Pure `arb`/`acb.integral` enclosures certify all algebraic bounds, $D_L(z)$, `denom`, $S_{1,\mathrm{ex}}$, the 2D universal branch-and-bound ceiling (Theorem 3), and the Theorem 4 derivative/convexity sign proofs. Three 2D quadrature evaluations — `_exact_solve_prob_mono` (Theorem 1), the numerator $I_1, I_{12}$ of `_phi_gap_kernel_arb` (Theorem 2), and `_lognormal_canonical_gap_arb` (Theorem 3) — use float64 composite Gauss–Legendre refinement wrapped into `arb` with a `10×|fine - coarse| + rel_floor` safety margin (cross-checked against `scipy.integrate.dblquad`).

### Relation to Prior Physics Commons Submissions

No prior submission exists for PC-007596. Three neighboring submissions address distinct problems and are cited without overlap:
- **Issue `#1890` (PC-100, accepted):** proves sharp finite-support domination bounds on $f_{\mathrm{PBH}}$ under simultaneous linear and **unsuppressed** pair-rate constraints. By contrast, **Theorem 3** incorporates the exponential initial-state suppression $e^{-\bar N(y)}$ inside $S_1[\psi, f_{\mathrm{PBH}}, M]$ (which is essential to keep the gap rate finite over unbounded asymmetric mass ratios $m_2 \to 0^+$ and $m_2 \to \infty$) and targets the **gap-restricted** merger-rate density $R_{\mathrm{PBH,gap}}(z)$.
- **Issue `#454` (PC-135, accepted):** tests coherent thin-disk gas accretion budgets for the single event GW231123 across five waveform posteriors. Here we analyze the population-wide gap fraction $f_{\mathrm{PBH,gap}}(z)$ and the exploratory early-binary simulation grid.
- **Issue `#3931` (PC-9010, open/needs-review):** gives a discrete rank-one packing cycle test for first-generation merger spectra and hidden birth cutoffs under deterministic growth. Here we prove continuum-measure universal bounds, suppression sandwiches, and redshift-evolution theorems for the canonical early-binary two-body kernel.

---

## 1. Data Integrity and Schema Audit

The scrubbed lossless archive `data/pc7596_audit_data.json.gz` (`991,141` bytes gzipped, `3,592,516` bytes raw JSON, SHA-256 `8d5055cce1d75ab6c81a8a110b1f4d1da95726144b65419caa34cdc5c0b07902`) stores four independent exploratory simulation runs indexed $t \in \{0, 1, 2, 3\}$ with $N = 500{,}000$ trials per parameter cell, $8 \times 8 \times 8 = 512$ cells per run ($f \in [10^{-4}, 1]$ log-spaced, $\sigma \in [0.2, 1.4]$ linear, number-median $m_c \in \{25, 30, 35, 40, 45, 50, 55, 60\}\,M_\odot$), `overdensity = 1`, `encounter_depth = 0`, `spin_sigma = 0.05`, and accretion strength `growth = 0.1 t`. Each cell records $3 \times 10 = 30$ bins (channels `0, 1, 2` across 10 redshift intervals spanning $z \in [0, 100]$), yielding $2{,}048$ cells and $61{,}440$ bin rows.

`verify.py` (Check 1) confirms:
- **Identically dead channel 2:** all `20,480` channel-2 bins have zero weight, zero rate, and zero moments (`ch2_nonzero = 0`), because `encounter_depth = 0` sets the scattering probability identically to $0$.
- **Exact task-0 redundancy:** for `growth = 0` (task 0), all `5,120` channel-0 and channel-1 bin pairs match bit-for-bit (`task0_ch0_vs_ch1_mismatches = 0`).
- **Unit weights throughout:** every channel-0 and channel-1 bin satisfies `weight == sum_weight_sq` (`nonunit_weight_bins = 0`), so every count is an exact unweighted integer.
- **Monotonicity and zero-bin invariants:** `viol_sel = 0` ($R_{\mathrm{sel}} \le R$), `viol_gap = 0` ($R_{\mathrm{gap}} \le R_{\mathrm{sel}}$), `viol_zero = 0` (zero counts imply zero moments).
- **Missing target observables:** the simulation records only the **selection-weighted** gap rate $R_{\mathrm{gap,sel}} = \mathrm{normrate}\sum p w \mathbf{1}_{\mathrm{gap}}$; it omits the **intrinsic** gap rate $R_{\mathrm{gap,intr}} = \mathrm{normrate}\sum w \mathbf{1}_{\mathrm{gap}}$ requested by PC-007596, as well as the per-bin second moments $\sum (pw)^2$ and $\sum (pw\mathbf{1}_{\mathrm{gap}})^2$. It also omits any astrophysical or hierarchical-merger reference population and any LVK catalog likelihood.
- **Rare-event sparsity:** across the $512$ cells per run at $z \in [0, 0.1]$ (channel 1), zero-count bins number `[155, 162, 158, 159]` for tasks `0..3` (plus `[92, 88, 94, 96]` bins with $1$–$9$ counts), and zero-count bins across all $5{,}120$ channel-1 bins number `[1002, 1097, 1129, 1126]`. Nonzero subsolar bins number `[288, 289, 281, 274]`, and the maximum merged fraction over $z \le 100$ in channel 0 is `0.039112`.
- **Exact zero-count Poisson limit:** for any zero-count bin with $N = 5 \times 10^5$ independent trials, the exact one-sided 95% Garwood upper bound on the expected count is $-\ln(0.05) = \ln 20 \in [2.99573227, 2.99573228]$, giving merger-probability upper bound $p_{95} \in [5.99146 \times 10^{-6}, 5.99147 \times 10^{-6}]$.

---

## 2. Theorem 1 — Exploratory Solver Audit, Exact Two-Error Cancellation, and Decoupling-Cut Integral

Consider the exploratory early-binary generator with SI constants $G = 6.67430 \times 10^{-11}\,\mathrm{m}^3\,\mathrm{kg}^{-1}\,\mathrm{s}^{-2}$, $M_\odot = 1.98847 \times 10^{30}\,\mathrm{kg}$, $c = 299{,}792{,}458\,\mathrm{m}\,\mathrm{s}^{-1}$, $1\,\mathrm{pc} = 3.085677581 \times 10^{16}\,\mathrm{m}$, and $1\,\mathrm{Gyr} = 3.15576 \times 10^{16}\,\mathrm{s}$ (exact Julian Gyr), cosmic-time law
$$t(z) = 11.69\,\mathrm{Gyr}\,\operatorname{asinh}\!\bigl(1.474\,(1+z)^{-3/2}\bigr),$$
present dark-matter density parameter $\rho_{\mathrm{DM},0}^{\mathrm{sim}} = 3.3 \times 10^{-8}\,M_\odot\,\mathrm{pc}^{-3}$, equality scale factor $(1 + z_{\mathrm{eq}})^{-1} = 1/3400$, and nearest-neighbor/next-nearest-neighbor Poisson volumes $X \sim \mathrm{Exp}(1)$, $Y - X \sim \mathrm{Exp}(1)$ with decoupling condition $\lambda = \frac{2\langle m\rangle X}{M f} < 1$ ($M = m_1 + m_2$), semimajor axis $a = 0.1\,\lambda\,\bar{x}\,X^{1/3}$ ($\bar{x} = (3/(4\pi n_{\mathrm{com}}))^{1/3}/3400$), dimensionless angular momentum
$$j_{\mathrm{sim}} = \min\!\left(1,\; 3\,\frac{m_3}{M}\,\frac{X}{Y}\,|\sin(2\theta)|\right), \qquad \cos\theta \sim U[-1,1],$$
and high-eccentricity Peters delay $\tau_{\mathrm{asym}} = \frac{3}{85}\frac{c^5 a^4 j^7}{G^3 m_1 m_2 M}$.

**Theorem 1.** The exploratory model exhibits the following exact quantitative properties relative to canonical early-binary theory [9, 10, 11, 12, 17]:

1. **Exact Peters (1964) circular-orbit overestimate.** The high-eccentricity formula [9] differs from the exact circular ($e=0$, $j=1$) coalescence time $\tau_{\mathrm{circ}} = \frac{5}{256}\frac{c^5 a^4}{G^3 m_1 m_2 M}$ by the exact rational factor
   $$\frac{\tau_{\mathrm{asym}}(e=0)}{\tau_{\mathrm{circ}}} = \frac{3/85}{5/256} = \frac{768}{425} \in [1.80705882, 1.80705883].$$
   (For channel 0 and 1, relevant merging binaries have $j \ll 1$, so this affects mainly the upper cap $j=1$; for an active channel 2 drawing $J = \sqrt{U}$ with $U \sim U[0,1]$, it would overestimate delays by up to $80.7\%$.)

2. **Exact angular-momentum factor-of-2 discrepancy and two-error cancellation.** A point mass $m_3$ at comoving distance $y$ and angle $\theta$ produces tidal tensor $T_{ij} a^3 = (G m_3/y^3)(3\hat y_i\hat y_j - \delta_{ij})$, so $|\hat{\mathbf{r}} \times (\mathbf{T} a^3 \cdot \hat{\mathbf{r}})| = \frac{3}{2}\frac{G m_3}{y^3}|\sin(2\theta)|$. Substituting into Raidal et al. (2019) [12, Sec. 2.1, labels `eq:j`, `eq:gen_rj`] yields
   $$j_{\mathrm{can}} = \frac{3 c_j}{2}\,\frac{m_3}{M}\,\frac{X}{Y}\,|\sin(2\theta)|,$$
   with $c_j = 0.95$ (perturbative radiation-era integral $\int_0^\infty \chi(y)^2\,dy \approx 0.3$, matching Ali-Haïmoud et al. 2017 [11, Sec. II.C, label `eq:j-general`] since $0.95/2 = 0.475 \approx 0.5$ in component-mass units) or $c_j = 1$ in the rate normalization of [12, label `eq:R0`]. Thus the simulation's coefficient `3` drops the factor $1/2$ in $\cos\theta\sin\theta = \frac{1}{2}\sin(2\theta)$, setting $c_j^{\mathrm{sim}} = 2$. This inflates every unclipped delay time by
   $$(2/1)^7 = 128 \text{ (exact)} \quad\text{or}\quad (2/0.95)^7 = (40/19)^7 \in [183.292515, 183.292516],$$
   and suppresses the asymptotic merger rate by
   $$2^{-21/37} \in [0.67475348, 0.67475349] \quad\text{or}\quad (19/40)^{21/37} \in [0.65539296, 0.65539297].$$
   In the unsuppressed regime ($X \ll 1$, $\lambda \ll 1$, $j < 1$), solving $\tau = t$ for $X(t)$ and integrating $e^{-Y}\,dX\,dY$ with $u = \cos\theta \sim U[0,1]$ gives the exact single-neighbor rate prefactor (scaled to $M = 1\,M_\odot$, $\eta = 1$, $t = 13.8\,\mathrm{Gyr}$, $f = 1$, with $n_{\mathrm{com},1} = \rho_{\mathrm{DM},0}^{\mathrm{sim}}$, $\bar{x}_1 = (3/(4\pi n_{\mathrm{com},1}))^{1/3}/3400$, and $K_t(c_j) \equiv C_{\mathrm{del}}(0.2\,\bar{x}_1)^4(1.5\,c_j)^7$, using $\mathbb{E}[|\sin 2\theta|^{-21/37}] = 2^{-58/37}\mathrm{B}(8/37, 53/74)$ and $\int_0^\infty Y^{21/37} e^{-Y}\,dY = \Gamma(58/37)$):
   $$R_0^{\mathrm{1nbr}}(c_j) = \frac{1}{2} n_{\mathrm{com},1} \cdot 10^{18} \cdot \frac{3}{37} t^{-34/37} K_t(c_j)^{-3/37} \Gamma\!\left(\frac{58}{37}\right)\mathbb{E}\bigl[|\sin 2\theta|^{-21/37}\bigr].$$
   Evaluating in `arb` yields:
   - $R_0^{\mathrm{1nbr}}(c_j = 2) \in [1.56463 \times 10^6,\; 1.56464 \times 10^6]\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$,
   - $R_0^{\mathrm{1nbr}}(c_j = 1) \in [2.31882 \times 10^6,\; 2.31883 \times 10^6]\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$,
   - $R_0^{\mathrm{1nbr}}(c_j = 0.95) \in [2.38732 \times 10^6,\; 2.38733 \times 10^6]\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$.

   Thus omitting torques beyond the nearest neighbor overestimates the canonical $1.6 \times 10^6\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ prefactor [12, 15] by $1.45\times$–$1.49\times$, while dropping the factor $1/2$ in $j$ depresses it by $0.655\times$–$0.675\times$; the two errors **accidentally cancel** to ratio $[0.977898, 0.977899]$ ($-2.2\%$).

3. **Implied cosmology, density, baryon omission, and luminosity-distance bias.** Matching $t(z) = \frac{2}{3H_0\sqrt{\Omega_\Lambda}}\operatorname{asinh}(\sqrt{\Omega_\Lambda/\Omega_m}(1+z)^{-3/2})$ fixes exact flat-$\Lambda$CDM parameters:
   - $\Omega_m \in [0.3151913, 0.3151914]$, $\Omega_\Lambda \in [0.6848086, 0.6848087]$,
   - $H_0 \in [67.38390, 67.38391]\,\mathrm{km\,s}^{-1}\,\mathrm{Mpc}^{-1}$, $t_0 \in [13.797168, 13.797169]\,\mathrm{Gyr}$, $c/H_0 \in [4.44902, 4.44903]\,\mathrm{Gpc}$,
   - $\rho_{\mathrm{crit},0} \in [1.26014 \times 10^{-7}, 1.26015 \times 10^{-7}]\,M_\odot\,\mathrm{pc}^{-3}$.

   Compared to Planck 2018 [17, Table 2] ($\omega_c = 0.1200$, $\omega_b = 0.02237$, giving $\rho_{\mathrm{DM},0}^{\mathrm{P18}} \in [3.33033 \times 10^{-8}, 3.33034 \times 10^{-8}]\,M_\odot\,\mathrm{pc}^{-3}$), the simulation's $3.3 \times 10^{-8}$ is lower by $[-0.9110, -0.9109]\%$, and its $\lambda$ omits the baryon factor $\Omega_M/\Omega_{\mathrm{DM}} \in [1.186416, 1.186417]$. (For `overdensity != 1`, dividing $\lambda$ by `cluster` is also unphysical; here `overdensity = 1`.) Its unit conversion `normrate = 0.5 n_com 1e18 / N / Δt` is dimensionally exact ($1\,\mathrm{Gpc}^3/\mathrm{Gyr} = 10^{18}\,\mathrm{pc}^3/\mathrm{yr}$).

   The luminosity-distance proxy $D_L^{\mathrm{sim}}(z) = 4.44\,z(1+0.75z)/(1+0.28z)\,\mathrm{Gpc}$ **strictly underestimates** exact flat-$\Lambda$CDM $D_L(z)$ at all 10 redshift bin midpoints (evaluated via certified `acb.integral`), thereby systematically overestimating the selection probability $p_{\mathrm{sel}} = \exp(-(D_L/D_{\mathrm{hor}})^2)$:

| Bin midpoint $z_{\mathrm{mid}}$ | $D_L^{\mathrm{sim}}$ [Gpc] | Exact flat-$\Lambda$CDM $D_L$ [Gpc] | Relative error [%] |
|---:|---|---|---|
| `0.05` | `[0.2271, 0.2272]` | `[0.2307, 0.2308]` | `[-1.579, -1.578]` |
| `0.20` | `[0.9670, 0.9671]` | `[1.0158, 1.0159]` | `[-4.804, -4.803]` |
| `0.45` | `[2.3732, 2.3733]` | `[2.5823, 2.5824]` | `[-8.096, -8.095]` |
| `0.80` | `[4.6431, 4.6432]` | `[5.1730, 5.1731]` | `[-10.245, -10.244]` |
| `1.50` | `[9.9665, 9.9666]` | `[11.2063, 11.2064]` | `[-11.064, -11.063]` |
| `3.00` | `[23.5271, 23.5272]` | `[26.0257, 26.0258]` | `[-9.601, -9.600]` |
| `6.00` | `[54.6716, 54.6717]` | `[58.9704, 58.9705]` | `[-7.290, -7.289]` |
| `11.50` | `[116.4579, 116.4580]` | `[124.1200, 124.1201]` | `[-6.174, -6.173]` |
| `22.50` | `[244.6181, 244.6182]` | `[261.8529, 261.8530]` | `[-6.582, -6.581]` |
| `65.00` | `[747.8046, 747.8047]` | `[822.4379, 822.4380]` | `[-9.075, -9.074]` |

4. **Exact decoupling-cut merger probability vs. pooled simulation counts.** For monochromatic equal masses $m_1 = m_2 = m_3 = m_c$, substituting $u = \cos\theta = \sin(w/2)$ ($w \in [0, \pi/2]$) gives $s = |\sin 2\theta| = \sin w$ with exact density $\mathrm{wt}(w) = \frac{1}{2}(\cos\frac{w}{2} + \sin\frac{w}{2})$. Writing $A = C_{\mathrm{del}}(0.1\bar{x}/f)^4/(2m_c^3)$, $K_{\mathrm{hi}} = \frac{3}{2}(A/t_{\mathrm{lo}})^{1/7}$, $K_{\mathrm{lo}} = \frac{3}{2}(A/t_{\mathrm{hi}})^{1/7}$, and integrating $Y \in [X, \infty)$ analytically yields the exact bin probability
   $$P(t_{\mathrm{lo}} \le \tau \le t_{\mathrm{hi}}) = \int_{(t_{\mathrm{lo}}/A)^{3/16}}^{f}\!dX \int_0^{\pi/2}\!dw\,\mathrm{wt}(w)\,\Bigl[e^{-\max(X,\,Y_{\mathrm{lo}}(X)\sin w)} - e^{-Y_{\mathrm{hi}}(X)\sin w}\Bigr]_+,$$
   where $Y_{\mathrm{hi}}(X) = K_{\mathrm{hi}} X^{37/21}$ and $Y_{\mathrm{lo}}(X) = \max(X, K_{\mathrm{lo}} X^{37/21})$ for $X \ge (t_{\mathrm{hi}}/A)^{3/16}$ (and $X$ below that threshold). Evaluating via float64 composite Gauss–Legendre refinement (`14×14` vs `28×28` with `10×|fine - coarse| + 1e-5` margin wrapped into `arb`) reproduces the pooled 4-task channel-0 Monte Carlo ($N_{\mathrm{eff}} = 2 \times 10^6$ per cell, $\sigma = 0.2$, $z \in [0, 0.1]$) across 8.5 decades of merger rate:
   - Across $f \in [10^{-4}, 1]$ at $m_c = 35\,M_\odot$, the steep low-$f$ cutoff ($\lambda < 1 \iff X < f$) explains the transition from $R_{\mathrm{ex}} \in [4.9712 \times 10^{-4}, 4.9714 \times 10^{-4}]$ (`cnt = 0`) at $f = 10^{-4}$ and $[1.0411, 1.0412]$ (`cnt = 3`) at $f = 1.39 \times 10^{-3}$ (far below the untruncated $f^{53/37}$ power law) to $[1.3834 \times 10^5, 1.3907 \times 10^5]$ (`cnt = 875`) at $f = 1$.
   - Across all $8$ values $m_c \in \{25,\dots,60\}\,M_\odot$ at $f = 1$ ($16 \times 10^6$ total trials): observed `cnt = 6598` vs expected `[6436.74, 6538.49]`, total Poisson $z \in [0.7359, 2.0099]$. $\square$

---

## 3. Theorem 2 — Suppression Factor $S_1$ Sandwich, Canonical Overestimate, and Exact `2 cosh` Mass-Tilt Factorization

In the canonical early-binary formalism (Raidal et al. 2019 [12], Hütsi et al. 2021 [15, Sec. 2, labels `eq:Rnp`, `eq:S1_appr`, `eq:Ny`, `eq:S2a`; Appendix A, labels `eq:S1`, `eq:S1_approx`], Andrés-Carcasona et al. 2026 [4, Appendix A, label `eq:R2`]), the two-body differential merger-rate density is
$$\frac{dR_{\mathrm{PBH},2}}{dm_1\,dm_2}(z) = R_* f_{\mathrm{PBH}}^{53/37}\!\left[\frac{t(z)}{t_0}\right]^{-34/37}\!M^{-32/37}\eta^{-34/37} S[\psi, f_{\mathrm{PBH}}, M, z]\,\frac{d\psi_\rho(m_1)}{dm_1}\frac{d\psi_\rho(m_2)}{dm_2},$$
with $R_* = 1.6 \times 10^6\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ (masses in $M_\odot$), $M = m_1 + m_2$, $\eta = m_1 m_2 / M^2$, mass-weighted probability measure $d\psi_\rho(m) = (m/\langle m\rangle)\,d\psi_n(m)$ satisfying $\int_{(0,\infty)} d\psi_\rho = 1$ and $\langle m\rangle^{-1} = \int_{(0,\infty)} m^{-1}\,d\psi_\rho(m)$, and $S = S_1 S_2(z)$, where
$$S_1 = \frac{e^{-\bar N(y)}}{\Gamma(21/37)}\int_0^\infty v^{-16/37}\exp\!\left[-\bar N(y)\int_{(0,\infty)} F\!\left(\frac{m}{\langle m\rangle}\frac{v}{\bar N(y)}\right)d\psi_n(m) - \frac{3\sigma_M^2}{10 f_{\mathrm{PBH}}^2} v^2\right]dv,$$
with $\bar N(y) = \lambda_f M/\langle m\rangle$, $\lambda_f = \frac{f_{\mathrm{PBH}}}{f_{\mathrm{PBH}}+\sigma_M}$, $\sigma_M = 0.004$, $F(z) = {}_1F_2(-\frac{1}{2}; \frac{3}{4}, \frac{5}{4}; -\frac{9}{16}z^2) - 1$, and late-time disruption fit [15, label `eq:S2a`]
$$S_2(z) = \min\!\left[1,\; 9.6 \times 10^{-3} f_{\mathrm{eff}}^{-0.65}\exp\!\bigl(0.03\ln^2 f_{\mathrm{eff}}\bigr)\right], \qquad f_{\mathrm{eff}} = (t(z)/t_0)^{0.44} f_{\mathrm{PBH}}.$$

**Theorem 2.**
1. **Elementary bounds on $F(z)$ and exact $S_1$ sandwich.** From the orientation-averaged nearest-neighbor characteristic function [12, Sec. 2.2, label `eq:Fasym`], $F$ admits the exact representation
   $$F(z) = \int_0^1 \frac{ds}{s^2}\,\bigl\langle 1 - \cos(3zsw)\bigr\rangle_{\hat{\mathbf{x}}} = \int_0^1 \frac{ds}{s^2}\left(1 - \int_0^1 J_0\!\bigl(3zs\mu\sqrt{1-\mu^2}\bigr)\,d\mu\right),$$
   where $w = \cos\theta\sin\theta\cos\phi$ has $\langle w^2\rangle = \frac{2}{15}\cdot\frac{1}{2} = \frac{1}{15}$ and $\langle|w|\rangle = \frac{1}{3}\cdot\frac{2}{\pi} = \frac{2}{3\pi}$. Since $0 \le 1 - \cos\xi \le \frac{1}{2}\xi^2$ for all $\xi \in \mathbb{R}$, it follows immediately that
   $$0 \le F(z) \le \frac{9}{2}\langle w^2\rangle z^2 = \frac{3}{10} z^2 \qquad \forall z \ge 0.$$
   (For the lower bound $F(z) \ge z - 1$ we invoke [12, Sec. 2.2, label `eq:Fasym`]; `verify.py` certifies $F(z) - (z - 1) > 0$ in `arb` at the 7 test points $z \in \{0.1, 0.5, 1, 2, 5, 10, 50\}$, e.g. $F(50) - 49 \in [0.003446, 0.003447]$.)

   *Proof of the two-sided $S_1$ sandwich:*
   - Substituting $F(z) \le \frac{3}{10} z^2$ into $S_1$ and integrating $\int_0^\infty v^{-16/37} e^{-Av^2}\,dv = \frac{1}{2}\Gamma(21/74)A^{-21/74}$ gives, by Legendre duplication $\frac{\Gamma(21/74)}{2\Gamma(21/37)} = \frac{\sqrt{\pi}}{4^{21/74}\Gamma(29/37)}$, the **unconditional lower bound**
     $$S_1 \ge S_{1,\min} = c_S\left[\frac{\langle m^2\rangle/\langle m\rangle^2}{\bar N(y)} + \frac{\sigma_M^2}{f_{\mathrm{PBH}}^2}\right]^{-21/74} e^{-\bar N(y)}, \quad c_S = \frac{\sqrt{\pi}(5/6)^{21/74}}{\Gamma(29/37)} \in [1.42277763, 1.42277764].$$
     (This recovers and certifies the rounded prefactor `1.42` in [15, label `eq:S1_appr`].)
   - Substituting $F(z) \ge 0$ yields the **unconditional upper bound**
     $$S_1 \le e^{-\bar N(y)} I(a) = c_S \left(\frac{f_{\mathrm{PBH}}}{\sigma_M}\right)^{21/37} e^{-\bar N(y)},$$
     which requires **no** assumption on $F(z) - (z - 1)$.
   - Under $F(z) \ge z - 1$ [12, label `eq:Fasym`], $e^{-\bar N(y)} e^{-\bar N(y)\langle F\rangle} \le e^{-v}$ (since $\int (m/\langle m\rangle)\,d\psi_n = 1$), yielding the upper bound of [15, Appendix A]
     $$S_1 \le S_{1,\max} = \frac{1}{\Gamma(21/37)}\int_0^\infty v^{-16/37} e^{-v - \frac{3\sigma_M^2}{10 f_{\mathrm{PBH}}^2} v^2}\,dv = x^{21/74} U\!\left(\frac{21}{74}, \frac{1}{2}, x\right), \quad x = \frac{5 f_{\mathrm{PBH}}^2}{6\sigma_M^2}.$$
     Crucially, the prefactor $e^{-\bar N(y)}$ cancels against $e^{+\bar N(y)}$ in $S_{1,\max}$: multiplying $S_{1,\max}$ by $e^{-\bar N(y)}$ yields a **false** upper bound. At $f_{\mathrm{PBH}} = 10^{-4}$ (monochromatic, $\bar N(y) = 2/41$),
     $$e^{-\bar N(y)} S_{1,\max} \in [0.164189, 0.164190] \;<\; S_{1,\min} \in [0.166381, 0.166382].$$

   Certified monochromatic evaluations (`verify.py`, Check 3; `S_1,ex` enclosed via exact power-weighted real-axis `arb` Darboux quadrature with $\int_{v_a}^{v_b} v^{-16/37}\,dv = \frac{37}{21}(v_b^{21/37} - v_a^{21/37})$, using $F \ge 0$ for the Gaussian tail at $f \le 10^{-3}$ and $F(z) \ge z - 1$ from [12, label `eq:Fasym`] for the linear tail at $f \ge 10^{-2}$):

| $f_{\mathrm{PBH}}$ | $S_{1,\min}$ | $S_{1,\mathrm{ex}}$ | $S_{1,\mathrm{approx}}$ | $S_{1,\max}$ | $e^{-\bar N(y)}I(a)$ | $S_2(0)$ |
|---:|---|---|---|---|---|---|
| `1e-4` | `[0.166381, 0.166382]` | `[0.164044, 0.168667]` | `[0.166485, 0.166486]` | `[0.172397, 0.172398]` | `[0.166983, 0.166984]` | `1 (exact cap)` |
| `1e-3` | `[0.416693, 0.416694]` | `[0.415818, 0.419110]` | `[0.419538, 0.419539]` | `[0.554027, 0.554028]` | `[0.434219, 0.434220]` | `1 (exact cap)` |
| `1e-2` | `[0.355880, 0.355881]` | `[0.360529, 0.366639]` | `[0.369889, 0.369890]` | `[0.964193, 0.964194]` | `[0.573553, 0.573554]` | `[0.361894, 0.361895]` |
| `1e-1` | `[0.250132, 0.250133]` | `[0.254574, 0.520243]` | `[0.260215, 0.260216]` | `[0.999573, 0.999574]` | `[1.292351, 1.292352]` | `[0.050274, 0.050275]` |
| `1` | `[0.236015, 0.236016]` | `[0.240041, 0.529895]` | `[0.245254, 0.245255]` | `[0.999995, 0.999996]` | `[4.456578, 4.456579]` | `[0.009599, 0.009601]` |

   *Note:* Because the exploratory solver omits both $\sigma_M$ torques and $S_1 S_2(z)$, at $f_{\mathrm{PBH}} = 1$, $m_c = 35\,M_\odot$, $\sigma = 0.2$ (monochromatic canonical rate $R_{\mathrm{canon}} \in [334.319, 738.014]\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ using the rigorous `S_1,ex` enclosure; $\sim 342\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ at `S_1,approx`), the exploratory rate (`1.497e5`) overestimates the canonical suppressed rate by a certified factor in `[202.86, 447.83]` ($\sim 438\times$ at `S_1,approx`).

2. **Exact `2 cosh` factorization and mass-tilt gap-fraction theorem.** For a log-normal number distribution $\ln m_i = \ln m_c + \sigma z_i$ ($z_1, z_2 \stackrel{\mathrm{i.i.d.}}{\sim}\mathcal{N}(0,1)$), the unsuppressed binary kernel satisfies the exact algebraic identity
   $$M^{36/37}(m_1 m_2)^{3/37} = m_c^{42/37}\exp\!\left(\tfrac{21}{37}\sigma(z_1 + z_2)\right)\left[2\cosh\!\left(\tfrac{1}{2}\sigma(z_1 - z_2)\right)\right]^{36/37}.$$
   Rotating to independent $u = (z_1 + z_2)/\sqrt{2}$, $v = (z_1 - z_2)/\sqrt{2}$ completes the square identically, shifting both marginal means to $t_i = z_i - \frac{21}{37}\sigma \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0,1)$ (a median mass boost of $\exp(\frac{21}{37}\sigma^2)$ per component!) and reducing the total denominator to the 1D `acb.integral`-certified expectation $\mathbb{E}_{v\sim\mathcal{N}(0,1)}[(2\cosh(\sigma v/\sqrt{2}))^{36/37}]$ (while the 2D numerator $I_1, I_{12}$ uses float64 composite Gauss–Legendre refinement `18` vs `36` nodes wrapped into `arb` with `10×|fine - coarse| + 1e-7` margin plus certified `arb` $t_2$-tail bound).

   This explains quantitatively why the exploratory `Rgap/Rsel` at $f = 1$, $z \in [0, 0.1]$ exceeds the i.i.d. log-normal gap probability $P_{\mathrm{gap}}^{\mathrm{iid}} = 1 - (1 - p_1)^2$ by up to `+0.14` for $m_c \in [25, 45]\,M_\odot$, $\sigma \in [0.54, 0.89]$, and reveals a $+3.1\sigma$ to $+4.3\sigma$ selection-bias excess at $\sigma = 1.400$ where the detector turnover $1 + ((1+z)M/200)^2$ suppresses the shifted $>200\,M_\odot$ tail and inflates `Rgap/Rsel` relative to the intrinsic kernel fraction $\phi_{\mathrm{gap}}^{(0)}$:
   - `(mc=30, sig=0.543)`: `iid=[0.18187, 0.18188]`, `kernel=[0.29756, 0.29757]`, `MC=0.2950 ± 0.0153` ($z = -0.17$).
   - `(mc=30, sig=0.886)`: `iid=[0.29131, 0.29132]`, `kernel=[0.41621, 0.41622]`, `MC=0.4315 ± 0.0151` ($z = +1.01$).
   - `(mc=45, sig=0.543)`: `iid=[0.45635, 0.45636]`, `kernel=[0.57078, 0.57079]`, `MC=0.5716 ± 0.0162` ($z = +0.05$).
   - `(mc=30, sig=1.400)`: `iid=[0.27618, 0.27619]`, `kernel=[0.28625, 0.28626]`, `MC=0.3256 ± 0.0127` ($z = +3.09$).
   - `(mc=60, sig=1.400)`: `iid=[0.34347, 0.34348]`, `kernel=[0.26857, 0.26858]`, `MC=0.3225 ± 0.0124` ($z = +4.34$). $\square$

---

## 4. Theorem 3 — Universal All-$\psi$ Upper Bound on $R_{\mathrm{PBH,gap}}(z=0)$ and Log-Normal Benchmarks

Let $I_{\mathrm{gap}} = [m_L, m_U]$ with $0 < m_L < m_U < 17\,m_L$ (satisfied by $[60,120]$, $[50,120]$, and $[45,120]\,M_\odot$), let $G = \{(m_1,m_2) \in (0,\infty)^2 : m_1 \in I_{\mathrm{gap}} \text{ or } m_2 \in I_{\mathrm{gap}}\}$, and define the kernel $K(m_1, m_2) = (m_1 + m_2)^{36/37}(m_1 m_2)^{-34/37}$.

**Theorem 3.** Under the canonical two-body rate formula with $S_1 \le \min(S_{1,\max}, e^{-\bar N(y)} I(a))$ (where $S_1 \le e^{-\bar N(y)} I(a)$ with $I(a) = c_S (f_{\mathrm{PBH}}/\sigma_M)^{21/37}$ is unconditional from $F \ge 0$, and $S_1 \le S_{1,\max}$ uses $F(z) \ge z - 1$ from [12, label `eq:Fasym`]) and $S_2(0)$ given by [15, label `eq:S2a`]:

1. **Single-scale monochromatic sharpness.** For any $\psi_\rho$ supported strictly inside $I_{\mathrm{gap}} = [m_L, m_U]$ with $m_U < 17\,m_L$,
   $$\frac{\partial \ln K}{\partial m_1} = \frac{36}{37(m_1+m_2)} - \frac{34}{37 m_1} = \frac{2m_1 - 34m_2}{37 m_1(m_1+m_2)} < 0,$$
   and symmetrically in $m_2$. Thus $K(m_1, m_2)$ is uniquely maximized on $I_{\mathrm{gap}}^2$ at $(m_L, m_L)$, giving $K \le 2^{36/37} m_L^{-32/37} = 4^{34/37}(2m_L)^{-32/37}$.

2. **Global finiteness and universal bound over all $\psi_\rho \in \mathcal{P}((0,\infty))$.** If $v = \langle m\rangle^{-1} = \int_{(0,\infty)} m^{-1}\,d\psi_\rho = \infty$, then $\bar N(y) = \infty$ and $S_1 = 0$, giving $R_{\mathrm{PBH,gap}} = 0$ trivially. Otherwise ($0 < v < \infty$), partition $(0,\infty) = I_L \sqcup I_G \sqcup I_H$ with $I_L = (0, m_L)$, $I_G = [m_L, m_U]$, $I_H = (m_U, \infty)$, mass fractions $w_L + w_G + w_H = 1$, and inverse-mass moments $v = v_L + v_G + v_H$ (so $v_L \ge w_L/m_L$ and $v_G \ge w_G/m_U$). Set $s = \lambda_f m_L v_L \ge \lambda_f w_L$. Using concavity $(1+t)^{36/37} \le 1 + \frac{36}{37}t$ ($t \ge 0$) and Hölder's inequality $\int_{I_L} m_2^{-34/37}\,d\psi_\rho \le v_L^{34/37} w_L^{3/37}$ yields exact analytical upper bounds on all three regions of $G$:
   - **Region $I_G \times I_G$:** $A \le w_G^2 2^{36/37} m_L^{-32/37}\min(S_{1,\max}, I(a) e^{-2s})$.
   - **Region $(I_G \times I_L) \cup (I_L \times I_G)$:** for $m_1 \in I_G, m_2 \in I_L$, $K \le m_1^{2/37} m_2^{-34/37} + \frac{36}{37} m_1^{-35/37} m_2^{3/37}$, and maximizing $m_1^{2/37} e^{-\lambda_f v_L m_1} = m_1^{-32/37}(m_1/m_L)^{34/37} e^{-\lambda_f v_L m_1}$ shows the worst case occurs at $m_1 = m_L$, giving
     $$B \le I(a) m_L^{-32/37}\left[2 w_G w_L^{3/37}\lambda_f^{-34/37} \sup_{u \ge s}(u^{34/37} e^{-u}) + \tfrac{72}{37} w_G w_L e^{-s}\right],$$
     where $\sup_{u \ge s}(u^{34/37} e^{-u}) = h(\max(s, 34/37))$ exactly.
   - **Region $(I_G \times I_H) \cup (I_H \times I_G)$:** for $m_1 \in I_G, m_2 \in I_H$, $K \le m_1^{-34/37} m_2^{2/37} + \frac{36}{37} m_1^{3/37} m_2^{-35/37} \le m_L^{-34/37} m_2^{2/37} + \frac{36}{37} m_U^{-32/37}$. Writing $t_C = \lambda_f w_G + s$ and $a = m_2/m_U \ge 1$, maximizing $a^{2/37} e^{-t_C a}$ gives the exact singularity-free bound
     $$C \le I(a) w_G w_H \left[2 m_L^{-34/37} m_U^{2/37} \Phi(t_C) + \tfrac{72}{37} m_U^{-32/37} e^{-t_C}\right],$$
     where $\Phi(t_C) = a_*^{2/37} e^{-t_C a_*}$ with $a_* = \max(1, 2/(37 t_C))$ (so $\Phi(t_C) = e^{-t_C}$ for $t_C \ge 2/37$, while for $\lambda_f w_G \le 2/37$ we bound $w_G \Phi(t_C) \le w_G^{35/37}(2/(37 e \lambda_f))^{2/37} e^{-s}$; in transition boxes with $t_C > 0$, `verify.py` takes the minimum of both valid envelopes).

   Applying 2D `flint.arb` best-first interval branch-and-bound (`900` splits) over the compact simplex $w_G \ge 0, w_L \ge 0, w_G + w_L \le 1$ certifies the global universal ceilings for $I_{\mathrm{gap}} = [60, 120]\,M_\odot$ at $z = 0$ (in $\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$):

| $f_{\mathrm{PBH}}$ | Monochromatic $m = 60\,M_\odot$ (`S_1,ex`) | Universal all-$\psi$ UB | Constructive bimodal witness (`S_1,ex`) |
|---:|---|---|---|
| `1e-4` | `[0.02782, 0.02861]` | `[0.28162, 0.28163]` | `[0.24314, 0.25003]` ($m_2 = 0.12\,M_\odot, w = 0.93$) |
| `3e-4` | `[0.22739, 0.23311]` | `[1.11008, 1.11009]` | — |
| `1e-3` | `[1.90879, 1.92391]` | `[6.09332, 6.09333]` | `[2.74140, 2.76403]` ($m_2 = 1.27\,M_\odot, w = 0.93$) |
| `1e-2` | `[16.21102, 16.48575]` | `[85.58330, 85.58331]` | — |

   At $f_{\mathrm{PBH}} = 10^{-4}$ (near the O4a monochromatic upper bound in [4, Fig. 1]), the universal all-$\psi$ bound exceeds the constructive bimodal witness by only `[1.1263, 1.1583]` ($12.6\%$–$15.8\%$) across the entire infinite-dimensional space $\mathcal{P}((0,\infty))$. Physically, the bimodal witness achieves $\sim 8.7\times$ the monochromatic rate via asymmetric $60 + 0.12\,M_\odot$ binaries ($\mathcal{M}_c \approx 1.44\,M_\odot$), illustrating a literal loophole in the mass-gap definition when no mass-ratio cut is imposed.

   **Sensitivity to the lower gap edge at $f_{\mathrm{PBH}} = 10^{-4}$:**
   - $[50, 120]\,M_\odot$: mono `[0.03257, 0.03350]`, all-$\psi$ UB `[0.32972, 0.32973]` $\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$.
   - $[45, 120]\,M_\odot$: mono `[0.03568, 0.03669]`, all-$\psi$ UB `[0.36117, 0.36118]` $\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$.

   **Caveat on GWTC-5 benchmark comparison:** Li et al. (2026) [5] measure a total high-spin (`pop_2`) merger rate $R_{\mathrm{pop}_2}(z=0.2) = 2.7^{+1.6}_{-1.2}\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ (dominated by $m_1 \in [40, 80]\,M_\odot$, not isolated to $[60,120]\,M_\odot$). Dividing the monochromatic $m = 60\,M_\odot$, $f_{\mathrm{PBH}} = 10^{-4}$ rate at $z = 0.2$ ($R \in [0.03348, 0.03444]\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$) by the nominal `2.7` benchmark yields `[0.01240, 0.01276]` ($1.2\%$–$1.3\%$); if the true $[60, 120]\,M_\odot$ total rate is smaller (e.g. $0.1$–$0.5\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$), the conditional upper bound scales inversely as $R_{\mathrm{PBH,gap}}(z_0)/R_{\mathrm{obs,gap}}(z_0)$.

3. **Log-normal benchmark table ($S_{1,\mathrm{approx}}$, $I_{\mathrm{gap}} = [60, 120]\,M_\odot$).** Because `S_1,approx` [15, label `eq:S1_approx`] carries an intrinsic $\lesssim 7\%$ model error relative to exact `S_1` for $\sigma \le 2$, the intervals below report the float64 split Gauss–Legendre refinement enclosure (`16` vs `28` nodes per sub-interval, `10×|fine - coarse| + 1e-4` safety margin wrapped into `arb`, cross-checked against `scipy.integrate.dblquad`). Both $\psi_n$-median (`number`) and $\psi_\rho$-median (`mass`) conventions are shown:

| $f_{\mathrm{PBH}}$ | $m_c$ [$M_\odot$] | $\sigma$ | $R_{\mathrm{tot}}(0)$ (num) | $R_{\mathrm{gap}}(0)$ (num) | $R_{\mathrm{gap}}(0.2)$ (num) | $R_{\mathrm{gap}}(0)$ (mass-med) |
|---:|---:|---:|---|---|---|---|
| `1.5e-4` | `30` | `0.6` | `[9.473e-02, 9.476e-02]` | `[3.182e-02, 3.184e-02]` | `[3.830e-02, 3.832e-02]` | `[1.910e-02, 1.911e-02]` |
| `1.5e-4` | `60` | `0.6` | `[5.201e-02, 5.203e-02]` | `[3.402e-02, 3.404e-02]` | `[4.095e-02, 4.097e-02]` | `[3.760e-02, 3.762e-02]` |
| `2e-4` | `30` | `1.0` | `[1.163e-01, 1.164e-01]` | `[4.697e-02, 4.699e-02]` | `[5.654e-02, 5.657e-02]` | `[5.175e-02, 5.177e-02]` |
| `3e-4` | `30` | `1.5` | `[1.125e-01, 1.127e-01]` | `[3.356e-02, 3.358e-02]` | `[4.040e-02, 4.041e-02]` | `[1.071e-01, 1.072e-01]` |
| `1e-3` | `30` | `0.6` | `[2.756e+00, 2.757e+00]` | `[8.113e-01, 8.115e-01]` | `[9.765e-01, 9.768e-01]` | `[4.255e-01, 4.257e-01]` |
| `1e-1` | `10` | `1.5` | `[3.520e+01, 3.522e+01]` | `[3.392e+00, 3.394e+00]` | `[4.380e+00, 4.382e+00]` | `[3.256e-07, 3.258e-07]` |

   *Key convention diagnostic:* at $f_{\mathrm{PBH}} = 10^{-1}$, $m_c = 10\,M_\odot$, $\sigma = 1.5$ (the ABH-agnostic O4a ceiling order of magnitude in [4, Sec. 3]), the number-median convention gives $\langle m\rangle = 30.8\,M_\odot$ and floods the gap at `3.39 Gpc^-3 yr^-1` (exceeding the entire GWTC-5 `pop_2` rate `2.7`), whereas the mass-median convention gives $\langle m\rangle = 3.25\,M_\odot$, driving $\bar N(y) \gtrsim 17.8$ and suppressing $R_{\mathrm{gap}}(0)$ by **seven orders of magnitude** to `3.26e-07`. $\square$

---

## 5. Theorem 4 — Redshift Evolution Crossover and Unique Minimum of $f_{\mathrm{PBH,gap}}(z)$

Compare the canonical PBH two-body redshift scaling $R_{\mathrm{PBH},2}(z) \propto (t(z)/t_0)^{-34/37} S_2(z)$ (with $t(z) = 11.69\,\mathrm{Gyr}\,\operatorname{asinh}(r(1+z)^{-3/2})$, $r = 1.474$) against a power-law astrophysical rate $R_{\mathrm{ast}}(z) \propto (1+z)^\kappa$ and the Madau–Dickinson (2014) star-formation rate [16]
$$\mathrm{SFR}_{\mathrm{MD}}(z) \propto \frac{(1+z)^{2.7}}{1 + ((1+z)/2.9)^{5.6}}.$$

**Theorem 4.**
1. **Local crossover exponent.** For $S_2 = \text{const}$ (valid for all $f_{\mathrm{PBH}} \lesssim 10^{-3}$), the logarithmic slope of $R_{\mathrm{PBH},2}(z)/R_{\mathrm{ast}}(z)$ at $z = 0$ changes sign at
   $$\kappa_c = -\frac{34}{37}\left.\frac{d\ln t}{d\ln(1+z)}\right|_{z=0} = \frac{51}{37}\,\frac{r}{\sqrt{1+r^2}\operatorname{asinh}(r)} \in [0.96644605, 0.96644606].$$
   Hence for any astrophysical rate rising faster than $(1+z)^{0.9665}$ near $z = 0$, the primordial fraction $f_{\mathrm{PBH,gap}}(z)$ **initially decreases** with redshift.

2. **Certified unique minimum against Madau–Dickinson SFR on $[0, 5]$.** Adaptive `arb` interval sign certification of $\frac{d}{dz}\ln(R_{\mathrm{PBH},2}/R_{\mathrm{MD}})$ (strictly negative to the left, strictly positive to the right) combined with certified analytical strict convexity $\frac{d^2}{dz^2}\ln(R_{\mathrm{PBH},2}/R_{\mathrm{MD}}) > 0$ on $[z_{\min} - 0.01, z_{\min} + 0.01]$ proves:
   - **Constant $S_2$ ($f_{\mathrm{PBH}} \lesssim 10^{-3}$):** unique minimum on $[0, 5]$ at $z_{\min} \in [1.37855170, 1.37855171]$, where the ratio relative to $z = 0$ drops to `[0.35213096, 0.35213097]`.
   - **Active $S_2(z)$ at $f_{\mathrm{PBH}} = 1$:** unique minimum on $[0, 5]$ at $z_{\min} \in [1.20028801, 1.20028802]$, where the ratio relative to $z = 0$ drops to `[0.47843904, 0.47843905]`. $\square$

---

## 6. Theorem 5 — Mass-Ratio Accretion Sign Reversal and Adiabatic Delay Bounds

Compare the exploratory single-epoch growth prescription (applied at $t_{\mathrm{acc}} = 10^{-3}\,\mathrm{Gyr}$, i.e., $z \approx 300$–$400$, before reionization or DM halo formation, omitting Eddington limits, Park–Ricotti feedback [18], and accretion spin-up)
$$u = m_1 e^{a_1}, \quad v = m_2 e^{a_2}, \quad a_i = \min\!\left(1,\; \frac{\mathrm{acc}\cdot m_i}{30}\right), \quad \tau_{\mathrm{acc}} = t_{\mathrm{acc}} + (\tau_0 - t_{\mathrm{acc}})\left(\frac{m_1+m_2}{u+v}\right)^5 \frac{m_1 m_2}{uv},$$
with common-envelope binary Bondi–Hoyle–Lyttleton (BHL) accretion in De Luca et al. (2021) [1, label `M1M2dotFIN`]:
$$\dot M_1 = \frac{\dot M_{\mathrm{bin}}}{\sqrt{2(1+q)}}, \qquad \dot M_2 = \frac{\dot M_{\mathrm{bin}}\sqrt{q}}{\sqrt{2(1+q)}}, \qquad q \equiv \frac{M_2}{M_1} \in (0, 1].$$

**Theorem 5.**
1. **Opposite signs of mass-ratio evolution.** Under binary BHL accretion [1], for every $q \in (0, 1)$ and $\dot M_{\mathrm{bin}} > 0$,
   $$\frac{\dot q}{q} = \frac{\dot M_2}{M_2} - \frac{\dot M_1}{M_1} = \frac{\dot M_{\mathrm{bin}}}{M_1\sqrt{2(1+q)}}\left(q^{-1/2} - 1\right) > 0,$$
   driving the binary strictly toward equal mass ($q \to 1$). Under the exploratory prescription, for every $m_1 > m_2 > 0$ and $\mathrm{acc} > 0$,
   $$\ln\!\frac{q_{\mathrm{f}}}{q_{\mathrm{i}}} = a_2 - a_1 = \min\!\left(1, \tfrac{\mathrm{acc}\,m_2}{30}\right) - \min\!\left(1, \tfrac{\mathrm{acc}\,m_1}{30}\right) \le 0,$$
   with **strict inequality** whenever $\mathrm{acc}\,m_2/30 < 1$, driving the binary strictly **away** from equal mass.

2. **Adiabatic coalescence-time bounds.** Because $a_1, a_2 \in [0, 1]$ and $m_1 + m_2 \le u + v \le e(m_1 + m_2)$, $m_1 m_2 \le uv \le e^2 m_1 m_2$, the post-accretion delay factor satisfies the exact bounds
   $$e^{-7} \;\le\; \frac{\tau_{\mathrm{acc}} - t_{\mathrm{acc}}}{\tau_0 - t_{\mathrm{acc}}} \;\le\; 1, \qquad e^{-7} \in [0.00091188, 0.00091189].$$
   Across tasks `1..3` at $f = 1$, $z \in [0, 0.1]$ (`verify.py`, Check 6), the empirical channel-1/channel-0 rate ratios $R_1/R_0$ range over `(min, mean, max)` = `(0.943, 1.155, 1.435)` (`acc = 0.1`), `(0.946, 1.252, 1.484)` (`acc = 0.2`), and `(1.09, 1.355, 1.571)` (`acc = 0.3`). $\square$

---

## 7. Honest Assessment of Open Scope

All five theorems and the complete dataset audit are verified by `sh verify.sh` (`check_output.txt`) and `python3 verify.py --tamper` (`8/8` rejected). What remains open to fully resolve PC-007596 is a joint, selection-corrected hierarchical Bayesian population analysis of the latest LVK catalog (GWTC-4/GWTC-5) that simultaneously includes:
1. A stellar-collapse subpopulation with physically motivated lower-gap cutoff,
2. A dynamical hierarchical-merger subpopulation (building on [5] and eccentricity-aware analyses of GW231123 [7]), and
3. A primordial subpopulation with realistic two-body plus three-body rates [4, label `eq:R3`], validated accretion/spin-up evolution [1, 8, 14, 18], and exact parameter-estimation uncertainties and injection campaigns.

Until such a joint three-component fit is performed, $f_{\mathrm{PBH,gap}}(z)$ remains consistent with $0$ at the lower end and bounded above only conditionally on the assumed PBH mass function, accretion history, and astrophysical gap rate.

---

## References

1. V. De Luca, V. Desjacques, G. Franciolini, P. Pani, and A. Riotto, *GW190521 Mass Gap Event and the Primordial Black Hole Scenario*, Phys. Rev. Lett. **126**, 051101 (2021), DOI: [10.1103/PhysRevLett.126.051101](https://doi.org/10.1103/PhysRevLett.126.051101), [arXiv:2009.01728](https://arxiv.org/abs/2009.01728).
2. B. Carr, A. J. Iovino, G. Perna, V. Vaskonen, and H. Veermäe, *Primordial black holes: constraints, potential evidence and prospects*, Riv. Nuovo Cim. (2026), DOI: [10.1007/s40766-026-00080-z](https://doi.org/10.1007/s40766-026-00080-z), [arXiv:2601.06024](https://arxiv.org/abs/2601.06024).
3. G. Franciolini, V. Baibhav, V. De Luca, K. K. Y. Ng, K. W. K. Wong, E. Berti, P. Pani, A. Riotto, and S. Vitale, *Searching for a subpopulation of primordial black holes in LIGO-Virgo gravitational-wave data*, Phys. Rev. D **105**, 083526 (2022), DOI: [10.1103/PhysRevD.105.083526](https://doi.org/10.1103/PhysRevD.105.083526), [arXiv:2105.03349](https://arxiv.org/abs/2105.03349).
4. M. Andrés-Carcasona, A. J. Iovino, E. Vallejo-Pagès, V. Vaskonen, H. Veermäe, M. Martínez, and Ll. M. Mir, *Constraints on primordial black holes from the first part of LIGO-Virgo-KAGRA fourth observing run* (2026), [arXiv:2605.15749](https://arxiv.org/abs/2605.15749).
5. Y.-J. Li, Y.-Z. Wang, S.-P. Tang, and Y.-Z. Fan, *Smoking-gun evidence for hierarchical black-hole mergers* (2026), [arXiv:2607.01121](https://arxiv.org/abs/2607.01121).
6. V. I. Dokuchaev, Yu. N. Eroshenko, V. V. Nikulin, K. A. Postnov, S. G. Rubin, and V. D. Stasenko, *Primordial black holes* (2026), [arXiv:2610.10750](https://arxiv.org/abs/2610.10750).
7. B. Wang, T. Yang, Z. Cao, B. Hu, X. Shan, and R.-G. Cai, *Evidence for orbital eccentricity supports a hierarchical origin for GW231123* (2026), [arXiv:2610.12205](https://arxiv.org/abs/2610.12205).
8. V. De Luca, G. Franciolini, and A. Riotto, *GW231123: A Possible Primordial Black Hole Origin*, Phys. Rev. Lett. **136**, 201401 (2026), DOI: [10.1103/y4x3-v6j2](https://doi.org/10.1103/y4x3-v6j2), [arXiv:2508.09965](https://arxiv.org/abs/2508.09965).
9. P. C. Peters, *Gravitational Radiation and the Motion of Two Point Masses*, Phys. Rev. **136**, B1224–B1232 (1964), DOI: [10.1103/PhysRev.136.B1224](https://doi.org/10.1103/PhysRev.136.B1224).
10. M. Sasaki, T. Suyama, T. Tanaka, and S. Yokoyama, *Primordial Black Hole Scenario for the Gravitational-Wave Event GW150914*, Phys. Rev. Lett. **117**, 061101 (2016), DOI: [10.1103/PhysRevLett.117.061101](https://doi.org/10.1103/PhysRevLett.117.061101), [arXiv:1603.08338](https://arxiv.org/abs/1603.08338).
11. Y. Ali-Haïmoud, E. D. Kovetz, and M. Kamionkowski, *Merger rate of primordial black-hole binaries*, Phys. Rev. D **96**, 123523 (2017), DOI: [10.1103/PhysRevD.96.123523](https://doi.org/10.1103/PhysRevD.96.123523), [arXiv:1709.06576](https://arxiv.org/abs/1709.06576).
12. M. Raidal, C. Spethmann, V. Vaskonen, and H. Veermäe, *Formation and evolution of primordial black hole binaries in the early universe*, JCAP **2019**(02), 018 (2019), DOI: [10.1088/1475-7516/2019/02/018](https://doi.org/10.1088/1475-7516/2019/02/018), [arXiv:1812.01930](https://arxiv.org/abs/1812.01930).
13. V. Vaskonen and H. Veermäe, *Lower bound on the primordial black hole merger rate*, Phys. Rev. D **101**, 043015 (2020), DOI: [10.1103/PhysRevD.101.043015](https://doi.org/10.1103/PhysRevD.101.043015), [arXiv:1908.09752](https://arxiv.org/abs/1908.09752).
14. V. De Luca, G. Franciolini, P. Pani, and A. Riotto, *The evolution of primordial black holes and their final observable spins*, JCAP **2020**(04), 052 (2020), DOI: [10.1088/1475-7516/2020/04/052](https://doi.org/10.1088/1475-7516/2020/04/052), [arXiv:2003.02778](https://arxiv.org/abs/2003.02778).
15. G. Hütsi, M. Raidal, V. Vaskonen, and H. Veermäe, *Two populations of LIGO-Virgo black holes*, JCAP **2021**(03), 068 (2021), DOI: [10.1088/1475-7516/2021/03/068](https://doi.org/10.1088/1475-7516/2021/03/068), [arXiv:2012.02786](https://arxiv.org/abs/2012.02786).
16. P. Madau and M. Dickinson, *Cosmic Star-Formation History*, Annu. Rev. Astron. Astrophys. **52**, 415–486 (2014), DOI: [10.1146/annurev-astro-081811-125615](https://doi.org/10.1146/annurev-astro-081811-125615), [arXiv:1403.0007](https://arxiv.org/abs/1403.0007).
17. Planck Collaboration (N. Aghanim et al.), *Planck 2018 results. VI. Cosmological parameters*, Astron. Astrophys. **641**, A6 (2020), DOI: [10.1051/0004-6361/201833910](https://doi.org/10.1051/0004-6361/201833910), [arXiv:1807.06209](https://arxiv.org/abs/1807.06209).
18. P. Jangra, D. Gaggero, B. J. Kavanagh, and J. M. Diego, *The cosmic history of Primordial Black Hole accretion and its uncertainties* (2024), [arXiv:2412.11921](https://arxiv.org/abs/2412.11921).
