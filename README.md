# PC-007596: Primordial Contribution to Mergers in the Upper Pair-Instability Mass Gap (Partial Result)

**Claim:** `partial_result` — certified analytical bounds on the canonical early-binary two-body upper-gap merger rate $R_{\mathrm{PBH,gap}}(z)$, exact $S_1$ suppression sandwich, redshift crossover/minimum theorem, mass-ratio accretion sign-reversal theorem, and a complete audit of the 2,048-cell (`61,440`-bin) exploratory simulation archive.

## What Is Proved & Audited

| Component | Key Certified Result |
|---|---|
| **Data audit** | `4` tasks × `512` cells × `30` bins = `61,440` bins (`data/pc7596_audit_data.json.gz`, SHA-256 `8d5055cce1d75ab6c81a8a110b1f4d1da95726144b65419caa34cdc5c0b07902`); all `20,480` channel-2 bins identically zero; all `5,120` task-0 channel-0/channel-1 pairs identical; `0` monotonicity/moment violations; `R_gap,intr` omitted (only selection-weighted `R_gap,sel` recorded); Garwood 95% zero-count bound `-ln(0.05) in [2.99573227, 2.99573228]`. |
| **Theorem 1 (Solver audit)** | Exact Peters (1964) ratio `768/425 in [1.80705882, 1.80705883]`; dropped factor `1/2` in `j` (`c_j = 2` vs `1` / `0.95`) inflates delay by `128` (exact) / `[183.292515, 183.292516]`, cancelling the single-neighbor overestimate (`[2.31882e+06, 2.31883e+06]` vs `1.6e6`) to `[0.977898, 0.977899]`; `D_L` proxy underestimates exact flat-$\Lambda$CDM by `[-1.579, -1.578]%` ($z=0.05$) to `[-11.064, -11.063]%` ($z=1.50$); exact 1D Fubini + `gamma_upper` decoupling-cut integral (`acb.integral`) matches pooled 16M-trial MC (`cnt = 6598`, `exp in [6485.56, 6485.61]`, `z in [1.3955, 1.3961]`). |
| **Theorem 2 (`S_1` sandwich & tilt)** | Elementary `0 <= F(z) <= (3/10) z^2` proof gives `S_{1,min} <= S_1 <= e^{-\bar N} I(a)` unconditionally (`c_S in [1.42277763, 1.42277764]`), refuting the false bound `e^{-\bar N} S_{1,max} in [0.164189, 0.164190] < S_{1,min} in [0.166381, 0.166382]` at $f_{\mathrm{PBH}} = 10^{-4}$; missing `S_1 S_2` causes exploratory `f=1, m_c=35` overestimate factor `[202.86, 447.83]`; exact `2 cosh` factorization (certified 2D `arb` GL + Cauchy–Hermite remainder) quantifies mass tilt vs i.i.d. and reports raw archive diagnostics (`+3.09σ`/`+4.34σ` selection-bias claims withdrawn because `R_gap,intr` and second moments are omitted). |
| **Theorem 3 (Model-conditional $\mathcal{P}_-$ bound)** | Over Borel probability measures $\psi_\rho$ with **finite inverse mass moment** $\int m^{-1}\,d\psi_\rho < \infty$ (conditional on extrapolating the Poisson $\bar N$ prescription and $S_2$ fit), 2D `flint.arb` B&B certifies $R_{\mathrm{PBH,gap}}(z=0; [60,120]) \le$ `[0.28162, 0.28163]` ($f=10^{-4}$), `[1.11008, 1.11009]` ($3\times 10^{-4}$), `[6.09332, 6.09333]` ($10^{-3}$), `[85.58330, 85.58331]` ($10^{-2}$) $\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$; corrected bimodal witness $(60, 0.12, 0.93)$ including $(60, 60)$ achieves `R12 + R11 in [0.24752, 0.25453]` at $f=10^{-4}$ (`UB/Rtot in [1.1064, 1.1378]`, `Rtot/mono in [8.652, 9.149]`); `(60, 1.27, 0.93)` achieves `[3.19481, 3.22102]` at $f=10^{-3}$. Monochromatic $m = 60$, $f = 10^{-4}$ at $z = 0.2$ divided by the nominal GWTC-5 `pop_2` rate `2.7` gives `[0.01240, 0.01276]`. Certified 2D `arb` GL + analytic tail log-normal table reports both number-median and mass-median conventions (`max_tot_tail <= 6.143e-14`, `max_gap_tail <= 3.144e-16`; differing by `10^7×` at $f=0.1, m_c=10, \sigma=1.5$). |
| **Theorem 4 (Redshift minimum)** | Local crossover exponent $\kappa_c \in [0.96644605, 0.96644606]$; certified unique minimum of $R_{\mathrm{PBH},2}(z)/\mathrm{SFR}_{\mathrm{MD}}(z)$ on $[0, 5]$ at $z_{\min} \in [1.37855170, 1.37855171]$ (constant $S_2$, depth `[0.35213096, 0.35213097]`) and $z_{\min} \in [1.20028801, 1.20028802]$ (active $S_2(z)$, $f = 1$, depth `[0.47843904, 0.47843905]`). |
| **Theorem 5 (Accretion sign reversal)** | Exploratory growth drives $\Delta\ln q < 0$ (away from $q=1$ whenever $\mathrm{acc}\cdot m_2/30 < 1$), opposite to binary BHL accretion ($\dot q/q > 0$, De Luca et al. 2021); exact adiabatic delay factor floor $e^{-7} \in [0.00091188, 0.00091189]$. |

## Distinct from Earlier Submissions

No prior submission exists for PC-007596. Related submissions address separate scopes: `#1890` (PC-100, unsuppressed pair-rate bounds on $f_{\mathrm{PBH}}$), `#454` (PC-135, single-event GW231123 thin-disk accretion budgets), and `#3931` (PC-9010, discrete rank-one packing cycle tests).

## Honest Limits

Leaves open a joint, selection-corrected hierarchical Bayesian fit of the full LVK catalog (GWTC-4/GWTC-5) simultaneously containing stellar-collapse, hierarchical-merger, and primordial components with parameter-estimation uncertainties, spins, three-body PBH rates, and validated accretion/spin-up evolution.

## Reproduction

Requires Python 3 with `python-flint` (no `numpy` or `scipy` required).

```sh
sh verify.sh
diff -u check_output.txt <(sh verify.sh)
python3 verify.py --tamper
```

Expected: exit `0`, byte-identical to `check_output.txt`, `SUMMARY_JSON "status": "PASS"`, `235` outward intervals, `TAMPER_SUITE: 10/10 rejected` (runtime ~`11.0 s`).

## Files

- `README.md` — this summary
- `proof.md` — full analytical derivations, audit findings, and verified references
- `verify.py` — self-contained `flint.arb` verification script and `--tamper` suite
- `verify.sh` — single-command reproduction wrapper
- `check_output.txt` — exact stdout of `sh verify.sh`
- `data/pc7596_audit_data.json.gz` — scrubbed lossless archive of the 4 exploratory simulation runs
- `log.md` — concise scrubbed verification log
- `candidate.json` — structured submission metadata

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
