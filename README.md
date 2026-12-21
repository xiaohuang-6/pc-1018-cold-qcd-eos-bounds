# PC-1018 (PC-001018): Convex-Coordinate Thermodynamic Bounds, Cold pQCD Benchmarks, Exact Toy-Model Theory, and Lossless 8,192-Row Audit (Partial Result)

**Problem:** `PC-001018` (`grand_challenge`, `nuclear` / `hot-and-dense-qcd-matter`) — *Cold baryonic QCD pressure between nuclear and perturbative densities*.

**Claim type:** `partial_result` (rigorous analytical + computer-assisted interval-arithmetic bounds and a complete lossless audit of the exploratory job package; does **not** solve first-principles cold baryonic QCD across $\mu_B \in [1.0, 2.0]\text{ GeV}$).

## What Is Proved and Verified

| Component | Key Certified Result |
|---|---|
| **Theorem 1** — Convex-coordinate reformulation & two-sided sound-speed bounds | Setting $u = \mu^{1+r}$ ($r = 1/c_{\mathrm{hi}}^2 \ge 1$) and $P(u) = p(u^{1/(1+r)})$ establishes an exact bijection between causal, thermodynamically stable cold EoSs ($c_s^2 \le c_{\mathrm{hi}}^2$, allowing arbitrary upward density jumps / first-order phase transitions) and convex functions $P$ on $[u_L, u_H]$ with $P'_+(u_L) \ge s_L$, $P'_-(u_H) \le s_H$. Feasibility holds iff $s_L \le \bar{s} \le s_H$; all Komoltsev–Kurkela (2022) Eqs. (6)–(9), (11)–(14), and Appendix B bounds follow directly. The latent heat $Q(\mu) = \mu(n_{\max}(\mu) - n_{\min}(\mu))$ is strictly unimodal with unique global maximum $Q_{\max} = \epsilon_H - \epsilon_L - r\,\Delta p$ at $\mu_c$. **Non-identifiability corollary:** whenever $s_L < \bar{s} < s_H$, the feasible class contains both a $C^\infty$ crossover witness and a first-order-transition witness at every interior $\mu_\star \in (\mu_L, \mu_H)$ with any latent heat $Q \in (0, Q(\mu_\star)]$. Extends to two-sided bounds $0 < c_{\mathrm{lo}}^2 < c_{\mathrm{hi}}^2 \le 1$ forbidding density jumps. |
| **Theorem 2** — Cold pQCD ($\mu_Q = \mu_S = 0$), conformal approach from below, $\mathrm{N}^3\mathrm{LO}$ soft positivity & certified $[1.0, 2.0]\text{ GeV}$ envelope | For massless $N_f = 3$ QCD, $\mu_Q = \mu_S = 0$ coincides identically with $\beta$-equilibrium and local electric neutrality ($\mu_e = 0$); with physical $m_s > 0$ it carries net charge density $(n_d - n_s)/3 > 0$. At $\mathcal{O}(\alpha_s)$ with one-loop running ($\beta_0 = 9$), $c_s^{-2} = 3 + \beta_0(\alpha_s/\pi)^2/(1 - 2\alpha_s/\pi) > 3$, proving $c_s^2 < 1/3$ strictly for all $\alpha_s \in (0, \pi/2)$ and monotonic approach from below as $\mu_B \to \infty$. At $\mathcal{O}(\alpha_s^2)$ (KRV 2010, $\Lambda_{\overline{\mathrm{MS}}} = 0.378\text{ GeV}$), the zero-density breakdown thresholds are $\mu_0(X=1) \in [2.213658, 2.213659]\text{ GeV}$ (above the entire $[1.0, 2.0]\text{ GeV}$ target interval), $\mu_0(X=2) \in [1.238030, 1.238031]\text{ GeV}$, and $\mu_0(X=4) \in [0.680893, 0.680894]\text{ GeV}$. Completing the square proves the $\mathrm{N}^3\mathrm{LO}$ soft HTL term $\alpha_s^3 p_3^s$ (Gorda et al. 2021, Table I) is strictly positive for every $\Lambda_h > 0$: bracket minimum $\in [0.264478, 0.267260]$ ($1\sigma$ box) and $[0.258914, 0.272824]$ ($5\sigma$ box). Recomputes exact closed-form fixed-$n$ excluded areas in $(\epsilon, p)$ for all 6 (CET, $X$) pairs (e.g. `stiff, X=2`: $0.0000\%$ at $2n_s$, $[32.9115, 32.9116]\%$ at $3n_s$, $[75.3563, 75.3564]\%$ at $5n_s$, $[93.4490, 93.4491]\%$ at $10n_s$; `stiff, X=1` at $5n_s$: $[63.9688, 63.9689]\%$) and certified $[n_{\min}, n_{\max}]$, $[p_{\min}, p_{\max}]$ tables across $\mu_B \in [1.0, 2.0]\text{ GeV}$, plus pure vacuum-anchored ($\mu_L = n_L = p_L = 0$, exact $\mu_Q = \mu_S = 0$) bounds. |
| **Theorem 3** — Exact analytical theory of the harvested synthetic ODE model | Derives the exact causal measure $P_{\mathrm{causal}}(w) = \int_0^1 \min(1, M(v, w))\,dv$ via interval arithmetic: $[0.729252, 0.730241]$ ($z=0.5$), $[0.728649, 0.729544]$ ($z=1.5$), $[0.727614, 0.728485]$ ($z=2.5$), $[0.726179, 0.727038]$ ($z=3.5$). Proves 100% conformal violation ($c_s^2(1) \ge 0.42 > 1/3$), sharp $u=0$ ceilings $n_1 \le [98.26513715, 98.26513716]$ and $\Delta p \le [75.81189690, 75.81191628]$, latent `c = 1.0` clamp threshold $w > w_{\mathrm{crit}} \in [0.91274664, 0.91274665]$ ($z > [10.784333, 10.784334]$), and certified $O(1/N^2)$ quadrature bounds including the half-interval term $\sup|g'|/(8N^2)$. |
| **Theorem 4** — Complete lossless audit of `solve.cpp` and 4 deterministic shards (8,192 rows) | Verifies `solve.cpp` (`2,207 B`, SHA-256 `77ed524c...1c43`) and all 4 deterministic gzip-9 shards (`715,765 B` raw $\to$ `314,128 B` gz, 8,192 rows, 0 field mismatches, 0 privacy hits, 0 causal/acausal misclassifications with closest certified margin $[0.0000876779, 0.0000876780]$ at `(task=3, row=1494)`). Documents 6 defects including **2,197/8,192 (26.8188%) acausal rows** (consistent with Theorem 3, pooled $z \in [0.606, 0.792]$), **8,192/8,192 (100%) superconformal rows**, **O(1/N) endpoint bias** up to $[0.0001112890, 0.0001112891]$ in `out3`, and **pooled median shifts** of $-4.7503\%$ ($\Delta p$) and $-9.5161\%$ ($n_1$) relative to the causal subset. |

## Honest Scope Limits

This contribution **does not**:
- compute $p(\mu_B)$ from first-principles nonperturbative three-color QCD with physical $u, d, s$ quark masses across $\mu_B \in [1.0, 2.0]\text{ GeV}$ at $\mu_Q = \mu_S = 0$;
- bypass the fermion sign problem or establish controlled continuum and thermodynamic limits;
- resolve the existence, location, or order of any nonanalyticities (e.g., deconfinement or color-superconducting phase transitions) inside $[1.0, 2.0]\text{ GeV}$ — indeed, Theorem 1 proves this is impossible from endpoint anchors, thermodynamic stability, and causality alone;
- substitute the $\beta$-equilibrated charge-neutral CET/pQCD anchors of Komoltsev & Kurkela (2022) Table I for exact $\mu_Q = \mu_S = 0$ massive-strange QCD anchors (the distinction is flagged explicitly throughout).

## Reproduction

```sh
sh verify.sh
```

Requires Python 3 with `python-flint` (`arb`). Zero network access, zero external paths, deterministic execution (`~1.8 s`), `8/8` genuine tamper tests invoking real verifier functions, strict outward rounding via `Fraction` on `arb.upper().man_exp()` / `arb.lower().man_exp()`, and full hygiene/privacy verification on all text/source files and decompressed `.json.gz` shards.

## Files

- `README.md` — this summary.
- `proof.md` — complete proofs of Theorems 1–4, certified tables, defect catalog, and verified primary-source bibliography.
- `log.md` — provenance, overlap check, byte-exact C++ replay confirmation, source verification, and audit log.
- `candidate.json` — structured submission metadata and certified results.
- `solve.cpp` — archived original exploratory solver (`2,207 B`).
- `data/results_0.json.gz` .. `data/results_3.json.gz` — deterministic gzip-9 (`mtime=0`) lossless shards (`715,765 B` raw $\to$ `314,128 B` gz).
- `verify.py`, `verify.sh` — self-contained verifier and shell wrapper.
- `check_output.txt` — exact stdout of `sh verify.sh`.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
