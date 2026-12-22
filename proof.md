# Rigorous Proofs and Complete Audit for PC-1018 (`PC-001018`)

**Title:** *Cold baryonic QCD pressure between nuclear and perturbative densities* — convex-coordinate thermodynamic bounds, cold pQCD benchmarks ($\mu_Q = \mu_S = 0$), exact synthetic ODE theory, and lossless 8,192-row audit (partial result).

All numerical enclosures below are produced by `verify.py` using `python-flint` (`arb`, 120-digit working precision) with strict outward rounding via exact `Fraction` conversion of `arb.lower().man_exp()` (floor) and `arb.upper().man_exp()` (ceiling). Zero binary-float rounding is used for any certified bound. Enclosures in Theorems 2.3, 2.4, and the pure vacuum-anchored bounds are conditional on the explicitly stated fixed point inputs or quoted Table I uncertainty boxes rather than unconditional QCD bounds.

---

## 0. Notation, Problem Statement, and Prior Results vs. New Contributions

In three-color QCD ($N_c = 3$) with physical $u, d, s$ quark masses at zero temperature ($T = 0$) and zero electric-charge and strangeness chemical potentials ($\mu_Q = \mu_S = 0$), each quark flavor shares the common chemical potential $\mu_q = \mu_B / 3$. The vacuum-subtracted equilibrium grand potential per volume is $\Omega(\mu_B)/V = -p(\mu_B)$, where $p(\mu_B)$ is continuous and convex in $\mu_B$, $n_B(\mu_B) = \partial_{\mu_B} p(\mu_B) \ge 0$ wherever differentiable (with subdifferential $[n_B(\mu_B^-), n_B(\mu_B^+)]$ at any first-order transition), and $\epsilon(\mu_B) = -p(\mu_B) + \mu_B n_B(\mu_B)$. The open challenge asks for $p(\mu_B)$ from first principles across $\mu_B \in [1.0, 2.0]\text{ GeV}$ with controlled continuum and thermodynamic limits and resolution of the location and order of any nonanalyticities.

### Relationship to Prior Work and What Is New Here

- **Credited prior results (Komoltsev & Kurkela 2022 [4]):** The thermodynamic stability and causality bounds $n_{\min}(\mu)$, $n_{\max}(\mu)$, $\mu_c$, $Q(\mu)$, $Q_{\max}$, $n_c(\mu)$, $p_{\min}(\mu_0, n_0)$, $p_{\max}(\mu_0, n_0)$, the limiting sound speed $c_{s,\mathrm{lim,min}}^2$, and the fixed-$n$ excluded $(\epsilon, p)$ areas were already established by Komoltsev and Kurkela, *Phys. Rev. Lett.* **128**, 202701 (2022), `arXiv:2111.05350v2`. *Equation-numbering convention:* all citations to [4] below follow the **RevTeX `arXiv:2111.05350v2` `.tex`/PDF layout** (Eqs. (1)–(14), App. A Eqs. (A1)–(A2), App. B Eqs. (B1)–(B13)), as distinct from the `arXiv:2111.05350v2` HTML (LaTeXML) sequential numbering (where $\mu_c$ is `(9)`, $Q_{\max}$ is `(14)`, $n_c$ is `(15)`, $p_{\min}/p_{\max}$ are `(16)–(18)`, and App. B is `(25)–(37)`). (Sources were verified directly from the `arXiv:2111.05350v2` `.tex`/PDF and HTML, not the paywalled APS PRL PDF.)
- **Credited prior results (Gorda et al. 2021 [3]):** For the $\mathrm{N}^3\mathrm{LO}$ soft HTL pressure term $\alpha_s^3 p_3^s$, Gorda et al., *Phys. Rev. Lett.* **127**, 162003 (2021), `arXiv:2103.05658v2`, already noted both the positivity of $\alpha_s^3 p_3^s$ (*Results* discussion of Fig. 3: *"$\alpha_s^3 p_3^s$ is the first positive correction in the perturbative series"*) and the PMS factorization-scale ratio $\Lambda_h^{\mathrm{PMS}}/m_E \approx 0.275$ (Fig. 3 caption).
- **What is new here:** (1) the exact convex-coordinate bijection proof ($u = \mu^{1+r}$, $P(u) = p(u^{1/(1+r)})$) deriving all one-sided bounds from supporting lines and subgradients and characterizing the $\mu_L = 0$ plateau of $Q(\mu)$ on $[\mu_c, \mu_H]$; (2) explicit $C^\infty$ crossover and arbitrary-latent-heat first-order jump witnesses establishing non-identifiability whenever $s_L < \bar{s} < s_H$; (3) the two-sided sound-speed feasibility criterion ($0 < c_{\mathrm{lo}}^2 < c_{\mathrm{hi}}^2 \le 1$, forbidding density jumps, with domain $k_L > 0$); (4) closed-form `python-flint` (`arb`) + exact `Fraction` outward-rounded interval certification (including the four exact fixed-$n$ $(\epsilon, p)$ area antiderivatives and the $1\sigma$/$5\sigma$ Table I box positivity certificate for $\alpha_s^3 p_3^s$ at all $\Lambda_h > 0$); (5) pure vacuum-anchored ($\mu_L = n_L = p_L = 0$, exact $\mu_Q = \mu_S = 0$) bounds; and (6) the exact theory and lossless 8,192-row audit of `jobs/PC-1018` (Theorems 3–4).

---

## 1. Theorem 1 — Convex-Coordinate Reformulation, Two-Sided Sound-Speed Bounds, Maximal Latent Heat, and Phase-Transition Non-Identifiability

Let $0 \le \mu_L < \mu_H$, $n_L, n_H \ge 0$ (with $n_L = 0$ if $\mu_L = 0$), $p_L, p_H \in \mathbb{R}$, $\Delta p := p_H - p_L$, and $0 < c_{\mathrm{hi}}^2 \le 1$. Set $r := 1/c_{\mathrm{hi}}^2 \ge 1$. Define the admissible class $\mathcal{A}_r$ of right-continuous, non-decreasing baryon densities $n : [\mu_L, \mu_H] \to [0, \infty)$ satisfying:
1. **Boundary anchors:** $n(\mu_L^-) = n_L$, $n(\mu_H^+) = n_H$, $p(\mu_L) = p_L$, $p(\mu_H) = p_H$, where $p(\mu) := p_L + \int_{\mu_L}^{\mu} n(t)\,dt$ (so $\int_{\mu_L}^{\mu_H} n(t)\,dt = \Delta p$). Note that jumps at $\mu_L$ ($n(\mu_L^+) \ge n_L$) and $\mu_H$ ($n(\mu_H^-) \le n_H$) are allowed, matching Komoltsev & Kurkela (2022) [4, Sec. II].
2. **Thermodynamic stability and causality ($c_s^2 \le c_{\mathrm{hi}}^2$):** the Radon–Stieltjes measure satisfies $\mu\,dn \ge r\,n\,d\mu$ on $(\mu_L, \mu_H)$ (equivalently $c_s^{-2} = (\mu/n)\partial_\mu n \ge r$ wherever smooth, cf. [4, Eq. (3)] and [5, Appendix E], together with $dn \ge 0$ allowing arbitrary upward jump discontinuities).

Define the coordinate transformation and normalized slopes:
$$u := \mu^{1+r}, \qquad u_L := \mu_L^{1+r}, \qquad u_H := \mu_H^{1+r}, \qquad P(u) := p\!\left(u^{1/(1+r)}\right),$$
$$s_L := \begin{cases} 0 & (\mu_L = n_L = 0), \\ \dfrac{n_L}{(1+r)\mu_L^r} & (\mu_L > 0), \end{cases} \qquad s_H := \frac{n_H}{(1+r)\mu_H^r}, \qquad \bar{s} := \frac{\Delta p}{u_H - u_L}.$$

### Statement

1. **(Convex bijection and exact feasibility.)** A pair $(p, n)$ belongs to $\mathcal{A}_r$ if and only if $P : [u_L, u_H] \to \mathbb{R}$ belongs to
   $$\mathcal{C}_r := \bigl\{\, P : [u_L, u_H] \to \mathbb{R} \;\big|\; P \text{ convex},\; P(u_L) = p_L,\; P(u_H) = p_H,\; P'_+(u_L) \ge s_L,\; P'_-(u_H) \le s_H \,\bigr\},$$
   with $n(\mu) = (1+r)\mu^r P'(\mu^{1+r})$ (left/right derivatives at jumps). Moreover, $\mathcal{C}_r \ne \varnothing$ if and only if
   $$s_L \le \bar{s} \le s_H.$$
2. **(Exact pointwise envelopes; recovering Komoltsev–Kurkela 2022 [4, RevTeX `arXiv:2111.05350v2` Eqs. (6)–(9), (11)–(14), App. B Eqs. (B2)–(B10)].)** Assume $s_L \le \bar{s} \le s_H$ and $s_L < s_H$, and define
   $$u_c := \frac{s_H u_H - s_L u_L - \Delta p}{s_H - s_L}, \qquad \mu_c := u_c^{1/(1+r)}.$$
   Then $u_c \in [u_L, u_H]$, and every $P \in \mathcal{C}_r$ obeys, for all $u \in [u_L, u_H]$:
   $$P_{\min}(u) := \max\!\bigl(p_L + s_L(u - u_L),\; p_H - s_H(u_H - u)\bigr) \;\le\; P(u) \;\le\; p_L + \bar{s}(u - u_L) =: P_{\max}(u).$$
   For every $u \in (u_L, u_H)$ and every subgradient $s \in [P'_-(u), P'_+(u)]$,
   $$s_{\min}(u) \;\le\; s \;\le\; s_{\max}(u),$$
   where
   $$s_{\min}(u) := \max\!\left(s_L,\; s_H - \frac{(s_H - \bar{s})(u_H - u_L)}{u - u_L}\right), \qquad s_{\max}(u) := \min\!\left(s_H,\; s_L + \frac{(\bar{s} - s_L)(u_H - u_L)}{u_H - u}\right),$$
   both switching between branches at the same point $u = u_c$ (with endpoint values $s_{\min}(u_L) = s_L$, $s_{\max}(u_L) = \bar{s}$, $s_{\min}(u_H) = \bar{s}$, $s_{\max}(u_H) = s_H$). Furthermore, for any admissible pair $(u_0, s_0)$ with $s_0 = n_0/((1+r)\mu_0^r) \in [s_{\min}(u_0), s_{\max}(u_0)]$,
   $$P_{\min}(u_0) \;\le\; P(u_0) \;\le\; \min\!\bigl(p_L + s_0(u_0 - u_L),\; p_H - s_0(u_H - u_0)\bigr),$$
   switching at $s_0 = \bar{s}$ (i.e., $n_0 = n_c(\mu_0) := (1+r)\bar{s}\,\mu_0^r$). Every bound is sharp and attained in $\mathcal{C}_r$.
3. **(Global maximum of latent heat and non-identifiability.)** Let $Q(\mu) := \mu\bigl(n_{\max}(\mu) - n_{\min}(\mu)\bigr) = (1+r)u\bigl(s_{\max}(u) - s_{\min}(u)\bigr)$ (cf. [4, Eq. (10) and App. B Eqs. (B5)–(B6)]). Assume $s_L < \bar{s} < s_H$. Then $Q(\mu)$ is strictly increasing on $[\mu_L, \mu_c]$, and:
   - if **$\mu_L > 0$** ($u_L > 0$), $Q(\mu)$ is strictly decreasing on $[\mu_c, \mu_H]$ and attains its **unique** global maximum at $\mu = \mu_c$;
   - if **$\mu_L = n_L = 0$** ($u_L = s_L = 0$), $Q(\mu) = \mu_H n_H - (1+r)(p_H - p_L) = Q_{\max}$ is **identically constant** across all of $[\mu_c, \mu_H]$, so $\mu = \mu_c$ is the **smallest** (leftmost), rather than unique, global maximizer.

   In both cases the maximum value is
   $$Q_{\max} = Q(\mu_c) = (1+r)\bigl(s_H u_H - s_L u_L - \Delta p\bigr) = \epsilon_H - \epsilon_L - r\,\Delta p.$$
   Moreover, whenever $s_L < \bar{s} < s_H$, $\mathcal{C}_r$ simultaneously contains:
   - a $C^\infty$ crossover EoS on $(\mu_L, \mu_H)$ with strictly increasing $n(\mu)$ and $0 < c_s^2(\mu) < c_{\mathrm{hi}}^2$ everywhere; and
   - for every interior $\mu_\star \in (\mu_L, \mu_H)$ and every $Q \in (0, Q(\mu_\star)]$, an admissible EoS exhibiting a first-order phase transition at $\mu_\star$ with exact latent heat $Q$.
4. **(Two-sided sound-speed generalization $0 < c_{\mathrm{lo}}^2 < c_{\mathrm{hi}}^2 \le 1$.)** Set $r_1 := 1/c_{\mathrm{hi}}^2 < r_2 := 1/c_{\mathrm{lo}}^2$ and $\gamma := (r_2 - r_1)/(1 + r_1) > 0$, with $u := \mu^{1+r_1}$, $f(u) := n(\mu)/\mu^{r_1}$, $k_L := f(u_L)$, $k_H := f(u_H)$, assuming **$\mu_L > 0$ and $k_L > 0$ (equivalently $n_L > 0$)** so that $n(\mu) > 0$ everywhere and $u_{\mathrm{bot}}, u_{\mathrm{top}}$ do not divide by zero (by contrast, $k_L = 0$ forces the trivial zero solution $k_H = 0$, $n \equiv 0$, $\Delta p = 0$, where $c_s^2$ is undefined). Then $c_{\mathrm{lo}}^2 \le c_s^2 \le c_{\mathrm{hi}}^2$ holds iff $f$ is continuous (forbidding all first-order phase transitions) and satisfies
   $$f(u_1) \;\le\; f(u_2) \;\le\; f(u_1)\left(\frac{u_2}{u_1}\right)^\gamma \qquad \forall\, u_L \le u_1 \le u_2 \le u_H.$$
   Exact feasibility holds iff $k_L \le k_H \le k_L(u_H/u_L)^\gamma$ and
   $$I_{\mathrm{bot}} := \int_{u_L}^{u_H} \max\!\bigl(k_L,\, k_H(u/u_H)^\gamma\bigr)\,du \;\le\; (1+r_1)\Delta p \;\le\; \int_{u_L}^{u_H} \min\!\bigl(k_H,\, k_L(u/u_L)^\gamma\bigr)\,du =: I_{\mathrm{top}},$$
   with closed-form switch points $u_{\mathrm{bot}} = u_H(k_L/k_H)^{1/\gamma}$ and $u_{\mathrm{top}} = u_L(k_H/k_L)^{1/\gamma}$.

### Proof

**(1)** Let $f(\mu) := n(\mu)/\mu^r$ on $(\mu_L, \mu_H)$. For any $\mu_L < \mu_1 < \mu_2 < \mu_H$, Stieltjes integration by parts gives
$$f(\mu_2) - f(\mu_1) = \int_{(\mu_1, \mu_2]} t^{-r}\,dn(t) - r \int_{\mu_1}^{\mu_2} t^{-r-1} n(t)\,dt = \int_{(\mu_1, \mu_2]} t^{-r-1}\bigl(t\,dn(t) - r\,n(t)\,dt\bigr).$$
Since $t^{-r-1} > 0$, we have $\mu\,dn \ge r\,n\,d\mu$ as Radon measures iff $f$ is non-decreasing on $(\mu_L, \mu_H)$. Because $du = (1+r)\mu^r\,d\mu$, we have $p(\mu) = p_L + \int_{u_L}^{u} \frac{f(t^{1/(1+r)})}{1+r}\,dt$, whose integrand $s(u) := f(u^{1/(1+r)})/(1+r)$ is non-decreasing on $(u_L, u_H)$ iff $P(u)$ is convex on $[u_L, u_H]$, with left/right derivatives $P'_\pm(u) = s(u^\pm)$ matching $n(\mu^\pm)/(1+r)\mu^r$. The boundary conditions $n(\mu_L^+) \ge n_L$ and $n(\mu_H^-) \le n_H$ translate directly to $P'_+(u_L) \ge s_L$ and $P'_-(u_H) \le s_H$ (for $\mu_L = n_L = 0$, $n(\mu) \ge 0$ gives $P'_+(0) \ge 0 = s_L$). For necessity of feasibility, monotonicity of $P'$ gives $s_L \le P'_+(u_L) \le P'(u) \le P'_-(u_H) \le s_H$ a.e.; averaging over $[u_L, u_H]$ gives $s_L \le \bar{s} \le s_H$. For sufficiency, the single-segment linear function $P(u) = p_L + \bar{s}(u - u_L)$ satisfies $P(u_L) = p_L$, $P(u_H) = p_H$, is convex, and has constant derivative $\bar{s} \in [s_L, s_H]$, so $P \in \mathcal{C}_r$.

**(2)** For any $P \in \mathcal{C}_r$ and $u \in [u_L, u_H]$:
- The supporting lines at $u_L$ (slope $s_L \le P'_+(u_L)$) and $u_H$ (slope $s_H \ge P'_-(u_H)$) yield $P(u) \ge p_L + s_L(u - u_L)$ and $P(u) \ge p_H - s_H(u_H - u)$, hence $P(u) \ge P_{\min}(u)$.
- Convexity on $[u_L, u_H]$ yields $P(u) \le p_L + \bar{s}(u - u_L) = P_{\max}(u)$.
- Setting $p_L + s_L(u_c - u_L) = p_H - s_H(u_H - u_c)$ yields $(s_H - s_L)u_c = s_H u_H - s_L u_L - \Delta p$. Since $s_L \le \bar{s} \le s_H$ and $s_L < s_H$, rewriting gives $u_c - u_L = \frac{(s_H - \bar{s})(u_H - u_L)}{s_H - s_L} \ge 0$ and $u_H - u_c = \frac{(\bar{s} - s_L)(u_H - u_L)}{s_H - s_L} \ge 0$, proving $u_c \in [u_L, u_H]$.
- For any $u \in (u_L, u_H)$ and any subgradient $s \in [P'_-(u), P'_+(u)]$, monotonicity of slopes gives $s \ge \frac{P(u) - p_L}{u - u_L} \ge \frac{P_{\min}(u) - p_L}{u - u_L}$ and $s \ge s_L$. For $u \le u_c$, $P_{\min}(u) = p_L + s_L(u - u_L)$ gives $s \ge s_L$; for $u > u_c$, $P_{\min}(u) = p_H - s_H(u_H - u)$ gives $s \ge \frac{\Delta p - s_H(u_H - u)}{u - u_L} = s_H - \frac{(s_H - \bar{s})(u_H - u_L)}{u - u_L}$. Symmetrically, $s \le \min\bigl(s_H, \frac{p_H - P_{\min}(u)}{u_H - u}\bigr) = s_{\max}(u)$, switching at the exact same $u_c$.
- At fixed $(u_0, s_0)$ with $s_0 \in [P'_-(u_0), P'_+(u_0)]$, the supporting line of slope $s_0$ at $u_0$ yields $p_L \ge P(u_0) - s_0(u_0 - u_L)$ and $p_H \ge P(u_0) + s_0(u_H - u_0)$, hence $P(u_0) \le \min(p_L + s_0(u_0 - u_L), p_H - s_0(u_H - u_0))$; the two terms coincide iff $s_0 = \bar{s}$, i.e., $n_0 = n_c(\mu_0)$.
- Sharpness: $P_{\max}$ is itself in $\mathcal{C}_r$; $P_{\min}$ is itself in $\mathcal{C}_r$ (piecewise linear with kink at $u_c$ from $s_L$ to $s_H$); for any $u_0 \in (u_L, u_H)$, the piecewise-linear convex function joining $(u_L, p_L)$ to $(u_0, P_{\min}(u_0))$ to $(u_H, p_H)$ attains $P_{\min}(u_0)$, $s_{\min}(u_0) = P'_-(u_0)$, and $s_{\max}(u_0) = P'_+(u_0)$ simultaneously! And for fixed $(u_0, s_0)$, extending a line of slope $s_0$ from $u_0$ to the closer boundary ($u_L$ if $s_0 \le \bar{s}$, $u_H$ if $s_0 \ge \bar{s}$) and connecting linearly to the other boundary attains $\min(p_L + s_0(u_0 - u_L), p_H - s_0(u_H - u_0))$ inside $\mathcal{C}_r$.

Converting back via $u = \mu^{1+r}$ and $n = (1+r)\mu^r s$ reproduces the established formulas of Komoltsev & Kurkela (2022) [4] — Eqs. (6)–(9), (11)–(14), and Appendix B Eqs. (B2)–(B4), (B7)–(B10) in the RevTeX `arXiv:2111.05350v2` `.tex`/PDF layout (including the $n_0 > n_c(\mu_0)$ branch of $p_{\max}$; Eqs. (10) and (B5)–(B6) map to Part 3 below). In `arXiv:2111.05350v2` HTML (LaTeXML) sequential numbering, those correspond to $\mu_c$ = `(9)`, $Q_{\max}$ = `(14)`, $n_c$ = `(15)`, $p_{\min}/p_{\max}$ = `(16)–(18)`, and Appendix B = `(25)–(37)`.

**(3)** Put $A := (\bar{s} - s_L)(u_H - u_L) > 0$ and $B := (s_H - \bar{s})(u_H - u_L) > 0$. Then:
- for $u \in [u_L, u_c]$: $Q(\mu) = (1+r)u\bigl(s_{\max}(u) - s_L\bigr) = (1+r)A\,\dfrac{u}{u_H - u}$, strictly increasing since $u \mapsto u/(u_H - u) = u_H/(u_H - u) - 1$ is strictly increasing on $[0, u_H)$;
- for $u \in [u_c, u_H]$: $Q(\mu) = (1+r)u\bigl(s_H - s_{\min}(u)\bigr) = (1+r)B\,\dfrac{u}{u - u_L}$. When **$\mu_L > 0$** ($u_L > 0$), $u \mapsto u/(u - u_L) = 1 + u_L/(u - u_L)$ is strictly decreasing on $(u_L, \infty)$, so $\mu = \mu_c$ is the **unique** global maximizer. When **$\mu_L = n_L = 0$** ($u_L = s_L = 0$), we have $u/(u - u_L) \equiv 1$ and $B = s_H u_H - \Delta p$, so $Q(\mu) = (1+r)(s_H u_H - \Delta p) = \mu_H n_H - (1+r)(p_H - p_L) = Q_{\max}$ is **identically constant** on all of $[\mu_c, \mu_H]$; hence the global maximizer set is $[\mu_c, \mu_H]$ and $\mu_c$ is its **smallest** element.

Substituting $u_c = (A u_L + B u_H)/(A + B)$ (equivalently $u_H - u_c = A/(s_H - s_L)$ and $u_c - u_L = B/(s_H - s_L)$), we have $s_{\max}(u_c) - s_{\min}(u_c) = s_H - s_L$, giving
$$Q(\mu_c) = (1+r)u_c(s_H - s_L) = (1+r)(s_H u_H - s_L u_L - \Delta p) = \mu_H n_H - \mu_L n_L - (1+r)\Delta p = \epsilon_H - \epsilon_L - r\,\Delta p.$$
(Notice the algebraic identity holds directly using $\epsilon = \mu n - p$!)

For non-identifiability when $s_L < \bar{s} < s_H$, set $k_L := (1+r)s_L$, $k_H := (1+r)s_H$, $\bar{k} := (1+r)\bar{s}$, and $\alpha := \frac{k_H - k_L}{\bar{k} - k_L} - 1 > 0$. Define
$$f_{\mathrm{sm}}(u) := k_L + (k_H - k_L)\left(\frac{u - u_L}{u_H - u_L}\right)^\alpha, \qquad P_{\mathrm{sm}}(u) := p_L + \frac{1}{1+r}\int_{u_L}^{u} f_{\mathrm{sm}}(t)\,dt.$$
Then $f_{\mathrm{sm}}$ is $C^\infty$ and strictly increasing on $(u_L, u_H)$ with $f_{\mathrm{sm}}(u_L) = k_L$, $f_{\mathrm{sm}}(u_H) = k_H$, and $\frac{1}{u_H - u_L}\int_{u_L}^{u_H} f_{\mathrm{sm}}(t)\,dt = k_L + \frac{k_H - k_L}{\alpha + 1} = \bar{k}$, so $P_{\mathrm{sm}} \in \mathcal{C}_r$ with $0 < c_s^2(\mu) < c_{\mathrm{hi}}^2$ strictly on $(\mu_L, \mu_H)$ (no nonanalyticities). Conversely, for any $\mu_\star \in (\mu_L, \mu_H)$ with $u_\star = \mu_\star^{1+r}$, let $P_{\mathrm{jmp}}^{(\mu_\star)} \in \mathcal{C}_r$ be the two-segment piecewise-linear function connecting $(u_L, p_L)$ to $(u_\star, P_{\min}(u_\star))$ to $(u_H, p_H)$, which has a single first-order jump of exact latent heat $Q(\mu_\star)$. By convexity of $\mathcal{C}_r$, for every $\lambda \in (0, 1]$, $P_\lambda := (1 - \lambda)P_{\mathrm{sm}} + \lambda P_{\mathrm{jmp}}^{(\mu_\star)} \in \mathcal{C}_r$ has a single first-order phase transition at $\mu_\star$ with exact latent heat $\lambda Q(\mu_\star)$ (since $P_{\mathrm{sm}}$ is $C^1$ at $u_\star$).

**(4)** Set $g(\mu) := n(\mu)/\mu^{r_2}$. By the same Stieltjes identity, $c_s^2 \ge c_{\mathrm{lo}}^2$ (i.e., $\mu\,dn \le r_2\,n\,d\mu$) iff $g$ is non-increasing, which forbids upward jumps (while $dn \ge 0$ forbids downward jumps), so $n$ is continuous and absolutely continuous with $r_1 \le \frac{d\ln n}{d\ln \mu} \le r_2$ a.e. Since $f(u) = n(\mu)/\mu^{r_1} = g(\mu)\,\mu^{r_2 - r_1} = g(u^{1/(1+r_1)})\,u^\gamma$, monotonicity of $f$ ascending and $f(u)u^{-\gamma}$ descending is equivalent to $f(u_1) \le f(u_2) \le f(u_1)(u_2/u_1)^\gamma$ for all $u_L \le u_1 \le u_2 \le u_H$. Applying this to $u_1 = u_L$ and $u_2 = u_H$ gives $\max(k_L, k_H(u/u_H)^\gamma) \le f(u) \le \min(k_H, k_L(u/u_L)^\gamma)$, proving necessity of $k_L \le k_H \le k_L(u_H/u_L)^\gamma$ and $I_{\mathrm{bot}} \le (1+r_1)\Delta p \le I_{\mathrm{top}}$. Sufficiency holds because both $f_{\mathrm{bot}}$ and $f_{\mathrm{top}}$ are themselves admissible (continuous, piecewise slope-$0$ and slope-$\gamma$ in $(\ln u, \ln f)$ coordinates), so for any intermediate area, a unique convex combination $(1-\theta)f_{\mathrm{bot}} + \theta f_{\mathrm{top}}$ ($\theta \in [0, 1]$) preserves both slope inequalities (since linear combinations with nonnegative weights preserve $\frac{f(u_2)}{f(u_1)} \in [1, (u_2/u_1)^\gamma]$!) and hits $(1+r_1)\Delta p$ identically. $\square$

*Numerical verification (`verify.py`):* Rational checks at $r = 1, \mu_L = 1 > 0$ ($u_c = 3$, $Q_{\max} = 3$, strict unimodality across 39/39 steps, unique maximizer, smooth & jump witnesses), degenerate check at $r = 1, \mu_L = n_L = 0$ ($u_c = 2$, $Q_{\max} = 4$, strictly increasing on $[0, \mu_c)$ and constant $Q(\mu) = Q_{\max}$ across 21/21 grid points on $[\mu_c, \mu_H]$), $r = 3/2$ ($u_c, Q_{\max} \in [12.999999, 13.000001]$), and two-sided $[r_1 = 1, r_2 = 2]$ ($\gamma = 1/2$, $k_L = 1 > 0$, $u_{\mathrm{bot}} = u_{\mathrm{top}} = 4$, $I_{\mathrm{bot}} \in [21.666666, 21.666667]$, $I_{\mathrm{top}} \in [28.666666, 28.666667]$, with `k_L = 0` rejected by the domain guard).

---

## 2. Theorem 2 — Cold pQCD Benchmarks ($\mu_Q = \mu_S = 0$), Conformal Approach from Below, $\mathrm{N}^3\mathrm{LO}$ Soft Positivity, and Certified $[1.0, 2.0]\text{ GeV}$ Envelope

### Statement & Proof

1. **Exact relation between $\mu_Q = \mu_S = 0$ and $\beta$-equilibrium.**
   In $N_f = 3$ QCD with $m_u = m_d = m_s = 0$, setting $\mu_Q = \mu_S = 0$ yields $\mu_u = \mu_d = \mu_s = \mu_B/3$, so by flavor symmetry $n_u = n_d = n_s$ and the electric charge density is $n_Q = \frac{2}{3}n_u - \frac{1}{3}n_d - \frac{1}{3}n_s = 0$ identically; thus $\mu_Q = \mu_S = 0$ coincides exactly with local electric neutrality and $\beta$-equilibrium ($\mu_e = 0$). By contrast, for physical quark masses $0 < m_u < m_d < m_s$ (as required by `PC-001018`), fixing $\mu_u = \mu_d = \mu_s = \mu_B/3$ yields $n_u > n_d > n_s$ and hence nonzero positive quark charge density
   $$n_Q = \frac{2}{3}n_u - \frac{1}{3}n_d - \frac{1}{3}n_s = \frac{2n_u - n_d - n_s}{3} = \frac{2(n_u - n_d) + (n_d - n_s)}{3} > \frac{n_d - n_s}{3} > 0,$$
   with equality $n_Q = (n_d - n_s)/3$ holding only in the isospin-symmetric limit $m_u = m_d$ ($n_u = n_d$). Consequently, the $\beta$-equilibrated charge-neutral Table I anchors of Komoltsev & Kurkela (2022) [4] differ from exact $\mu_Q = \mu_S = 0$ QCD by quark-mass-induced $\mu_e \ne 0$ effects (dominated by $m_s$, vanishing as $\mathcal{O}(m_s^2/\mu_B^2)$ at large $\mu_B$).

2. **Strict conformal bound $c_s^2 < 1/3$ at $\mathcal{O}(\alpha_s)$ with one-loop running.**
   From Kurkela, Romatschke, and Vuorinen (2010) [1, Sec. II.B & Sec. IV.B], for $N_c = N_f = 3$, $\beta_0 = (11 C_A - 2 N_f)/3 = 9$, $\beta_1 = \frac{17}{3}C_A^2 - C_F N_f - \frac{5}{3}C_A N_f = 32$. At one loop, with $\bar\Lambda = X \mu_q = X \mu_B / 3$ ($X > 0$ fixed) and $L = 2\ln(\bar\Lambda/\Lambda_{\overline{\mathrm{MS}}})$, $\alpha_s(\bar\Lambda)/\pi = 4/(\beta_0 L)$, so $\frac{d(\alpha_s/\pi)}{d\ln\mu_B} = -\frac{\beta_0}{2}(\alpha_s/\pi)^2$. Differentiating the NLO massless baryon density $n_B^{(1)}(\mu_B, X) = \frac{(\mu_B/3)^3}{\pi^2}\bigl(1 - 2\alpha_s/\pi\bigr)$ yields
   $$c_s^{-2}(\mu_B, X) = \frac{d\ln n_B^{(1)}}{d\ln\mu_B} = 3 + \frac{\beta_0(\alpha_s/\pi)^2}{1 - 2\alpha_s/\pi} > 3 \implies c_s^2(\mu_B, X) < \frac{1}{3}$$
   strictly for every $\mu_B$ satisfying $0 < \alpha_s/\pi < 1/2$ (i.e., $\bar\Lambda > \Lambda_{\overline{\mathrm{MS}}}\exp(4/\beta_0)$). Since $a \mapsto a^2/(1-2a)$ has derivative $(2a - 2a^2)/(1-2a)^2 > 0$ on $(0, 1/2)$ and $a(\mu_B) = \alpha_s/\pi$ is strictly decreasing in $\mu_B$, $c_s^2(\mu_B, X)$ increases strictly to $1/3$ from below as $\mu_B \to \infty$. (`verify.py` cross-checks this closed form against `Jet2` automatic differentiation to $< 10^{-100}$.)

3. **$\mathcal{O}(\alpha_s^2)$ massless $N_f = 3$ ($\mu_Q = \mu_S = 0$) breakdown thresholds (conditional on fixed point inputs).**
   All enclosures in this subsection are **conditional on fixed point inputs** rather than unconditional QCD bounds: specifically, two-loop running [1, Sec. II.B, Eq. (9) `\label{runningalpha}`] evaluated at the fixed central value $\Lambda_{\overline{\mathrm{MS}}} = 0.378\text{ GeV}$ (omitting the quoted $^{+0.034}_{-0.032}\text{ GeV}$ uncertainty in [1]; checked to give $\alpha_s(2.0\text{ GeV}) \in [0.299447, 0.299448]$, matching `0.2994` in [1]), the truncated 6-digit numerical constant `0.369165` multiplying $N_f$ in [1, Sec. IV.B, Eq. (59) `\label{masslessn2}`] (omitting any truncation interval), fixed $\hbar c = 197.3269804\text{ MeV}\cdot\text{fm}$, and $B = 0$. Integrating $p_{\mathrm{int}}^{(2)}(\mu_B, X) = \int_{\mu_0(X)}^{\mu_B} n_B^{(2)}(t, X)\,dt$ with `Jet2` certified composite midpoint quadrature yields:

   | Scale $X = 3\bar\Lambda/\mu_B$ | Zero-density threshold $\mu_0(X)$ [GeV] | $n_B^{(2)}(2.6\text{ GeV})$ [$\text{fm}^{-3}$] | $c_s^2(2.6\text{ GeV})$ | $p_{\mathrm{int}}^{(2)}(2.6\text{ GeV}, B=0)$ [$\text{MeV/fm}^3$] |
   |---:|---:|---:|---:|---:|
   | 1 | $[2.213658, 2.213659]$ | $[3.3105, 3.3106]$ | $[0.145517, 0.145518]$ | $[641.734, 641.735]$ |
   | 2 | $[1.238030, 1.238031]$ | $[5.9474, 5.9475]$ | $[0.294214, 0.294215]$ | $[3155.561, 3155.564]$ |
   | 4 | $[0.680893, 0.680894]$ | $[6.6457, 6.6458]$ | $[0.315986, 0.315987]$ | $[4042.713, 4042.717]$ |

   In particular, at $X = 1$, $\mu_0 > 2.21\text{ GeV}$ lies **above the entire $[1.0, 2.0]\text{ GeV}$ benchmark interval**, and even at the central scale $X = 2$, $n_B^{(2)}$ turns negative below $1.238\text{ GeV}$. All three $c_s^2(2.6\text{ GeV})$ values remain strictly below $1/3$, and `Jet2` certifies $n_B^{(2)\prime}(\mu_B) > 0$ across each $\mu_0(X)$ enclosure ball so the boundary strip contribution to $p_{\mathrm{int}}^{(2)}$ is strictly bounded above by $n_B^{(2)}(\mu_{0,\mathrm{hi}})(\mu_{0,\mathrm{hi}} - \mu_{0,\mathrm{lo}})$.

4. **Strict positivity of the $\mathrm{N}^3\mathrm{LO}$ soft HTL pressure contribution (conditional on quoted Table I uncertainty boxes).**
   From Gorda et al. (2021) [3, Eqs. (4)–(5) and Table I], with $d_A = N_c^2 - 1 = 8$, $m_E^2 = (2\alpha_s/\pi)\sum_f \mu_f^2$, and $t := \ln(m_E/\Lambda_h)$, the finite $\mathcal{O}(\alpha_s^3)$ soft HTL pressure term is
   $$\alpha_s^3 p_3^s = \frac{\alpha_s N_c d_A m_E^4}{(8\pi)^2}\bigl(p_0 - 2p_{-1}t + 2p_{-2}t^2\bigr) = \frac{\alpha_s N_c d_A m_E^4}{(8\pi)^2}\left[2p_{-2}\!\left(t - \frac{p_{-1}}{2p_{-2}}\right)^2 + \left(p_0 - \frac{p_{-1}^2}{2p_{-2}}\right)\right].$$
   *Prior observation credited to [3]:* Gorda et al. (2021) already noted that $\alpha_s^3 p_3^s$ is positive (*Results* discussion of Fig. 3: *"$\alpha_s^3 p_3^s$ is the first positive correction in the perturbative series"*) and gave $\Lambda_h^{\mathrm{PMS}}/m_E \approx 0.275$ (Fig. 3 caption). What is added here is the completing-the-square interval certification over the full quoted parameter boxes, establishing strict positivity for every $\Lambda_h > 0$ (not only at $\Lambda_h^{\mathrm{PMS}}$) **conditional on the quoted Table I inputs** $p_{-2} = 11/(6\pi) > 0$, $p_{-1} = 1.50731(19)$, and $p_0 = 2.2125(9)$ [3, Table I]:
   - PMS factorization ratio $\Lambda_h^{\mathrm{PMS}}/m_E = \exp(-p_{-1}/(2p_{-2})) \in [0.274824, 0.274914]$ (matching `~0.275` in [3, Fig. 3 caption]; $1\sigma$ box);
   - quadratic minimum $p_0 - p_{-1}^2/(2p_{-2}) \in [0.264478, 0.267260]$ across the $1\sigma$ uncertainty box and $[0.258914, 0.272824]$ across the $5\sigma$ box.

   Hence, conditional on those quoted Table I boxes, $\alpha_s^3 p_3^s > 0$ **strictly for every $\Lambda_h > 0$ and every $\alpha_s > 0$**. At $\mu_B = 2.6\text{ GeV}$ and $\Lambda_h = \Lambda_h^{\mathrm{PMS}}$ ($1\sigma$ box, additionally conditional on fixed $\Lambda_{\overline{\mathrm{MS}}} = 0.378\text{ GeV}$): $[700.434, 707.802]$ ($X=1$), $[93.220, 94.201]$ ($X=2$), and $[33.354, 33.706]\text{ MeV/fm}^3$ ($X=4$).

5. **Certified model-independent causal-stability envelope on $[1.0, 2.0]\text{ GeV}$.**
   The underlying bounds ($n_{\min}, n_{\max}, p_{\min}, p_{\max}, \mu_c, Q(\mu), Q_{\max}$, $c_{s,\mathrm{lim,min}}^2$, and the fixed-$n$ excluded areas) are due to Komoltsev & Kurkela (2022) [4]. Applying Theorem 1 to the 6 anchor pairs of [4, Table I] ($\beta$-equilibrated charge-neutral CET soft/stiff at $\mu_L = 966/978\text{ MeV}$, $n_L = 0.176\text{ fm}^{-3}$, $p_L = 2.163/3.542\text{ MeV/fm}^3$; partial $\mathrm{N}^3\mathrm{LO}$ pQCD at $\mu_H = 2600\text{ MeV}$ with $n_H = 6.14, 6.47, 6.87\text{ fm}^{-3}$ and $p_H = 2334, 3823, 4284\text{ MeV/fm}^3$ for $X = 1, 2, 4$; $n_s = 0.16\text{ fm}^{-3}$), and integrating the fixed-$n$ $(\epsilon, p)$ areas in exact closed form via the four elementary rational + logarithmic antiderivatives (`exact_fixed_n_area` in `verify.py`) yields certified outward-rounded enclosures (new certification of [4]'s Table I benchmarks):

   | Pair | $\mu_c$ [MeV] | $Q_{\max}$ [$\text{MeV/fm}^3$] | $n_{\max}(\mu_L)/n_s$ | $c_{s,\mathrm{lim,min}}^2$ | Excl. $2n_s$ | Excl. $3n_s$ | Excl. $5n_s$ | Excl. $10n_s$ |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | (soft, $X=1$) | $[2259.90, 2259.91]$ | $[11130.30, 11130.32]$ | $[4.8322, 4.8323]$ | $[0.3242, 0.3243]$ | $0.0000\%$ | $[11.2085, 11.2086]\%$ | $[62.7678, 62.7679]\%$ | $[93.1173, 93.1174]\%$ |
   | (soft, $X=2$) | $[1976.58, 1976.59]$ | $[9010.30, 9010.32]$ | $[7.9179, 7.9180]$ | $[0.2991, 0.2992]$ | $0.0000\%$ | $[30.8646, 30.8647]\%$ | $[74.3569, 74.3570]\%$ | $[93.2002, 93.2003]\%$ |
   | (soft, $X=4$) | $[1926.27, 1926.28]$ | $[9128.30, 9128.32]$ | $[8.8732, 8.8733]$ | $[0.3226, 0.3227]$ | $0.0000\%$ | $[35.0288, 35.0289]\%$ | $[76.4003, 76.4004]\%$ | $[93.5823, 93.5824]\%$ |
   | (stiff, $X=1$) | $[2258.81, 2258.82]$ | $[11130.95, 11130.96]$ | $[4.9090, 4.9091]$ | $[0.3190, 0.3191]$ | $0.0000\%$ | $[12.8622, 12.8623]\%$ | $[63.9688, 63.9689]\%$ | $[93.2943, 93.2944]\%$ |
   | (stiff, $X=2$) | $[1975.69, 1975.70]$ | $[9010.95, 9010.96]$ | $[8.0456, 8.0457]$ | $[0.2993, 0.2994]$ | $0.0000\%$ | $[32.9115, 32.9116]\%$ | $[75.3563, 75.3564]\%$ | $[93.4490, 93.4491]\%$ |
   | (stiff, $X=4$) | $[1925.46, 1925.47]$ | $[9128.95, 9128.96]$ | $[9.0167, 9.0168]$ | $[0.3229, 0.3230]$ | $0.0000\%$ | $[37.0839, 37.0840]\%$ | $[77.3523, 77.3524]\%$ | $[93.8389, 93.8390]\%$ |

   *Precision note relative to [4]:* In [4, Sec. III] (`arXiv:2111.05350v2` `\label{sec2}`), `[13%, 64%, 92.8%]` excluded at `[3, 5, 10]` $n_s$ refers to the **union of allowed $(\epsilon, p)$ areas over $X \in [1, 4]$**, **not** to `stiff, X=1` alone (which gives `[12.8622, 12.8623]%`, `[63.9688, 63.9689]%`, and `[93.2943, 93.2944]%`; notice at $10n_s$ every individual `stiff` anchor excludes $> 93.29\%$, whereas the union over distinct $X$ regions covers strictly more area and therefore excludes less than `stiff, X=1` alone). For `stiff, X=2`, [4, Sec. III and Fig. 1] reports ~68% remaining at $3n_s$, ~25% remaining / 75% excluded at $5n_s$, and ~6.5% remaining at $10n_s$ (matching `[32.9115, 32.9116]%`, `[75.3563, 75.3564]%`, and `[93.4490, 93.4491]%` excluded), along with $n_{\max}(\mu_L)/n_s \in [4.8, 9.0]$ and $c_{s,\mathrm{lim,min}}^2 \in [0.30, 0.32]$. Only [4, Abstract & Appendix A] write `65%` (for $X=1$ at $5n_s$ in Appendix A, *"at least 65%"* in the Abstract), a ~1-percentage-point rounding difference relative to Sec. III's `64%` (union over $X \in [1, 4]$) and the exact closed-form `[63.9688, 63.9689]%` (`stiff, X=1`) and `[62.7678, 62.7679]%` (`soft, X=1`).

   Certified outward-rounded intervals across $\mu_B \in [1.0, 2.0]\text{ GeV}$ for `stiff` CET (units: $n_B$ in $\text{fm}^{-3}$, $p$ in $\text{MeV/fm}^3$):

   | $\mu_B$ [GeV] | `stiff, X=1` ($n_B$; $p$) | `stiff, X=2` ($n_B$; $p$) | `stiff, X=4` ($n_B$; $p$) |
   |---:|---|---|---|
   | 1.0 | $[0.1799, 0.8079]$; $[7.45, 21.02]$ | $[0.1799, 1.3249]$; $[7.45, 32.19]$ | $[0.1799, 1.4850]$; $[7.45, 35.64]$ |
   | 1.2 | $[0.2159, 1.0318]$; $[47.04, 197.71]$ | $[0.2159, 1.7035]$; $[47.04, 321.76]$ | $[0.2159, 1.9115]$; $[47.04, 360.17]$ |
   | 1.4 | $[0.2519, 1.3068]$; $[93.83, 406.52]$ | $[0.2519, 2.1754]$; $[93.83, 663.99]$ | $[0.2519, 2.4443]$; $[93.83, 743.70]$ |
   | 1.6 | $[0.2879, 1.6657]$; $[147.82, 647.45]$ | $[0.2879, 2.8002]$; $[147.82, 1058.87]$ | $[0.2879, 3.1514]$; $[147.82, 1186.24]$ |
   | 1.8 | $[0.3239, 2.1733]$; $[209.01, 920.51]$ | $[0.3239, 3.6962]$; $[209.01, 1506.39]$ | $[0.3239, 4.1677]$; $[209.01, 1687.78]$ |
   | 2.0 | $[0.3599, 2.9806]$; $[277.39, 1225.70]$ | $[0.5064, 4.9770]$; $[388.92, 2006.57]$ | $[0.8333, 5.2847]$; $[637.61, 2248.33]$ |

   For pure vacuum-anchored ($\mu_L = 0, n_L = 0, p_L = 0$, zero CET assumption) massless $N_f = 3$ ($\mu_Q = \mu_S = 0$) pQCD with $n_H = n_B^{(2)}(2.6\text{ GeV})$ and $p_H = p_{\mathrm{int}}^{(2)}(2.6\text{ GeV}, B=0)$ (**conditional on the fixed point inputs of Part 3**: $\Lambda_{\overline{\mathrm{MS}}} = 0.378\text{ GeV}$, truncated `0.369165`, $B = 0$), the bounds widen substantially. Because $\mu_L = n_L = 0$, Theorem 1 Part 3 shows that $Q(\mu) = \mu_H n_H - 2p_H = Q_{\max}$ is identically constant on $[\mu_c, 2.6\text{ GeV}]$, so $\mu_c$ below is the **smallest** (not unique) global maximizer of $Q(\mu)$:
   - $X = 2$: smallest maximizer $\mu_c \in [2000.25, 2000.26]\text{ MeV}$, constant plateau $Q(\mu) = Q_{\max} \in [9152.22, 9152.23]\text{ MeV/fm}^3$ on $[\mu_c, 2600\text{ MeV}]$, $p(1.0) \in [0.00, 466.80]$, $p(1.5) \in [0.00, 1050.30]$, $p(2.0) \in [0.00, 1867.20]\text{ MeV/fm}^3$;
   - $X = 4$: smallest maximizer $\mu_c \in [1896.50, 1896.51]\text{ MeV}$, constant plateau $Q(\mu) = Q_{\max} \in [9193.43, 9193.45]\text{ MeV/fm}^3$ on $[\mu_c, 2600\text{ MeV}]$, $p(1.0) \in [0.00, 598.04]$, $p(1.5) \in [0.00, 1345.58]$, $p(2.0) \in [515.37, 2392.15]\text{ MeV/fm}^3$. $\square$

---

## 3. Theorem 3 — Exact Analytical Theory of the Harvested `jobs/PC-1018` Synthetic ODE Model

The solver `solve.cpp` (with `id == 1018`) defines on $x = \ln\mu / \ln 3 \in [0, 1]$ (dimensionless $\mu \in [1, 3]$, $n(0) = 1$, $p(0) = 0$) with $w = 0.05 + 0.08z$ ($z = t + 0.5$ for task $t \in \{0, 1, 2, 3\}$) and i.i.d. $(u, v) \sim \mathrm{Unif}[0, 1)^2$:
$$c_s^2(x; u, v, w) = 0.12 + 0.3x + u \exp\!\left(-\left(\frac{x - v}{w}\right)^2\right), \qquad \frac{d\ln n}{dx} = \frac{\ln 3}{c_s^2(x)} =: g(x), \qquad \frac{dp}{dx} = (\ln 3)\,3^x n(x).$$

### Statement & Proof

1. **Exact causality probability.** Since $c_s^2(x; u, v, w)$ is affine and strictly increasing in $u$ for every $x$, we have $\max_{x \in [0,1]} c_s^2(x; u, v, w) \le 1$ iff $u \le \min(1, M(v, w))$, where
   $$M(v, w) := \min_{x \in [0,1]} (0.88 - 0.3x)\exp\!\left(\left(\frac{x - v}{w}\right)^2\right).$$
   Differentiating $h(x) = (0.88 - 0.3x)e^{((x-v)/w)^2}$ gives $h'(x) = w^{-2}e^{((x-v)/w)^2}\bigl[2(0.88 - 0.3x)(x - v) - 0.3w^2\bigr]$, so interior critical points solve the quadratic $0.6x^2 - (1.76 + 0.6v)x + (1.76v + 0.3w^2) = 0$. Therefore $P_{\mathrm{causal}}(w) = \int_0^1 \min(1, M(v, w))\,dv$. Rigorous interval evaluation over $K = 2,048$ subintervals of $[0, 1]$ certifies:
   - task 0 ($z = 0.5, w = 0.09$): $P_{\mathrm{causal}} \in [0.729252, 0.730241]$;
   - task 1 ($z = 1.5, w = 0.17$): $P_{\mathrm{causal}} \in [0.728649, 0.729544]$;
   - task 2 ($z = 2.5, w = 0.25$): $P_{\mathrm{causal}} \in [0.727614, 0.728485]$;
   - task 3 ($z = 3.5, w = 0.33$): $P_{\mathrm{causal}} \in [0.726179, 0.727038]$.

2. **100% superconformal violation, sharp ceilings/floors, and exact `c = 1.0` clamp threshold.**
   - For all $u \ge 0$, $c_s^2(1) \ge 0.12 + 0.3 = 0.42 > 1/3$.
   - Since $c_s^2(x)$ is minimized pointwise at $u = 0$ where $c_s^2(x) = 0.12 + 0.3x$, we obtain the exact global upper bounds $n_1 \le \exp(\ln 3 \int_0^1 (0.12 + 0.3x)^{-1}\,dx) = 3.5^{\ln 3 / 0.3} \in [98.26513715, 98.26513716]$ and $\Delta p \le \ln 3 \int_0^1 3^x(1 + 2.5x)^{\ln 3 / 0.3}\,dx \in [75.81189690, 75.81191628]$ (certified via `Jet2` composite midpoint).
   - Every causal EoS ($c_s^2 \le 1$) satisfies $n_1 \ge 3$, $\Delta p \ge 4$, and $4 \le \Delta p \le \frac{4}{3}n_1$ (by Theorem 1 with $r = 1, \mu_L = n_L = 1, p_L = 0, \mu_H = 3$).
   - `solve.cpp` initializes `c = 1` before taking `min(c, y)`. At $u = 1$, $\min_{x \in [0,1]} c_s^2(x) > 1$ requires both $c_s^2(0) > 1 \iff v < w\sqrt{-\ln 0.88}$ and $c_s^2(1) > 1 \iff 1 - v < w\sqrt{-\ln 0.58}$, forcing $w > w_{\mathrm{crit}} := \bigl(\sqrt{-\ln 0.88} + \sqrt{-\ln 0.58}\bigr)^{-1} \in [0.91274664, 0.91274665]$ (i.e., $z > [10.784333, 10.784334]$). Conversely, for any $w > w_{\mathrm{crit}}$ and $u = 1$, choosing $v$ strictly inside $(1 - w\sqrt{-\ln 0.58},\; w\sqrt{-\ln 0.88})$ gives $\exp(-((x-v)/w)^2) \ge \min(e^{-(v/w)^2}, e^{-((1-v)/w)^2}) > 0.88$ for all $x \in [0, 1]$, hence $c_s^2(x) > 0.12 + 0.88 = 1$ everywhere on $[0, 1]$. Thus the clamp bug is silent on all four scanned tasks ($z \le 3.5$) and activates for $u = 1$ iff $w > w_{\mathrm{crit}}$.

3. **Certified midpoint quadrature error bounds ($N = 16,384$).**
   With $L = (\ln 3)/N$ and $x_j = (j + 0.5)/N$:
   - $\ln \hat{n}_{1,N} = \frac{1}{N}\sum_{j=0}^{N-1} g(x_j)$ is the pure composite midpoint rule on $[0, 1]$, so $|\ln \hat{n}_{1,N} - \ln n_1| \le \frac{\sup_{[0,1]} |g''|}{24 N^2}$.
   - At interior step $j$, $\ln \hat{n}_N(x_j) = \frac{1}{N}\sum_{k=0}^{j-1} g(x_k) + \frac{1}{2N}g(x_j)$ combines composite midpoint on $[0, j/N]$ with a right-endpoint rectangle on the final half-interval $[j/N, (j+0.5)/N]$, yielding the strict bound $|\ln \hat{n}_N(x_j) - \ln n(x_j)| \le \frac{\sup|g''|}{24 N^2} + \frac{\sup|g'|}{8 N^2}$ (still $\mathcal{O}(N^{-2})$).
   - Verified via `Jet2` and direct `N = 16,384` `arb` midpoint replay on extremal rows: `(task=0, row=57)` ($\sup|g'| \le 90.50$, $\sup|g''| \le 1953.12$, $\mathrm{err}_{n_1} \le 3.032\times 10^{-7}$, $\mathrm{err}_{\mathrm{step}} \le 3.454\times 10^{-7}$, $n_{1,\mathrm{ref}} \in [23.5239448, 23.5248580]$, $n_{1,16k} \in [23.5244195, 23.5244196]$ vs reported `23.524419547`); `(task=3, row=1594)` ($\sup|g'| \le 19.40$, $\sup|g''| \le 150.20$, $\mathrm{err}_{n_1} \le 2.34\times 10^{-8}$, $\mathrm{err}_{\mathrm{step}} \le 3.24\times 10^{-8}$, $n_{1,\mathrm{ref}} \in [4.5744647, 4.5744785]$, $n_{1,16k} \in [4.5744725, 4.5744726]$ vs reported `4.5744725121`).
   - By contrast, sampling `min`/`max` only at cell midpoints $x_j$ misses endpoints $x = 0, 1$ by $1/(2N)$, creating an $\mathcal{O}(1/N)$ endpoint bias roughly $10^3\times$ larger than the $\mathcal{O}(1/N^2)$ quadrature error. $\square$

---

## 4. Theorem 4 — Lossless Audit of `jobs/PC-1018` (`solve.cpp` + 4 Deterministic Shards, 8,192 Rows)

All four original shards from `jobs/PC-1018` are preserved losslessly as deterministic gzip-9 (`mtime=0`) files (`solve.cpp`: `2,207 B`, SHA-256 `77ed524c54c6a5517a4bdb4c3bb4e0913df9c607fa550957b9c2449c584a1c43`; shards total `715,765 B` raw $\to$ `314,128 B` gz):

| Task | Raw Bytes | Raw SHA-256 | Gz Bytes | Gz SHA-256 | Causal / 2048 | Acausal / 2048 | Expected Causal (se $\le$) | $z$-score |
|---:|---:|---|---:|---|---:|---:|---|---|
| 0 | 179,087 | `340e6ca0...71aed` | 74,162 | `6d554159...8a1df` | 1,515 | 533 | $[1493.50, 1495.54]$ ($\le 20.13$) | $[0.967, 1.071]$ |
| 1 | 178,879 | `874b7d53...7cb08` | 78,114 | `dfe579ad...826be` | 1,492 | 556 | $[1492.27, 1494.11]$ ($\le 20.14$) | $[-0.105, -0.013]$ |
| 2 | 178,855 | `3dba3d50...5051a` | 80,563 | `aef81a45...e31f` | 1,482 | 566 | $[1490.15, 1491.94]$ ($\le 20.16$) | $[-0.495, -0.404]$ |
| 3 | 178,944 | `239f6154...9567e` | 81,289 | `5d752f2a...0827d` | 1,506 | 542 | $[1487.21, 1488.98]$ ($\le 20.20$) | $[0.843, 0.933]$ |
| **Total** | **715,765** | — | **314,128** | — | **5,995** | **2,197** | $[5963.15, 5970.55]$ ($\le 40.31$) | $[0.606, 0.792]$ |

*(Full 64-hex SHA-256 digests appear verbatim in `verify.py` and `candidate.json`.)*

Exact even/odd `Fraction` medians and ranges (0-based row indexing):

| Subset | $n$ | $\Delta p$ (`out1`): min, exact median, max | $n_1$ (`out2`): min, exact median, max | med `out3` | med `out4` |
|---|---:|---|---|---:|---:|
| ALL | 8,192 | `4.8748629033`, `32.64882977950`, `75.801814501` | `4.5744725121`, `35.80816733900`, `98.242624042` | `0.12100789996` | `0.76964089669` |
| CAUSAL | 5,995 | `5.7322597575`, `34.27709514500`, `75.801814501` | `5.7931468827`, `39.57409161100`, `98.242624042` | `0.12174148476` | `0.64062792893` |
| ACAUSAL | 2,197 | `4.8748629033`, `27.93722715600`, `72.900261292` | `4.5744725121`, `27.03669223700`, `82.468188603` | `0.12022126397` | `1.13549729770` |

### Six-Defect Audit Catalog

1. **D1 — Causality violation (`2,197/8,192 = 26.8188%`):** `out4 > 1`, reaching `1.4127807379` (supremum `1.42`). Pooled causal count agrees with Theorem 3 ($z \in [0.606, 0.792]$).
2. **D2 — Conformal-bound violation (`8,192/8,192 = 100%`):** every row has `out4 > 1/3` (baseline floor `0.42` at $x = 1$).
3. **D3 — $\mathcal{O}(1/N)$ endpoint bias in `out3`/`out4`:** worst `|out3 - exact|` is $[0.0001112890, 0.0001112891]$ at `(task=0, row=1542)` (`rep=0.22283450343`, `exact=[0.2227232143, 0.2227232144]`); worst `|out4 - exact|` is $[0.0000091552, 0.0000091553]$ at `(task=1, row=1930)` (`rep=0.4199908448`, `exact=[0.4200000000, 0.4200000001]`, matching $0.3/(2N)$). Zero rows are misclassified as causal/acausal (closest certified causal margin to `1.0`: `(task=3, row=1494)`, `out4=0.99991231876`, `exact_max=[0.9999123220, 0.9999123221]`, `margin=[0.0000876779, 0.0000876780]`).
4. **D4 — Latent `c = 1.0` initialization clamp bug:** 0 hits in the 8,192 rows, proved silent for $z \le 3.5$ and active at $u = 1$ iff $w > w_{\mathrm{crit}} \in [0.91274664, 0.91274665]$ ($z > [10.784333, 10.784334]$).
5. **D5 — Acausal downward bias in pooled medians:** retaining acausal rows shifts the pooled median $\Delta p$ by $-4.7503\%$ (`causal/pooled = +4.9872%`) and $n_1$ by $-9.5161\%$ (`causal/pooled = +10.5169%`), and lowers the observed minimum $n_1$ from `5.7931468827` (causal) to `4.5744725121` (acausal).
6. **D6 — Total modeling gap vs `PC-001018`:** `solve.cpp` integrates a dimensionless Gaussian toy model with no QCD coupling, quark masses, physical $\mu_B$ units, pQCD anchor, $\mu_Q = \mu_S = 0$ vs $\beta$-equilibrium distinction, color superconductivity, continuum/thermodynamic limit, or nonanalyticity resolution (and `jobs/PC-1018/README.md` uses a shared generic template referencing five problem IDs).

All four shards pass `sh verify.sh` with 0 field mismatches, 0 misclassifications, 0 privacy hits, and `8/8` tamper tests rejected.

---

## 5. Primary-Source Bibliography (Verified via arXiv API, e-print `.tex`, and Crossref)

1. A. Kurkela, P. Romatschke, and A. Vuorinen, *Cold quark matter*, Phys. Rev. D **81**, 105021 (2010), DOI: `10.1103/PhysRevD.81.105021`, arXiv:0912.1856v2 (Sec. II.B Eq. (9) `\label{runningalpha}`, `\label{betafunc}`, $\Lambda_{\overline{\mathrm{MS}}} = 0.378^{+0.034}_{-0.032}\text{ GeV}$; Sec. III.D `\label{plasmonfinal}`; Sec. IV.B Eq. (59) `\label{masslessn2}` with truncated `0.369165`, Eq. (60) `\label{pressuredef}`, Eq. (61) `\label{epsilondef}`; Sec. V `\label{pcfc}`).
2. E. S. Fraga, A. Kurkela, and A. Vuorinen, *Interacting quark matter equation of state for compact stars*, Astrophys. J. **781**, L25 (2014), DOI: `10.1088/2041-8205/781/2/L25`, arXiv:1311.5154v2 (Eq. (1)).
3. T. Gorda, A. Kurkela, R. Paatelainen, S. Säppi, and A. Vuorinen, *Soft interactions in cold quark matter*, Phys. Rev. Lett. **127**, 162003 (2021), DOI: `10.1103/PhysRevLett.127.162003`, arXiv:2103.05658v2 (Eqs. (1)–(5), Table I, Fig. 3 caption giving $\Lambda_h^{\mathrm{PMS}}/m_E \approx 0.275$, and *Results* discussion of Fig. 3 noting $\alpha_s^3 p_3^s$ is the first positive correction).
4. O. Komoltsev and A. Kurkela, *How perturbative QCD constrains the equation of state at neutron-star densities*, Phys. Rev. Lett. **128**, 202701 (2022), DOI: `10.1103/PhysRevLett.128.202701`, arXiv:2111.05350v2 (equation numbers follow the RevTeX `arXiv:2111.05350v2` `.tex`/PDF layout: Eqs. (1)–(14), Table I, Sec. III `[13%, 64%, 92.8%]` union over $X \in [1, 4]$, Appendix A Eqs. (A1)–(A2), Appendix B Eqs. (B1)–(B13); in `arXiv:2111.05350v2` HTML/LaTeXML sequential numbering: $\mu_c$ = `(9)`, $Q_{\max}$ = `(14)`, $n_c$ = `(15)`, $p_{\min}/p_{\max}$ = `(16)–(18)`, App. B = `(25)–(37)`).
5. Y. Bai and T.-K. Chen, *Approaching stable quark matter*, Eur. Phys. J. C **86**, 147 (2026), DOI: `10.1140/epjc/s10052-026-15340-9`, arXiv:2410.19678v3 (Eq. (3), Appendix C `\label{eq:P_SC}`, `\label{eq:gap}`, Appendix E `\label{sec:bound}`, Appendix F `\label{sec:EOS}`).
6. P. Achenbach et al., *The present and future of QCD*, Nucl. Phys. A **1047**, 122874 (2024), DOI: `10.1016/j.nuclphysa.2024.122874`, arXiv:2303.02579v1 (metadata verified via arXiv API and Crossref).
