# Project H — Detailed Technical Guide (Additive Bachelier Model on WTI Crude Oil)

This guide is a readable reference for writing the project report. It walks through every point (`i`–`xii`) of `Project_H/Project_8.pdf`, explaining the underlying mathematics, the MATLAB implementation choices, the exact numerical results produced by `Project_H/main.m`, and the main economic/modeling takeaways to highlight in the report.

---

## 0. Context, Conventions & Codebase Map

* **Reference paper:** Baviera & Massaria (2026), *"The additive Bachelier model with an application to the oil option market in the Covid period"*, J. Comput. Appl. Math. 487:117741.
* **Market context:** On 20 April 2020, front-month WTI crude oil futures settled negative (-37.63 USD/bbl). On 22 April 2020, CME switched its option pricing model from Black (log-normal, strictly positive underlying) to Bachelier (normal, allowing negative prices).
* **Dataset (`Project_H/DATA_WTI.xlsx`):** Daily CME settlement prices of WTI crude oil call and put options from 7 January to 31 August 2020 (160,010 rows across 165 dates), covering expiries `JUN20` through `DEC22`. Neither futures prices nor discount factors nor implied volatilities are provided — all are extracted from option prices in Point iv.
* **Conventions:**
  * Default valuation date: **29 April 2020** (one week after the CME switch).
  * Year fractions: **ACT/365** from the valuation date.
  * Options are treated as **European**.
  * Default hyperparameter: $\alpha = 1/2$ (**Normal Inverse Gaussian / NIG** case); $\alpha = 0$ (**Variance Gamma / VG**) is studied in Point x.
  * Reference short rate: Effective Fed Funds Rate **EFFR $\approx 0.05\%$** (5 bps).

### Codebase Organization (`Project_H/`)
| Folder | Responsibility | Key Files |
| :--- | :--- | :--- |
| Root | Driver & path setup | `main.m`, `startup_project.m` |
| `bachelier/` | Classical Bachelier pricing, IV, Asian closed form | `bachelier_call.m`, `bachelier_norm_call.m`, `bachelier_implied_vol.m`, `bachelier_asian_call.m` |
| `additive_model/` | Characteristic function, strip, FFT & real-space pricing, ATM derivatives, IV, negative-price stats | `tempered_stable_psi.m`, `additive_char_func.m`, `additive_analyticity_strip.m`, `bachelier_lewis_fft.m`, `additive_call_realspace.m`, `additive_norm_call_fft.m`, `additive_atm_derivatives.m`, `additive_implied_vol.m`, `additive_neg_price_stats.m` |
| `data/` | Excel loader/cache & Cascade Steps 1–2 | `load_wti_data.m`, `extract_market_surface.m` |
| `calibration/` | Initial guesses (tails & ATM), Step 3 optimization, multi-date loop | `initial_guess_tails.m`, `initial_guess_atm.m`, `calibration_objective.m`, `calibrate_cascade.m`, `calibrate_multi_date.m` |
| `montecarlo/` | Fast MC (Azzone & Baviera 2023) & Asian MC with control variate | `interp_total_variance.m`, `lewis_cdf_fft.m`, `simulate_additive_paths.m`, `price_average_option_mc.m` |
| `benchmarks/` | Lévy Bachelier & slice-by-slice benchmarks | `calibrate_levy_bachelier.m`, `calibrate_slice_by_slice.m` |
| `plotting/` | One plotting function per project point | `plot_*.m` (10 files) |
| `utils/` | Helpers & CME calendar | `cme_business_days.m`, `save_project_figure.m`, `print_table_separator.m` |

---

## Point i — Model Formulation, Law Equivalence, Analyticity Strip & Additivity

### What you need to answer
1. Show that $f_t \stackrel{d}{=} \sigma_t\sqrt{t}\,z$ where $z = \eta(1 - G) - \sqrt{G}\,g$ (Lemma B.1).
2. Derive the analyticity strip $(-p^+, p^-)$ of $\phi^{(z)}(u)$.
3. State the conditions on $\sigma_t$ that make $f$ an additive process (Lemma A.1).
4. Explain why the additive Bachelier process is **neither a Lévy process** nor, in general, a **subordinated Brownian motion**.

### Mathematical summary
The futures price is $F_s = F_0 + f_s$, where $f_s$ has characteristic function (Eq. 4):
$$\ln \phi_s(u) = \psi\!\left(i u \eta \sigma_s \sqrt{s} + \tfrac{1}{2} u^2 \sigma_s^2 s;\; k, \alpha\right) + i u \eta \sigma_s \sqrt{s},$$
where $\psi(u; k, \alpha)$ is the Laplace exponent of a unit-mean tempered stable random variable $G$ with variance $k$:
$$\psi(u; k, \alpha) = \frac{1-\alpha}{\alpha k}\left[1 - \left(1 + \frac{u k}{1-\alpha}\right)^\alpha\right] \quad (\alpha \in (0,1)), \qquad \psi(u; k, 0) = -\frac{1}{k}\ln(1 + u k).$$
For $\alpha = 1/2$, $G \sim \mathrm{IG}(1, 1/k)$ and $\psi(u; k, 1/2) = \frac{1}{k}(1 - \sqrt{1 + 2uk})$. For $\alpha = 0$, $G \sim \mathrm{Gamma}(1/k, k)$.

1. **Proof of Lemma B.1 ($f_t \stackrel{d}{=} \sigma_t\sqrt{t}\,z$):**
   Let $g \sim \mathcal{N}(0,1)$ independent of $G$ and $z = \eta(1 - G) - \sqrt{G}\,g$. Conditioning on $G$:
   $$\phi^{(z)}(u) = \mathbb{E}\!\left[e^{iu\eta(1-G)}\,\mathbb{E}\!\left[e^{-iu\sqrt{G}\,g}\mid G\right]\right] = e^{iu\eta}\,\mathbb{E}\!\left[\exp\!\left(-G\left(iu\eta + \tfrac{1}{2}u^2\right)\right)\right] = \exp\!\left(\psi\!\left(iu\eta + \tfrac{1}{2}u^2;\,k,\alpha\right) + iu\eta\right).$$
   Evaluating $\phi^{(z)}$ at $u\,\sigma_t\sqrt{t}$ recovers $\phi_t(u)$ identically. Hence $f_t \stackrel{d}{=} \sigma_t\sqrt{t}\,z$. Moreover, $\mathbb{E}[z] = \eta(1-\mathbb{E}[G]) = 0$ (martingale) and $\mathrm{Var}(z) = \eta^2 \mathrm{Var}(G) + \mathbb{E}[G] = 1 + k\eta^2$, so $\mathrm{Var}(f_t) = \sigma_t^2 t (1 + k\eta^2)$.

2. **Analyticity strip $(-p^+, p^-)$ of $\phi^{(z)}(u)$:**
   For $u = \xi + i a$ ($\xi, a \in \mathbb{R}$), $\psi(\cdot; k, \alpha)$ has a branch point (or logarithmic singularity at $\alpha=0$) when $1 + \frac{k}{1-\alpha}(iu\eta + \frac{1}{2}u^2) = 0$. On the imaginary axis ($u = ia$), the argument is real:
   $$1 + \frac{k}{1-\alpha}\left(-a\eta - \frac{1}{2}a^2\right) > 0 \iff a^2 + 2\eta a - \frac{2(1-\alpha)}{k} < 0.$$
   Solving the quadratic gives $a \in (-p^+, p^-)$ with:
   $$p^\pm = \pm\eta + \sqrt{\eta^2 + \frac{2(1-\alpha)}{k}} > 0.$$
   By scaling ($f_t = \sigma_t\sqrt{t}\,z$), the strip of $\phi_t(u)$ is $(-p_t^+, p_t^-)$ with $p_t^\pm = p^\pm / (\sigma_t\sqrt{t})$.

3. **Additivity condition (Lemma A.1):**
   By Sato's theorem, an infinitely divisible family of marginals $\{\phi_t\}$ defines an additive process (independent, non-stationary increments) if and only if the Lévy triplet is non-decreasing in $t$ and continuous in probability. Because $k$ and $\eta$ are constant across $t$, the Lévy measure of $f_t$ is scaled purely by $\sigma_t\sqrt{t}$, which makes the process additive if and only if **$\sigma_t\sqrt{t}$ (equivalently total variance $\sigma_t^2 t$) is non-decreasing in $t$** (and continuous, with $\sigma_t\sqrt{t} \to 0$ as $t \to 0^+$).

4. **Why neither Lévy nor subordinated Brownian motion:**
   * **Not Lévy:** A Lévy process requires stationary increments, i.e., $\ln\phi_t(u) = t\ln\phi_1(u)$ linear in $t$. Here $\phi_t(u) = \phi^{(z)}(u\sigma_t\sqrt{t})$ has $t$-independent $(k, \eta)$ inside $\psi$, whereas a Lévy Bachelier process would require constant $\sigma_t = \hat\sigma$, $\eta_t = \hat\eta\sqrt{t}$, and $k_t = \hat k / t$ (see Eq. 23 and Point x). Even if $\sigma_t$ were constant, $f_t$ is self-similar of order $1/2$ rather than Lévy.
   * **Not (in general) a subordinated Brownian motion:** In a time-changed Brownian motion $W_{S_t} + \theta S_t$ with subordinator $S_t$, the variance of the subordinator scales linearly with $t$ (or as an independent-increment subordinator with $\mathrm{Var}(S_t)/\mathbb{E}[S_t]^2$ decreasing in $t$ for homogeneous subordinators). Here the normalized random time $G$ has *constant* variance $k$ across all $t$, so the marginal law is time-scaled in space ($\sigma_t\sqrt{t}\,z$) rather than by an additive time change $S_t$ of a single Brownian motion.

### MATLAB verification (`main.m`, `additive_char_func.m`, `additive_analyticity_strip.m`)
Test parameters: $\sigma_t = 15$, $t = 0.50$, $\eta = -0.50$, $k = 0.80$, $\alpha = 0.5$:
* Lemma B.1 check: $\max_u |\phi_t(u) - \phi^{(z)}(u\sigma_t\sqrt{t})| = 4.518 \times 10^{-16}$ (machine precision).
* Strip of $z$: $(-p^+, p^-) = (-0.724745,\; 1.724745)$; strip of $f_t$: $(-0.068330,\; 0.162611)$.
* Central finite-difference checks at $u=0$: $\mathbb{E}[f_t] = -2.864 \times 10^{-10}$ (exact $0$); $\mathrm{Var}(f_t) = 135.000011$ (exact $\sigma_t^2 t(1+k\eta^2) = 135.000000$).

---

## Point ii — Single-FFT Bachelier–Lewis Pricing & Validation

### What you need to answer
1. Implement Eq. (8) with **one FFT** across all strikes simultaneously.
2. Explain how the **contour shift $a$** and **grids ($\Delta\xi, \Delta y, N$)** are chosen.
3. Validate against the **real-space formula (Eq. 9)** and the **classical Bachelier formula as $k \to 0^+$**, reporting accuracy and computational time.

### Mathematical & numerical design (`bachelier_lewis_fft.m`)
With $y = x / (\sigma_t\sqrt{t})$ where $x = K - F_0$, the call price is $C(x,t) = B_0 \sigma_t\sqrt{t}\,\mathbb{E}[(z - y)^+]$. Shifted to a contour $\mathrm{Im}(u) = a \in (-p^+, p^-) \setminus \{0\}$:
$$\mathbb{E}[(z - y)^+] = R_a(y) + \frac{e^{ya}}{2\pi}\int_{-\infty}^{\infty} \frac{\phi^{(z)}(\xi + ia)}{(i\xi - a)^2}\,e^{-i\xi y}\,d\xi, \qquad R_a(y) = \begin{cases} 0 & a \in (-p^+, 0), \\ -y & a \in (0, p^-). \end{cases}$$
* **Choice of contour shift $a$:** Pick the wider side of the strip $(-p^+, p^-)$ and place $a$ at half its distance to the branch cut (maximizing the minimum distance $d_{\text{sing}}$ to both the double pole at $0$ and the nearest branch cut), while capping $|a| \le \min(1,\, 6/y_{\max})$ so $e^{ya}$ never amplifies round-off error at extreme strikes.
* **Choice of grid ($N = 2^M$, $\Delta\xi$, $\Delta y$):**
  * Default $M = 13$ ($N = 8192$) for $\alpha = 1/2$, and $M = 14$ for $\alpha = 0$ (polynomial decay).
  * Discretization error scales as $O(e^{-2\pi d_{\text{sing}} / \Delta\xi})$, requiring $\Delta\xi \le 2\pi d_{\text{sing}}/36$. Spatial range $y_{\max} = \pi/\Delta\xi$ must cover all query strikes plus padding ($\Delta\xi \le \pi/(y_{\max,q}+6)$).
  * Frequency truncation requires $\xi_{\max} = (N/2)\Delta\xi \ge \xi_{\text{target}}$ where $|\phi^{(z)}(\xi+ia)| \sim e^{-c|\xi|^{2\alpha}}$ drops below machine precision.
  * Taking the geometric mean $\Delta\xi = \sqrt{\Delta\xi_{\text{lo}}\,\Delta\xi_{\text{hi}}}$ balances discretization and truncation errors, with Nyquist spacing $\Delta y = 2\pi/(N\Delta\xi)$.
  * One centered FFT computes the integral on the full $y$-grid; prices at arbitrary strikes are obtained via cubic spline interpolation restricted to a padded window around the query strikes (preventing far-tail round-off from entering the spline).
* **Real-space validation (`additive_call_realspace.m`):** Evaluates Eq. (9), $C(x,t) = B_0\sigma_t\sqrt{t}\,\mathbb{E}[c_b(y + \eta(G-1), \sqrt{G})]$, via MATLAB `integral()` using the log-substitution $G = e^v$ (which makes the integrand decay super-exponentially at both ends, achieving $\sim 10^{-13}$ accuracy).

### Verified results (`main.m`, Figure: `fig_ii_lewis_validation.png`)
Parameters: $\sigma_t = 14$, $t = 0.55$, $B_0 = 0.9996$, $\eta = -0.55$, $k = 0.90$, $\alpha = 0.5$, 121 strikes $x \in [-30, 30]$ USD:
* FFT grid: $N = 8192$, $a_{\text{norm}} = 0.8695$ (strip $[-0.6390, 1.7390]$), $a_x = 0.0837$, $\Delta\xi = 0.03850$, $\Delta y = 0.01992$.
* **Accuracy vs real-space (Eq. 9):** Max absolute error = **$4.704 \times 10^{-9}$ USD**, max relative error = **$8.225 \times 10^{-10}$**.
* **Timing (warm-up + average of 50 runs for both):**
  * 1 FFT (all 121 strikes): **1.048 ms**
  * Real-space quadrature (121 strikes): **7.957 ms**
  * **Speedup: 7.6×** (and scales even better during calibration because 1 FFT prices all 362 options across all 8 expiries simultaneously, whereas real-space scales linearly with option count).
* **Convergence to Bachelier as $k \to 0^+$:** Linear $O(k)$ convergence: max $|C_{\text{FFT}} - C_b|$ drops from $1.013\times 10^{-1}$ ($k=10^{-1}$) to $1.081\times 10^{-8}$ ($k=10^{-8}$), each taking ~1.1–3.6 ms.

---

## Point iii — Normal Implied Volatility & ATM Derivatives (Eq. 14)

### What you need to answer
1. Implement Bachelier implied volatility $\mathcal{I}_t(x) = \sigma_t I(y)$.
2. Compute $I_0, I_0', I_0''$ from Eq. (14) and verify against finite differences of implied volatility.
3. Explain which parameter controls **level**, **skew**, and **convexity**.

### Mathematical & numerical summary (`bachelier_implied_vol.m`, `additive_atm_derivatives.m`, `additive_implied_vol.m`)
* **Bachelier IV inversion:** Uses Jaeckel's / safeguarded Newton–Raphson on normalized Bachelier prices $c_b(y, \nu)$ to machine precision ($\sim 10^{-14}$).
* **Eq. (14) formulas (Proposition 2.8):**
  $$I_0 = \sqrt{2\pi}\,\mathbb{E}\!\left[c_b(\eta(G-1),\sqrt{G})\right], \qquad I_0' = -\sqrt{\frac{\pi}{2}}\,\mathbb{E}\!\left[\operatorname{erf}\!\left(\frac{\eta(1-G)}{\sqrt{2G}}\right)\right], \qquad I_0'' = \sqrt{2\pi}\,\mathbb{E}\!\left[\frac{1}{\sqrt{G}}\varphi\!\left(\frac{\eta(1-G)}{\sqrt{G}}\right)\right] - \frac{1}{I_0}.$$
  Evaluated via `integral()` after $G = e^v$, noting $(1-G)/\sqrt{G} = -2\sinh(v/2)$.

### Verified results (`main.m`, Figure: `fig_iii_smile_sensitivity.png`)
Parameters: $\eta = -0.55$, $k = 0.90$, $\alpha = 0.5$, central FD step $h = 10^{-4}$:
| Quantity | Eq. (14) Exact | FD (Real-Space) | $|\text{Diff RS}|$ | FD (FFT) | $|\text{Diff FFT}|$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $I_0$ | $+1.0225464975$ | $+1.0225464975$ | $0.000\times 10^{0}$ | $+1.0225464975$ | $6.439\times 10^{-15}$ |
| $I_0'$ | $+0.1773594731$ | $+0.1773594727$ | $3.253\times 10^{-10}$ | $+0.1773594675$ | $5.517\times 10^{-9}$ |
| $I_0''$ | $+0.1092992463$ | $+0.1092992807$ | $3.447\times 10^{-8}$ | $+0.1093357405$ | $3.649\times 10^{-5}$ |

*(Note why $|\text{Diff FFT}|$ for $I_0''$ is $3.6\times 10^{-5}$: dividing a $\sim 10^{-13}$ spline/FFT error by $h^2 = 10^{-8}$ amplifies round-off by $10^8$.)*

* **Parameter roles (visible in `fig_iii_smile_sensitivity.png`):**
  * **$\sigma_t$ controls the level** (scales both vertical height $\mathcal{I}_t(x) = \sigma_t I(x/(\sigma_t\sqrt{t}))$ and horizontal moneyness scale).
  * **$\eta$ controls the skew / asymmetry** ($\eta = 0$ gives a symmetric smile; $\eta < 0$ gives positive ATM slope $I_0' > 0$, i.e., higher right-wing / call skew; $\eta > 0$ reverses the skew).
  * **$k$ controls convexity (vol-of-vol / kurtosis)** ($k \to 0^+$ flattens the smile to the constant Bachelier line $I(y) \equiv 1$; larger $k$ deepens the curvature $I_0''$ and lifts both wings).

---

## Point iv — Cascade Calibration, Steps 1–2 (29 April 2020)

### What you need to answer
1. Extract synthetic forward $F_0$ and discount factor $B_0$ per expiry via linear regression of $C - P$ on $K$ (Azzone & Baviera 2021).
2. Compare option-implied rates $r_t = -\ln(B_0)/t$ with EFFR ($\approx 0.05\%$).
3. Explain what happens on **JUN20** (~2 weeks to expiry) and why it is excluded.
4. Compute $\sigma_t^{\text{ATM}}$, set $\sigma_t = \sigma_t^{\text{ATM}}/I_0$, and verify $\sigma_t^2 t$ is strictly increasing.

### Mathematical & numerical summary (`extract_market_surface.m`)
By European put–call parity, $G_i := C(K_i) - P(K_i) = B_0 F_0 - B_0 K_i$. Regressing $G_i$ on $K_i$ across matched call–put pairs yields $B_0 = -\text{slope}$ and $F_0 = \bar{G}/B_0 + \bar{K}$ ($R^2 = 1.0000$ on every expiry). Then OTM options (puts for $K < F_0$, calls for $K \ge F_0$) are inverted to Bachelier IVs, and $\sigma_t^{\text{ATM}}$ is linearly interpolated to $x = 0$ (or linearly extrapolated from the two nearest strikes when all OTM quotes lie on one side, e.g. `SEP21`).

### Verified results (`main.m`, Figure: `fig_iv_rates_and_atm.png`)
| Expiry | Option Expiry | $t$ [yr] | Pairs | $F_0$ [USD] | $B_0$ | $r_{\text{impl}}$ [%] | Spread vs EFFR [bps] | $\sigma_t^{\text{ATM}}$ | $(\sigma_t^{\text{ATM}})^2 t$ | OTM ($\|x\|\le 30$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **JUN20** (excl.) | 14-May-2020 | 0.0411 | 148 | 15.059 | 0.99988 | 0.2847 | **+23.5** | 37.166 | 56.77 | 82 |
| SEP20 | 17-Aug-2020 | 0.3014 | 98 | 24.500 | 0.99977 | 0.0752 | +2.5 | 20.689 | 129.00 | 98 |
| DEC20 | 17-Nov-2020 | 0.5534 | 110 | 27.950 | 0.99962 | 0.0680 | +1.8 | 17.982 | 178.95 | 107 |
| MAR21 | 17-Feb-2021 | 0.8055 | 11 | 30.038 | 0.99932 | 0.0850 | +3.5 | 16.488 | 218.99 | 26 |
| JUN21 | 17-May-2021 | 1.0493 | 17 | 31.441 | 0.99934 | 0.0625 | +1.2 | 15.295 | 245.48 | 43 |
| SEP21 | 17-Aug-2021 | 1.3014 | 2 | 32.480 | 0.99941 | 0.0452 | -0.5 | 14.150 | 260.57 | 6 |
| DEC21 | 16-Nov-2021 | 1.5507 | 21 | 33.541 | 0.99882 | 0.0760 | +2.6 | 13.296 | 274.13 | 45 |
| JUN22 | 17-May-2022 | 2.0493 | 3 | 35.252 | 0.99900 | 0.0488 | -0.1 | 12.468 | 318.55 | 9 |
| DEC22 | 16-Nov-2022 | 2.5507 | 7 | 36.710 | 0.99799 | 0.0787 | +2.9 | 11.942 | 363.75 | 28 |

* **Key observations to emphasize:**
  * **Contango curve:** $F_0$ rises steeply from 15.06 USD (JUN20) to 36.71 USD (DEC22) — classic Covid oil glut / storage-cost contango.
  * **JUN20 anomaly:** Implied rate is **0.285%** (+23.5 bps above EFFR), vs. an average of **0.067%** (+1.74 bps) across the other 8 expiries. This spike reflects extreme front-month stress/American early-exercise & funding friction right after the negative-oil event, amplified by dividing by tiny $t = 0.0411$ yr. Following the paper, `JUN20` is excluded, leaving **8 expiries**, **576 total OTM quotes**, and **362 OTM quotes with $|x| \le 30$ USD**.
  * **Monotonicity:** $(\sigma_t^{\text{ATM}})^2 t$ is strictly increasing (129.00 → 363.75 USD²). Since $\sigma_t = \sigma_t^{\text{ATM}}/I_0$ divides every maturity by the *same* positive constant $I_0$, $\sigma_t^2 t$ is automatically strictly increasing (satisfying Lemma A.1).

---

## Point v — Initial Guesses from Tails (Prop. 2.9) and ATM Expansion (Prop. 2.8)

### What you need to answer
1. Using Prop. 2.9, show $\hat{I}(\chi)^2 / |\chi| \to \beta^\pm = 1/(2 I_0 p^\pm)$ as $\chi \to \pm\infty$, and explain **why all expiries can be pooled on the same $\chi$-axis**.
2. Estimate $\beta^\pm$ by OLS of $\hat{I}^2$ on $|\chi|$ for $|\chi| \ge 1$ (all OTM quotes), both **with and without intercept**.
3. Invert $\beta^\pm \to (\eta, k)$: first neglecting $I_0$ ($I_0 = 1$), then **exact inversion via one 1D root search** (showing $p^+/p^-$ is independent of $I_0$).
4. Assess **whether the asymptotic regime is reached** within quoted strikes.
5. Repeat with the **ATM quadratic expansion** (Prop. 2.8) on $|\chi| \le 0.75$ and compare both initial guesses.

### Mathematical derivation (`initial_guess_tails.m`, `initial_guess_atm.m`)
* **Why pooling works:** Because $\mathcal{I}_t(x) = \sigma_t I(y)$ with $y = x/(\sigma_t\sqrt{t}) = I_0 \chi$ and $\sigma_t^{\text{ATM}} = \sigma_t I_0$, the normalized smile
  $$\hat{I}(\chi) := \frac{\mathcal{I}_t(x)}{\sigma_t^{\text{ATM}}} = \frac{I(I_0 \chi)}{I_0}$$
  is **strictly maturity-independent** (depends only on $\chi, \eta, k, \alpha$). Thus all expiries collapse onto one universal curve!
* **Tail asymptotics (Prop. 2.9):** For the standardized smile $I(y)$, $I(y)^2 / |y| \to 1/(2 p^\pm)$ as $y \to \pm\infty$. Substituting $y = I_0\chi$ and $\hat{I}(\chi) = I(I_0\chi)/I_0$:
  $$\frac{\hat{I}(\chi)^2}{|\chi|} = \frac{I(I_0\chi)^2}{I_0^2 |\chi|} = \frac{1}{I_0}\cdot\frac{I(y)^2}{|y|} \xrightarrow{\chi \to \pm\infty} \frac{1}{2 I_0 p^\pm} =: \beta^\pm.$$
* **Exact 1D inversion:** Define $\tilde{p}^\pm := 1/(2\beta^\pm) = I_0 p^\pm$. Notice immediately that $p^+/p^- = \tilde{p}^+/\tilde{p}^- = \beta^-/\beta^+$ is **independent of $I_0$**. Using $p^+ - p^- = 2\eta$ and $p^+ p^- = 2(1-\alpha)/k$, for any candidate scalar $s = I_0$:
  $$\eta(s) = \frac{\tilde{p}^+ - \tilde{p}^-}{2 s}, \qquad k(s) = \frac{2(1-\alpha)\,s^2}{\tilde{p}^+ \tilde{p}^-}.$$
  Setting $s = 1$ gives the approximate guess; solving the scalar equation $I_0(\eta(s), k(s)) - s = 0$ via `fzero` gives the exact inversion in 1D!
* **ATM expansion (Prop. 2.8):** Expanding $\hat{I}(\chi) = I(I_0\chi)/I_0$ around $\chi = 0$:
  $$\hat{I}(\chi) = 1 + I_0'\,\chi + \frac{1}{2}(I_0 I_0'')\,\chi^2 + o(\chi^2).$$
  Regressing $\hat{I}(\chi) - 1$ on $(\chi, \tfrac{1}{2}\chi^2)$ over $|\chi| \le 0.75$ estimates $(s_1, s_2) = (I_0',\, I_0 I_0'')$, which is inverted for $(\eta, k)$ via damped Levenberg–Marquardt.

### Verified results (`main.m`, Figure: `fig_v_initial_guesses.png`)
Pooled OTM wings ($|\chi| \ge 1$): **343 right-wing quotes** ($\max \chi = 14.57$) vs. only **39 left-wing quotes** ($\max |\chi| = 1.94$, because strikes are bounded below near 0–5 USD while $F_0 \approx 24\text{--}37$ USD!).

| Method | Estimated Slopes / Coeffs | Approx ($I_0=1$) $(\eta, k)$ | Exact $(\eta, k)$ | $I_0$ |
| :--- | :--- | :---: | :---: | :---: |
| **Tails w/ intercept** | $\beta^+ = 1.0344$ ($R^2 = 0.948$), $\beta^- = 0.2080$ ($R^2 = 0.106$) | $(-0.9603,\; 0.8605)$ | $(-0.8237,\; 1.1696)$ | 1.1658 |
| **Tails no intercept** | $\beta^+ = 0.9497$ ($R^2 = 0.939$), $\beta^- = 0.8233$ ($R^2 = -0.852$) | $(-0.0404,\; 3.1277)$ | $(-0.0475,\; 2.2614)$ | 0.8503 |
| **ATM expansion** ($n=148$, $\|\chi\|\le 0.75$) | $s_1 = +0.01680$, $s_2 = +0.13358$ ($R^2 = 0.286$) | — | **$(-0.0620,\; 0.6475)$** | 0.946 |

* **Key insight — Is the asymptotic regime reached?**
  * **Right wing ($\chi \ge 1$):** Yes — reaches $\chi = 14.57$, strongly linear ($R^2 \approx 0.95$).
  * **Left wing ($\chi \le -1$):** **No!** Only 39 quotes exist and $\max|\chi| = 1.94$, which is still in the pre-asymptotic transition zone (hence poor $R^2 = 0.106$ with intercept, and negative $R^2 = -0.852$ without intercept, causing wild sensitivity of $\beta^-$).
  * **Comparison:** Consequently, the **ATM expansion guess** $(-0.0620, 0.6475)$ is **far closer** to the true optimum $(-0.1294, 0.8756)$ than either tail guess (initial RMSE 0.1625 USD vs. 0.5995 / 0.2182 USD).

---

## Point vi — Cascade Calibration, Step 3 (Optimization & Diagnostics)

### What you need to answer
1. Minimize Eq. (20) on OTM options with $|x| \le 30$ USD from the initial guesses of Point v and a naive point.
2. Report initial RMSE, calibrated $(\eta^*, k^*)$, final RMSE, convergence spread, function evaluations, and computational time.
3. Plot the objective landscape in $(\eta, \ln k)$, RMSE per expiry, and model vs. market smiles; comment on calibration quality.

### Mathematical & numerical summary (`calibration_objective.m`, `calibrate_cascade.m`)
Step 3 minimizes the $L^2$ price distance across all 362 OTM quotes ($|x| \le 30$ USD):
$$d(\eta, k) = \sum_{i=1}^{362} \left[ O^{\text{mkt}}(x_i, t_i) - B_{0,i}\,\sigma_{t_i}^{\text{ATM}}\sqrt{t_i}\,\mathcal{O}(\chi_i;\, \eta, k) \right]^2.$$
Because $\mathcal{O}(\chi; \eta, k)$ is maturity-independent, **one single FFT** prices the entire 8-expiry surface at every optimizer iteration (`additive_norm_call_fft.m`). Optimization runs in unconstrained $\theta = (\eta, \ln k)$ using `lsqnonlin`.

### Verified results (`main.m`, Figures: `fig_vi_objective_landscape.png`, `fig_vi_rmse_per_expiry.png`, `fig_vi_model_vs_market_smiles.png`)
| Starting Point | $\eta_0$ | $k_0$ | RMSE Init [USD] | $\eta^*$ | $k^*$ | RMSE Final [USD] | Fevals | Time [s] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Tails (w/ int, exact) | -0.8237 | 1.1696 | 0.5995 | -0.12937 | 0.87555 | 0.12997 | 30 | 0.261 |
| Tails (no int, exact) | -0.0475 | 2.2614 | 0.2182 | -0.12937 | 0.87555 | 0.12997 | 18 | 0.068 |
| ATM expansion | -0.0620 | 0.6475 | 0.1625 | -0.12937 | 0.87555 | 0.12997 | 15 | 0.024 |
| Naive $(0, 1.0)$ | 0.0000 | 1.0000 | 0.1636 | -0.12937 | 0.87555 | 0.12997 | 15 | 0.028 |

* **Convergence spread across all 4 starts:**
  * $\max - \min$ of $\eta^*$: **$1.346 \times 10^{-7}$** (`[-0.12937310, -0.12937297]`)
  * $\max - \min$ of $k^*$: **$4.055 \times 10^{-7}$** (`[0.87555255, 0.87555295]`)
  * $\max - \min$ of RMSE: **$2.015 \times 10^{-14}$ USD**
* **Calibrated parameters:** $\eta^* = -0.129373$, $k^* = 0.875553$, $I_0^* = 0.927238$, surface RMSE = **0.12997 USD** (~13 cents across all 8 expiries using only **2 global smile parameters**!).
* **Per-expiry RMSE [USD]:** SEP20 0.151, DEC20 0.118, MAR21 0.056, JUN21 0.056, SEP21 0.051, DEC21 0.084, JUN22 0.148, DEC22 0.243.
* **Commentary:** The $(\eta, \ln k)$ objective landscape is smooth and unimodal (well-defined global valley), explaining why every starting point converges in 24–260 ms to the exact same global minimum. Middle maturities (MAR21–DEC21) fit within 5–8 cents; the largest errors occur at the two ends (`SEP20` and `DEC22`) because a single constant $(\eta, k)$ compromises slightly between slightly steeper short-end and flatter/more-skewed long-end smiles.

---

## Point vii — Fast Monte Carlo Simulation (Azzone & Baviera 2023)

### What you need to answer
1. Simulate $f$ on a discrete time grid using Lewis-FFT-S: increment CF $\phi_{t_{j+1}}(u)/\phi_{t_j}(u)$, single-FFT CDF, numerical spline inversion of $U \sim \text{Unif}(0,1)$.
2. Interpolate total variance $\sigma_s^2 s$ linearly between option expiries: **why must it be increasing?**
3. **Why can you not simulate the path by drawing $\sigma_{t_j}\sqrt{t_j}\,z_j$ independently at each date?**
4. Verify that DEC20 European OTM options ($|x| \le 30$) are repriced within 95% MC confidence intervals.

### Mathematical & numerical summary (`simulate_additive_paths.m`, `lewis_cdf_fft.m`, `interp_total_variance.m`)
* On each step $(t_{j-1}, t_j]$ with total variances $V_{j-1} < V_j$, the increment $\Delta f_j = f_{t_j} - f_{t_{j-1}}$ has CF $\phi_{t_{j-1}, t_j}(u) = \phi_{t_j}(u)/\phi_{t_{j-1}}(u)$, analytic on $(-p_{t_j}^+, p_{t_j}^-)$.
* Its CDF is computed in **one FFT** via the shifted Lewis CDF formula (Azzone & Baviera 2023, Eq. 2–3) with optimal contour shift $a$ and optimal step $h(N)$ (Prop. 2.2), then inverted with cubic splines on the monotone core (plus exponential tail extrapolation outside $[10^{-10}, 1-10^{-10}]$).
* **Why $\sigma_s^2 s$ must be increasing:** By Lemma A.1, additivity requires the Lévy measure of $f_t$ to be non-decreasing in $t$, which requires $V(s) = \sigma_s^2 s$ to be non-decreasing. If $V(t_{j+1}) < V(t_j)$, then $\phi_{t_{j+1}}/\phi_{t_j}$ is **not** a valid characteristic function (it would correspond to negative variance / negative Lévy measure and blow up as $|u|\to\infty$). Linear interpolation between strictly increasing expiry variances preserves strict monotonicity everywhere.
* **Why independent $\sigma_{t_j}\sqrt{t_j}\,z_j$ draws are wrong:** While each marginal $f_{t_j}$ has the same distribution as $\sigma_{t_j}\sqrt{t_j}\,z_j$, drawing them independently destroys the **joint / inter-temporal correlation** of the process: $\mathrm{Cov}(f_{t_i}, f_{t_j})$ would be $0$ instead of $\mathrm{Var}(f_{\min(t_i, t_j)})$, making paths wildly non-martingale and massively underpricing path-dependent options like Asian calls (which depend heavily on positive serial correlation of $f_{t_j}$!).

### Verified results (`main.m`, Figure: `fig_vii_mc_repricing_dec20.png`)
$N_{\text{sim}} = 200{,}000$ paths over 22 CME business days (19 Oct – 17 Nov 2020, ending at DEC20 option expiry $T = 0.5534$ yr):
* **Runtime:** **0.289 s total** (0.211 s for 22 FFT CDFs + 0.072 s for 4.4 million spline inversions!).
* **DEC20 European OTM repricing (107 options, $|x| \le 30$ USD):**
  * Inside 95% CI: **107 / 107 (100.0%)**
  * Max $|\text{MC} - \text{Exact}|$: **0.02451 USD** (max $|z\text{-score}| = 1.34$)
  * Sample $\mathbb{E}[f_T] = +0.0448$ (exact $0$), sample $\mathrm{Std}(f_T) = 14.5261$ (exact $14.5323$).

---

## Point viii — DEC20 Average Price Call & Time-Dependent Bachelier Closed Form

### What you need to answer
1. Price the DEC20 arithmetic average price call $B_0\,\mathbb{E}[(A - K)^+]$ over the 22 CME business days from 19 Oct 2020 to 17 Nov 2020 for $K = F_0 + \{-10, -5, 0, 5, 10\}$ USD using **European call as control variate**.
2. **Derive the closed-form formula** under the time-dependent ATM Bachelier model and compare prices.
3. Explain **which quantities are pinned down by vanilla options and which are not**.

### Closed-form derivation (`bachelier_asian_call.m`)
In the Bachelier model with time-dependent volatility, $F_s = F_0 + \int_0^s \sigma_{\text{inst}}(u)\,dW_u$ is a Gaussian martingale with independent increments and total variance $V_b(s) := \mathrm{Var}(F_s) = (\sigma_s^{\text{ATM}})^2 s$ (linearly interpolated between option expiries). Since any linear combination of jointly Gaussian variables is Gaussian, $A = \frac{1}{n}\sum_{j=1}^n F_{t_j}$ is normal with $\mathbb{E}[A] = F_0$ and:
$$\mathrm{Var}(A) = \frac{1}{n^2}\sum_{i=1}^n \sum_{j=1}^n \mathrm{Cov}(F_{t_i}, F_{t_j}) = \frac{1}{n^2}\sum_{i=1}^n \sum_{j=1}^n V_b(t_{\min(i,j)}) = \frac{1}{n^2}\sum_{j=1}^n \big(2(n - j) + 1\big)\,V_b(t_j).$$
Therefore, the exact price is simply a Bachelier call with standard deviation $\sigma_A = \sqrt{\mathrm{Var}(A)}$:
$$C_{\text{Asian}}^{\text{Bach}}(K) = B_0\,c_b(K - F_0,\; \sigma_A) = B_0\left[(F_0 - K)\,\Phi\!\left(\frac{F_0 - K}{\sigma_A}\right) + \sigma_A\,\varphi\!\left(\frac{F_0 - K}{\sigma_A}\right)\right].$$

### Control variate (`price_average_option_mc.m`)
With $Y = B_0(A - K)^+$ and $Z = B_0(F_T - K)^+$ (whose exact expectation $C_{\text{Euro}}^{\text{exact}}(K)$ is known from 1 FFT), the optimal control-variate estimator is $\hat{Y}_{\text{CV}} = \bar{Y} - \hat{c}(\bar{Z} - C_{\text{Euro}}^{\text{exact}})$ with $\hat{c} = \widehat{\mathrm{Cov}}(Y,Z)/\widehat{\mathrm{Var}}(Z)$, achieving **18×–31× variance reduction** (reducing standard errors from ~2 cents to ~0.3–0.4 cents!).

### Verified results (`main.m`, Figure: `fig_viii_asian_dec20.png`)
DEC20: $F_0 = 27.9497$ USD, $B_0 = 0.999624$, Bachelier $\mathrm{Std}(A) = 12.9619$ USD:
| Strike $K$ | $K - F_0$ | MC Crude | SE Crude | **MC-CV** | **SE CV** | **VRF** | **Bachelier** | **Add − Bach** |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 17.95 | -10 | 11.725 | 0.0258 | **11.692** | 0.0046 | 31.4× | 11.634 | +0.058 USD |
| 22.95 | -5 | 8.056 | 0.0231 | **8.031** | 0.0043 | 28.8× | 8.048 | -0.017 USD |
| 27.95 | 0 | 5.192 | 0.0199 | **5.174** | 0.0040 | 25.2× | 5.169 | +0.005 USD |
| 32.95 | +5 | 3.202 | 0.0166 | **3.192** | 0.0036 | 21.3× | 3.050 | **+0.142 USD** |
| 37.95 | +10 | 1.940 | 0.0134 | **1.935** | 0.0032 | 18.0× | 1.637 | **+0.298 USD** |

* **Economic interpretation of differences:** Near ATM ($K = F_0$), both models agree closely (+0.5 cents) because both match the ATM volatility term structure. On the OTM right wing ($K = F_0 + 10$), Additive Bachelier prices the Asian call **+30 cents higher** (~18% higher!) because of positive right-wing smile/skew ($\eta^* < 0$) and heavy tails ($k^* = 0.88$), which flat-smile Bachelier ignores.
* **What vanillas pin down vs. what they do not:**
  * **Pinned down:** The **marginal distributions** of $F_t$ at each quoted option expiry $T_i$ (and hence all European payoffs, ATM vols, smiles, and marginal variances at $T_i$).
  * **Not pinned down:** (1) The **interpolation of total variance** between option expiries (here assumed linear in $t$); (2) the **joint / multi-time distribution** (inter-temporal dependence structure across monitoring dates — e.g., independent increments in an additive process vs. stochastic volatility / local volatility models that match the exact same vanilla surface); and (3) for multi-contract products, the **correlation between different futures contracts** along the forward curve.

---

## Point ix [Facultative] — Negative Futures Probabilities & Zero-Strike Puts

### What you need to answer
Compute $P(F_T < 0)$ and the price of a $K = 0$ put for `JUN20`, `SEP20`, and `DEC20` under Additive Bachelier, Bachelier (ATM vol), and Black.

### Formulas (`additive_neg_price_stats.m`)
With $y_0 = -F_0/(\sigma_t\sqrt{t})$:
* **Additive Bachelier:** $P(F_T < 0) = P(z < y_0) = \mathbb{E}\!\left[\Phi\!\left(\frac{y_0 + \eta(G-1)}{\sqrt{G}}\right)\right]$, and $P_{\text{put}}(0) = B_0\sigma_t\sqrt{t}\,\mathbb{E}\!\left[c_b(-(y_0+\eta(G-1)), \sqrt{G})\right]$ (verified identical between real-space and FFT).
* **Bachelier (ATM vol):** $P(F_T < 0) = \Phi(-F_0/(\sigma_t^{\text{ATM}}\sqrt{t}))$, $P_{\text{put}}(0) = B_0\sigma_t^{\text{ATM}}\sqrt{t}\,c_b(F_0/(\sigma_t^{\text{ATM}}\sqrt{t}), 1)$.
* **Black model:** Strictly positive log-normal underlying $\implies P(F_T < 0) = 0$ and $P_{\text{put}}(0) = 0$ identically!

### Verified results (`main.m`, Figure: `fig_ix_negative_prices.png`)
| Expiry | $t$ [yr] | $F_0$ [USD] | $\sigma_t^{\text{ATM}}$ | $P_{\text{Add}}(F_T<0)$ | $P_{\text{Bach}}(F_T<0)$ | $P_{\text{Black}}$ | $\text{Put}_0$ Add | $\text{Put}_0$ Bach | $\text{Put}_0$ Black |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| JUN20 | 0.0411 | 15.059 | 37.166 | **2.98%** | 2.28% | 0% | **0.149 USD** | 0.064 USD | 0 USD |
| SEP20 | 0.3014 | 24.500 | 20.689 | **2.33%** | 1.55% | 0% | **0.178 USD** | 0.063 USD | 0 USD |
| DEC20 | 0.5534 | 27.950 | 17.982 | **2.59%** | 1.83% | 0% | **0.231 USD** | 0.089 USD | 0 USD |

* **Key insight:** Even with identical ATM volatility, Additive Bachelier assigns **1.3×–1.5× higher probability** of negative prices and **2.3×–2.8× higher value to a $K=0$ put** than Gaussian Bachelier, because its tempered-stable jumps produce much heavier left tails (higher expected shortfall conditional on $F_T < 0$). Black completely fails to price this tail risk.

---

## Point x [Facultative] — Benchmarks ($\alpha=0$, Lévy Bachelier, Slice-by-Slice) & $\alpha=0$ Increment Atom

### What you need to answer
1. Calibrate Additive Bachelier for $\alpha = 0$ (VG) and compare against global 3-parameter **Lévy Bachelier** (Eq. 23) and **slice-by-slice** calibration (one $(\eta_t, k_t)$ per expiry) for both $\alpha = 1/2$ and $\alpha = 0$.
2. For $\alpha = 0$, **show that $\phi_{t_{j+1}}(u)/\phi_{t_j}(u)$ does not vanish as $|u| \to \infty$**, and explain what this implies for the **increment distribution** and **Point vii simulation**.

### Verified benchmark table (`main.m`, Figures: `fig_x_benchmarks_rmse_atm.png`, `fig_x_slice_params.png`, `fig_x_benchmarks_smiles.png`, `fig_x_alpha0_cf_decay.png`)
| Model | Surface RMSE [USD] | $\eta$ or $\hat\eta$ | $k$ or $\hat k$ | $\hat\sigma$ | # Smile Params |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Additive Bachelier ($\alpha = 1/2$)** | **0.12997** | -0.1294 | 0.8756 | (term struct.) | 2 (+ 8 ATM vols) |
| Lévy Bachelier ($\alpha = 1/2$) | **0.73595** | -10.0 (bd) | 0.0042 | 12.514 | 3 total |
| Slice-by-Slice ($\alpha = 1/2$) | **0.05978** | per slice | per slice | (term struct.) | 16 (+ 8 ATM vols) |
| **Additive Bachelier ($\alpha = 0$)** | **0.13416** | -0.1422 | 0.6212 | (term struct.) | 2 (+ 8 ATM vols) |
| Lévy Bachelier ($\alpha = 0$) | **0.73587** | -10.0 (bd) | 0.0051 | 12.137 | 3 total |
| Slice-by-Slice ($\alpha = 0$) | **0.07109** | per slice | per slice | (term struct.) | 16 (+ 8 ATM vols) |

* **Key benchmark takeaways:**
  * **Lévy Bachelier fails drastically (RMSE 0.74 USD, ~5.7× worse):** Because a Lévy process forces nearly flat ATM volatility ($\hat\sigma I_0(\hat\eta\sqrt{t}, \hat k/t)$ cannot match the downward-sloping Covid ATM vol curve from 20.7 to 11.9 USD/$\sqrt{\text{yr}}$) and forces smile convexity to decay like $1/t$.
  * **Additive Bachelier achieves ~89% of the error reduction** between Lévy (0.74 USD) and an over-parameterized 16-parameter slice-by-slice fit (0.06 USD), while staying parsimonious (just 2 smile parameters) and guaranteeing a **dynamically consistent additive process** (whereas arbitrary slice-by-slice $(\eta_t, k_t)$ generally violates Sato's additivity conditions and cannot be simulated as a consistent process!).
  * **$\alpha = 1/2$ vs. $\alpha = 0$:** Very similar calibration fit (0.130 vs. 0.134 USD), with NIG slightly better — *but* dramatically different simulation behavior!

### Proof of the $\alpha = 0$ non-vanishing increment CF (and simulation consequence)
For $\alpha = 0$, $\psi(w; k, 0) = -\frac{1}{k}\ln(1 + wk)$, so with $V_j = \sigma_{t_j}^2 t_j$:
$$\phi_{t_j}(u) = e^{iu\eta\sqrt{V_j}}\left(1 + k\left(iu\eta\sqrt{V_j} + \tfrac{1}{2}u^2 V_j\right)\right)^{-1/k}.$$
Taking the ratio for $V_2 > V_1 > 0$ and letting $|u| \to \infty$, the $\frac{1}{2}k u^2 V_j$ terms dominate:
$$\left|\frac{\phi_{t_2}(u)}{\phi_{t_1}(u)}\right| = \left|\frac{1 + k(iu\eta\sqrt{V_1} + \tfrac{1}{2}u^2 V_1)}{1 + k(iu\eta\sqrt{V_2} + \tfrac{1}{2}u^2 V_2)}\right|^{1/k} \xrightarrow{|u|\to\infty} \left(\frac{V_1}{V_2}\right)^{1/k} > 0.$$
* **Numerical check (1-day step 19→20 Oct 2020):** At $u = 1000$, $|\phi_{t_2}(u)/\phi_{t_1}(u)| = \mathbf{0.994667}$, matching $(V_1/V_2)^{1/k} = \mathbf{0.994667}$ to 6 digits! By contrast, for $\alpha = 1/2$, $|\phi_{t_2}(1000)/\phi_{t_1}(1000)| = 2.356 \times 10^{-11}$ (exponential decay $\sim \exp(-b|u|)$).
* **Implication for the law of increments:** By the Riemann–Lebesgue lemma, any absolutely continuous distribution has a characteristic function vanishing at $\infty$. A non-zero limit $(V_1/V_2)^{1/k}$ means the increment $\Delta f$ has a **point mass (atom) of weight $(V_1/V_2)^{1/k}$** (over **99.5%** probability of a pure deterministic drift with zero jump on a 1-day step!).
* **Implication for Point vii (Lewis-FFT-S simulation):** Because the increment CDF has a **discontinuous jump** of size $(V_1/V_2)^{1/k}$ and the integrand does not decay exponentially (only as $O(|u|^{-1})$), Fourier truncation produces severe **Gibbs oscillations**, breaking smooth FFT-CDF inversion. This is a decisive practical advantage of $\alpha = 1/2$ (NIG) over $\alpha = 0$ (VG).

---

## Point xi [Facultative] — CME October 2020 Calendar-Month Average (Roll)

### What you need to answer
1. Prove that if all futures share the same driving process $f$, the roll from NOV20 to DEC20 **only shifts the strike**.
2. Price the October 2020 contract (front month NOV20 through 20 Oct, then DEC20 through 30 Oct; NOV20 forward linearly interpolated from SEP20 and DEC20).
3. Critically discuss whether the **common-process assumption is reasonable**.

### Proof (`main.m`)
Under a common driving process $f_s$, $F_s^{\text{NOV20}} = F_0^{\text{NOV20}} + f_s$ and $F_s^{\text{DEC20}} = F_0^{\text{DEC20}} + f_s$. With $n_1 = 14$ business days on NOV20 and $n_2 = 8$ on DEC20 ($n = 22$ total):
$$A_{\text{Oct}} = \frac{1}{n}\left[\sum_{j=1}^{n_1}(F_0^{\text{NOV20}} + f_{t_j}) + \sum_{j=n_1+1}^{n}(F_0^{\text{DEC20}} + f_{t_j})\right] = \bar{F}_0 + \frac{1}{n}\sum_{j=1}^n f_{t_j} = A_{\text{DEC20}} + \Delta_{\text{roll}},$$
where $\bar{F}_0 = \frac{n_1 F_0^{\text{NOV20}} + n_2 F_0^{\text{DEC20}}}{n}$ and $\Delta_{\text{roll}} = \frac{n_1}{n}(F_0^{\text{NOV20}} - F_0^{\text{DEC20}})$. Hence $(A_{\text{Oct}} - K)^+ = (A_{\text{DEC20}} - (K - \Delta_{\text{roll}}))^+$: **the roll merely shifts the strike by $-\Delta_{\text{roll}}$**.

### Verified results (`main.m`)
* Interpolated $F_0(\text{NOV20}) = \frac{1}{3}F_0(\text{SEP20}) + \frac{2}{3}F_0(\text{DEC20}) = 26.7998$ USD.
* Effective average forward $\bar{F}_0 = 27.2179$ USD, roll shift $\Delta_{\text{roll}} = -0.7318$ USD, $B_0(\text{Oct 30}) = 0.999653$.
* Identity check: $\max |(A_{\text{rolled}} - K) - (A_{\text{DEC20}} - (K - \Delta_{\text{roll}}))| = 5.684 \times 10^{-14}$.
* Prices for $K = \bar{F}_0 + \{-10, -5, 0, 5, 10\}$ USD (200k paths, MC-CV vs. Bachelier):
  * $K = 17.22$ (-10): **11.595** (±0.0043 SE, VRF 33.9×) vs. Bachelier 11.528 (+0.066)
  * $K = 22.22$ (-5): **7.905** (±0.0041 SE, VRF 31.0×) vs. Bachelier 7.916 (-0.011)
  * $K = 27.22$ (0): **5.036** (±0.0037 SE, VRF 26.9×) vs. Bachelier 5.026 (+0.010)
  * $K = 32.22$ (+5): **3.064** (±0.0034 SE, VRF 22.4×) vs. Bachelier 2.917 (+0.147)
  * $K = 37.22$ (+10): **1.830** (±0.0030 SE, VRF 18.4×) vs. Bachelier 1.532 (+0.298)
* **Is the common-process assumption reasonable?**
  * **Reasonable as a first-order approximation** for neighboring back-month contracts (NOV20 & DEC20 are only 1 delivery month apart, and parallel shifts dominate most daily curve moves).
  * **Limitation:** It assumes **perfect correlation (100%) and identical volatility** across delivery months, ignoring **Samuelson effect** (shorter-dated futures are more volatile) and **calendar-spread / storage-basis risk** — which was notoriously huge in spring 2020 when front-month Cushing storage filled up and spreads blew out!

---

## Point xii [Facultative] — Multi-Date Calibration & Stability (23 Apr – 31 Aug 2020)

### What you need to answer
Repeat the cascade calibration on every business date from 23 April to 31 August 2020 (the entire CME Bachelier period), plot $\eta$ and $k$, and measure 1-day stability $\Delta\text{RMSE}(t_0) = \text{RMSE}_{t_0}(\eta_{t_0-1}, k_{t_0-1}) - \text{RMSE}_{t_0}(\eta_{t_0}, k_{t_0})$ (Section 4.2 of the paper).

### Implementation & verified results (`calibrate_multi_date.m`, Figures: `fig_xii_rate_spreads.png`, `fig_xii_params_evolution.png`, `fig_xii_delta_rmse.png`)
* **91 business dates** calibrated in **3.10 s** total (using the paper's rule: exclude front expiry whenever $|r_{\text{impl}} - \text{EFFR}| > 20$ bps; warm-starting each day from the previous day's $(\eta, k)$).
* **Parameter evolution:**
  * $\eta$: mean $+0.0863$, std $0.1464$, range $[-0.2093,\; +0.3618]$ (starts negative in late April when upside rebound calls were bid, then smoothly transitions positive as WTI recovers toward 40 USD and normal downside put skew returns).
  * $k$: mean $0.8037$, std $0.2043$, range $[0.4227,\; 1.1908]$ (remains well-behaved and strictly positive throughout).
* **Calibration quality:** Mean daily optimal RMSE = **0.1267 USD** (max 0.2062 USD).
* **1-day stability $\Delta\text{RMSE}$:**
  * Mean = **0.00217 USD (0.22 cents)**
  * Median = **0.00080 USD (0.08 cents)**
  * 95th percentile = **0.00877 USD (0.88 cents)**
  * Max = **0.01884 USD (1.88 cents)**
* **Takeaway:** Reusing yesterday's $(\eta, k)$ degrades today's surface fit by less than a quarter of a cent on average (and under 2 cents even on the most volatile days, e.g., around contract rolls), confirming exceptional out-of-sample parameter stability of the cascade calibration.
