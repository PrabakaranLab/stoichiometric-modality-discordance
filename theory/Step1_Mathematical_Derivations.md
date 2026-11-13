# Step 1: Mathematical Theory of Modality Sign-Inversion & Biphasic Dose Paradoxes

*Direct extension of Prabakaran, Gunawardena & Sontag, Biophysical Journal 106(12): 2720–2728 (2014).*

---

## 0. Baseline Anchor: Notation & Key Identity from Prabakaran et al. (2014)

Following Equations (1)–(9) of Prabakaran, Gunawardena & Sontag (2014), let $m = [\text{Mek}]$ denote inactive kinase, $m^* = [\text{Mekpp}]$ free active kinase, $e = [\text{Erk}]$ unphosphorylated substrate, $e^* = [\text{Erkp}]$ free phosphorylated substrate, $p = [\text{PTP}]$ free phosphatase, and $c_{m^*e} = [\text{Mekpp}:\text{Erk}]$, $c_{pe^*} = [\text{Erkp}:\text{PTP}]$ the intermediate Michaelis complexes:

$$
\begin{aligned}
\dot{m} &= -\alpha m + \beta m^* \\
\dot{m}^* &= \alpha m - \beta m^* - \gamma m^* e + (\delta + \xi) c_{m^*e} \\
\dot{e} &= -\gamma m^* e + \delta c_{m^*e} + \eta c_{pe^*} \\
\dot{c}_{m^*e} &= \gamma m^* e - (\delta + \xi) c_{m^*e} \\
\dot{e}^* &= \xi c_{m^*e} + \psi c_{pe^*} - \varphi p e^* \\
\dot{p} &= (\psi + \eta) c_{pe^*} - \varphi p e^* \\
\dot{c}_{pe^*} &= -(\psi + \eta) c_{pe^*} + \varphi p e^*
\end{aligned}
$$

with conserved moiety totals $m^*_T = m + m^* + c_{m^*e}$, $p_T = p + c_{pe^*}$, and $e_T = e + c_{m^*e} + e^* + c_{pe^*}$.

### The Denatured-Observable vs. Free-Activity Principle
Every denaturing high-throughput proteomic assay (tryptic LC-MS/MS phosphoproteomics such as AQUA and `decryptM`, Reverse Phase Protein Arrays [RPPA], and SDS-PAGE Western blotting) dissociates non-covalent complexes prior to quantification. Thus, experimenters measure **total phosphorylated kinase** $x$ and **total phosphorylated substrate** $y$:

$$x = m^* + c_{m^*e} = m^*_T - m, \qquad y = e^* + c_{pe^*}$$

At steady state ($\dot{m} = 0$), $m = (\beta/\alpha)m^*$, so $x = m^*_T - (\beta/\alpha)m^*$. For any perturbation holding total kinase $m^*_T$ fixed ($m^{*\prime}_T = 0$), differentiating immediately yields the foundational anti-correlation between **measured phospho-kinase** $x$ and **free catalytically available kinase** $m^*$:

$$\frac{dx}{d\theta} = -\frac{\beta}{\alpha}\frac{dm^*}{d\theta} \implies \operatorname{sign}(x') = -\operatorname{sign}(m^{*\prime})$$

---

## 1. Fundamental Substrate-Branch Sensitivity Lemma

Before introducing drug modalities, we isolate the exact steady-state response of a substrate phosphorylation-dephosphorylation cycle $(e, c_{m^*e}, e^*, p, c_{pe^*})$ driven by free active kinase $m^*$ at fixed $e_T$ and $p_T$.

**Lemma 1 (Monotone Substrate Load Function).** *For any fixed $e_T > 0, p_T > 0$ and arbitrary positive rate constants $(\gamma, \delta, \xi, \varphi, \psi, \eta)$, all steady-state species in the substrate cycle are smooth single-valued functions of $m^* > 0$. Defining $K_M = (\delta + \xi)/\gamma$ and $K_P = (\psi + \eta)/\varphi$, the complex concentration $c_{m^*e}(m^*)$ and total phosphorylated product $y(m^*)$ satisfy:*

$$\chi(m^*) \equiv \frac{\partial c_{m^*e}}{\partial m^*}\bigg|_{e_T, p_T} = \frac{e}{K_M + A(m^*)\,m^*} > 0, \qquad \frac{\partial y}{\partial m^*}\bigg|_{e_T, p_T} > 0$$

*where $A(m^*) = 1 + \frac{\xi}{\eta}\left(1 + \frac{K_P + e^*}{p}\right) > 1$. Moreover, $\lim_{m^* \to 0^+} \chi(m^*) = \frac{e_T}{K_M}$ and $\lim_{m^* \to \infty} \chi(m^*) = 0$.*

**Proof.** Differentiating $p + c_{pe^*} = p_T$ at fixed $p_T$ gives $p' = -c'_{pe^*}$. Differentiating $K_P c_{pe^*} = p e^*$ yields $(K_P + e^*) c'_{pe^*} = p e^{*\prime}$, so $e^{*\prime} = \frac{K_P + e^*}{p} c'_{pe^*}$ and $y' = e^{*\prime} + c'_{pe^*} = \left(1 + \frac{K_P + e^*}{p}\right) c'_{pe^*}$. Using steady-state flux balance $\xi c_{m^*e} = \eta c_{pe^*}$, we obtain $y' = \frac{\xi}{\eta}\left(1 + \frac{K_P + e^*}{p}\right) c'_{m^*e}$. Differentiating $e + c_{m^*e} + y = e_T$ at fixed $e_T$ gives $e' = -(c'_{m^*e} + y') = -A(m^*) c'_{m^*e}$ with $A(m^*) > 1$. Finally, differentiating $K_M c_{m^*e} = m^* e$ gives $K_M c'_{m^*e} = e\,m^{*\prime} + m^* e' = e\,m^{*\prime} - A(m^*) m^* c'_{m^*e}$, solving directly to $\chi(m^*) = c'_{m^*e}/m^{*\prime} = e / (K_M + A m^*) > 0$, whence $y'/m^{*\prime} > 0$. As $m^* \to 0^+$, $c_{m^*e}, y \to 0$ and $e \to e_T$, giving $\chi(0^+) = e_T / K_M$. $\square$

---

## 2. Theorem 1: Inhibitor Phosphatase-Shielding vs. Degrader Modality Paradox

Extend the baseline system by introducing a reversible kinase inhibitor $I$ binding active phosphorylated kinase $m^*$:

$$\text{Mekpp} + I \underset{k_{\text{off}}}{\overset{k_{\text{on}}}{\rightleftharpoons}} \text{Mekpp}:I \qquad \left(c_{m^*i} = \frac{i}{K_i} m^*, \;\; K_i = \frac{k_{\text{off}}}{k_{\text{on}}}\right)$$

where $c_{m^*i}$ is catalytically inactive toward substrate $E$ and undergoes dephosphorylation back to $m$ at rate $\beta_I \ge 0$ ($\dot{m} = -\alpha m + \beta m^* + \beta_I c_{m^*i}$). When $\beta_I < \beta$, inhibitor occupancy sterically or conformationally shields the phosphorylated activation loop from phosphatase (as observed crystallographically and biochemically for ATP-competitive AKT inhibitors such as ipatasertib/GSK690693 and Type I MEK/ERK/JAK inhibitors). Denatured proteomic assays measure total phosphorylated kinase $x = m^* + c_{m^*e} + c_{m^*i} = m^*_T - m$, and total added drug is $i_T = i + c_{m^*i}$.

**Theorem 1 (Occupancy-Shielding Sign Inversion & Biphasic `p-Kinase` Criterion).** *For all positive rate constants and conserved totals $(m^*_T, e_T, p_T)$:*

1. **Monotone Pathway Inhibition & Well-Posedness in Total Drug $i_T$:** *Total drug satisfies $\frac{di_T}{di} = 1 + \frac{(B + \chi)m^*}{K_i D} > 1$, where $B = 1 + \frac{\beta}{\alpha}$, $C = 1 + \frac{\beta_I}{\alpha}$, and $D = B + \chi(m^*) + C\frac{i}{K_i} > 0$. Both free active kinase and downstream phosphorylated substrate strictly decrease with drug concentration:*
   $$\frac{\partial m^*}{\partial i_T} < 0 \qquad \text{and} \qquad \frac{\partial y}{\partial i_T} < 0$$

2. **Exact Closed-Form Sensitivity of Measured Phospho-Kinase $x$:**
   $$\frac{\partial x}{\partial i} = \frac{m^*}{\alpha K_i D}\Big[\beta - \beta_I\big(1 + \chi(m^*)\big)\Big]$$

3. **Modality Sign-Inversion Corollary:**
   * *Under **complete phosphatase shielding** ($\beta_I = 0$), $\frac{\partial x}{\partial i_T} > 0$ globally for all parameters and doses while $\frac{\partial y}{\partial i_T} < 0$ (yielding an apparent inhibitory arrow $X \dashv Y$).*
   * *Under **allosteric activation-blocking inhibition** ($\Delta \alpha < 0$) or **targeted protein degradation / PROTAC / CRISPR** ($\Delta m^*_T < 0$), both $\Delta x < 0$ and $\Delta y < 0$ globally for all parameters (yielding an apparent activating arrow $X \to Y$).*

4. **Biphasic `p-Kinase` Dose–Response Regime ($0 < \beta_I < \beta$):** *Whenever basal kinase activity partially depletes free substrate such that $\chi(m^*(0)) < \frac{e_T}{K_M}$ and partial phosphatase shielding satisfies:*
   $$\frac{1}{1 + e_T / K_M} < \frac{\beta_I}{\beta} < \frac{1}{1 + \chi(m^*(0))}$$
   *measured phospho-kinase $x(i_T)$ is **strictly biphasic (bell-shaped)**: $\frac{\partial x}{\partial i_T}\big|_{i_T=0} > 0$ at low doses and $\frac{\partial x}{\partial i_T} < 0$ at high doses.*

**Proof.** Substituting $m = \frac{\beta}{\alpha}m^* + \frac{\beta_I}{\alpha}c_{m^*i}$ and $c_{m^*i} = \frac{i}{K_i}m^*$ into kinase conservation $m + m^* + c_{m^*e}(m^*) + c_{m^*i} = m^*_T$ yields:
$$\left(B + C\frac{i}{K_i}\right)m^* + c_{m^*e}(m^*) = m^*_T$$
Differentiating with respect to $i$ using Lemma 1 ($\frac{dc_{m^*e}}{dm^*} = \chi > 0$) gives $D\frac{dm^*}{di} = -\frac{C m^*}{K_i} < 0$, so $\frac{dm^*}{di} < 0$ and $\frac{dy}{di} < 0$. Next,
$$\frac{dc_{m^*i}}{di} = \frac{m^*}{K_i} + \frac{i}{K_i}\frac{dm^*}{di} = \frac{m^*}{K_i}\left(1 - \frac{C i / K_i}{D}\right) = \frac{(B + \chi)m^*}{K_i D} > 0$$
establishing $\frac{di_T}{di} = 1 + \frac{dc_{m^*i}}{di} > 1$. Differentiating $x = m^*_T - m = m^*_T - \frac{\beta}{\alpha}m^* - \frac{\beta_I}{\alpha}c_{m^*i}$ yields:
$$\frac{dx}{di} = -\frac{\beta}{\alpha}\left(-\frac{C m^*}{K_i D}\right) - \frac{\beta_I}{\alpha}\left(\frac{(B + \chi)m^*}{K_i D}\right) = \frac{m^*}{\alpha K_i D}\left[\beta\left(1 + \frac{\beta_I}{\alpha}\right) - \beta_I\left(1 + \frac{\beta}{\alpha} + \chi\right)\right] = \frac{m^*}{\alpha K_i D}\Big[\beta - \beta_I(1 + \chi)\Big]$$
Claims (3) and (4) follow immediately from Lemma 1 ($\chi \to e_T / K_M$ as $i \to \infty \implies m^* \to 0$) and direct differentiation of $(1 + \beta/\alpha)m^* + c_{m^*e}(m^*) = m^*_T$ with respect to $\alpha$ and $m^*_T$ at $i = 0$ (where $x = (1 + \chi_{\text{sec}})m^*$ increases strictly with $m^*$). $\square$

### Corollary 1b (Pharmacokinetic Washout Rebound Surge)
When a cell equilibrated with an occupancy-shielding inhibitor ($\beta_I < \frac{\beta}{1+\chi}$, so $x(0^-) > x_{\text{basal}}$) undergoes rapid drug clearance/washout ($k_{\text{off}} \gg \beta$), dissociation of $c_{m^*i} \to m^* + I$ converts the shielded hyper-phosphorylated pool $x(0^-)$ into catalytically active $m^*(t) > m^*_{\text{basal}}$ on timescale $k_{\text{off}}^{-1}$ prior to phosphatase relaxation on timescale $\beta^{-1}$, driving a transient **paradoxical downstream rebound overshoot** $\max_{t > 0} y(t) > y_{\text{basal}}$. Under PROTAC degradation ($x(0^-) < x_{\text{basal}}$), recovery requires de novo synthesis and approaches $y_{\text{basal}}$ without overshoot.

---

## 3. Theorem 2: Branched-Hub Modality Sign-Inversion (PROTAC/CRISPR vs. Small-Molecule Inhibition)

Consider a hub kinase $M$ ($m, m^*$) phosphorylating two substrates $E_1$ (primary target branch) and $E_2$ (collateral/parallel substrate branch) with independent phosphatases $P_1, P_2$ ($k = 1, 2$):

$$(1 + \beta/\alpha)m^* + \tilde{c}_1 + c_{m^*e_2} = m^*_T$$

where in Branch 1 we allow either:
* **Abundance Depletion (PROTAC / molecular glue / CRISPR / RNAi):** $\Delta e_{1,T} < 0$ (with $\tilde{c}_1 = c_{m^*e_1}$),
* **Catalytic Turnover Inhibition:** $\Delta \xi_1 < 0$ (slowing phosphorylation catalysis of $E_1$), or
* **Uncompetitive / Interfacial Ternary Trapping:** $\Delta i > 0$ forming dead-end complex $c_{m^*e_1 i} = \frac{i}{K_i} c_{m^*e_1}$ so $\tilde{c}_1 = \left(1 + \frac{i}{K_i}\right) c_{m^*e_1}$.

**Theorem 2 (Parameter-Free Collateral & Upstream Sign Inversion).** *For **all** positive rate constants and conserved totals, all three interventions strictly suppress the primary target output ($\Delta y_1 < 0$), yet abundance depletion ($\Delta e_{1,T} < 0$) and small-molecule catalytic/ternary inhibition ($\Delta \xi_1 < 0$ or $\Delta i > 0$) produce **strictly opposite signs** on both the collateral pathway output $y_2$ and the denatured upstream phospho-kinase readout $x$:*

| On-Target Perturbation of $E_1$ | Primary Output $\Delta y_1$ | Collateral Output $\Delta y_2$ | Denatured Upstream Kinase $\Delta x$ | Free Upstream Kinase $\Delta m^*$ |
| :--- | :---: | :---: | :---: | :---: |
| **PROTAC / CRISPR ($\Delta e_{1,T} < 0$)** | $-$ | **$+$ (Load Release)** | **$-$** | $+$ |
| **Catalytic Inhibition ($\Delta \xi_1 < 0$)** | $-$ | **$-$** | **$+$ (Shielding)** | $-$ |
| **Ternary Trap ($\Delta i > 0$)** | $-$ | **$-$** | **$+$ (Shielding)** | $-$ |

**Proof.** By Lemma 1 applied to Branch 2 (where $e_{2,T}, p_{2,T}$ are fixed), $\operatorname{sign}(y'_2) = \operatorname{sign}(m^{*\prime})$ and $\frac{dc_{m^*e_2}}{dm^*} = \chi_2(m^*) > 0$, while $x = m^*_T - \frac{\beta}{\alpha}m^*$ gives $\operatorname{sign}(x') = -\operatorname{sign}(m^{*\prime})$ and kinase conservation gives $\left(1 + \frac{\beta}{\alpha} + \chi_2\right)m^{*\prime} + \tilde{c}'_1 = 0$.

1. *Depletion ($\theta = e_{1,T}$):* Suppose $m^{*\prime} \ge 0$ wrt $e_{1,T}$. Then $c'_{m^*e_1} \le 0$. From Branch 1 steady state ($p'_{1,T} = 0$, $\xi_1 c_{m^*e_1} = \eta_1 c_{p_1 e_1^*}$), $c'_{m^*e_1} \le 0 \implies y'_1 \le 0$. From $K_{M1} c'_{m^*e_1} = m^{*\prime} e_1 + m^* e'_1$, $c'_{m^*e_1} \le 0$ and $m^{*\prime} \ge 0$ force $e'_1 \le 0$, whence $e'_{1,T} = e'_1 + c'_{m^*e_1} + y'_1 \le 0$, contradicting $e'_{1,T} = 1$. Thus $\frac{\partial m^*}{\partial e_{1,T}} < 0$ and $\frac{\partial c_{m^*e_1}}{\partial e_{1,T}} > 0 \implies \frac{\partial y_1}{\partial e_{1,T}} > 0$. Setting $\Delta e_{1,T} < 0$ yields $\Delta y_1 < 0, \Delta m^* > 0, \Delta y_2 > 0, \Delta x < 0$.

2. *Ternary Trap ($\theta = i$):* Suppose $m^{*\prime} \ge 0$ wrt $i$. Then $\tilde{c}'_1 \le 0$; since $\tilde{c}_1 = (1 + i/K_i)c_{m^*e_1}$ and $i' = 1$, $c'_{m^*e_1} < 0$ strictly, giving $y'_1 < 0$ and (via $K_{M1}c'_{m^*e_1} = m^{*\prime}e_1 + m^* e'_1$) $e'_1 < 0$, contradicting $e'_1 + \tilde{c}'_1 + y'_1 = 0$. Thus $m^{*\prime} < 0, y'_2 < 0, x' > 0$. Moreover, if $c'_{m^*e_1} \ge 0$, then $y'_1 \ge 0, \tilde{c}'_1 > 0$, and $m^{*\prime} < 0 \implies e'_1 > 0$, again contradicting $e'_1 + \tilde{c}'_1 + y'_1 = 0$; hence $y'_1 < 0$.

3. *Catalytic Slowing ($\theta = \xi_1$):* Differentiating wrt $\xi_1$: if $m^{*\prime} \le 0$, then $c'_{m^*e_1} \ge 0$, so $\eta_1 c'_{p_1 e_1^*} = c_{m^*e_1} + \xi_1 c'_{m^*e_1} > 0 \implies y'_1 > 0$, and $\gamma_1(m^{*\prime}e_1 + m^* e'_1) = c_{m^*e_1} + (\delta_1 + \xi_1)c'_{m^*e_1} > 0 \implies e'_1 > 0$, contradicting $e'_1 + c'_{m^*e_1} + y'_1 = 0$. Thus $\frac{\partial m^*}{\partial \xi_1} > 0$ and $c'_{m^*e_1} < 0$. Finally, if $y'_1 \le 0$, then $c_{m^*e_1} + \xi_1 c'_{m^*e_1} \le 0 \implies c'_{m^*e_1} \le -c_{m^*e_1}/\xi_1$, while $e'_1 = -(c'_{m^*e_1} + y'_1) > 0$ and $m^{*\prime} > 0$ imply $c_{m^*e_1} + (\delta_1 + \xi_1)c'_{m^*e_1} > 0 \implies c'_{m^*e_1} > -c_{m^*e_1}/(\delta_1 + \xi_1)$, impossible for $\delta_1 > 0$. Setting $\Delta \xi_1 < 0$ gives $\Delta y_1 < 0, \Delta m^* < 0, \Delta y_2 < 0, \Delta x > 0$. $\square$

> **Remark (Theorem 2b — Shared-Phosphatase Duality):** By reversing phosphorylation polarity (two phosphorylated substrates $E_1^*, E_2^*$ — e.g., `MEKpp` and `AKTp` — competing for a single saturable phosphatase `PP2A`), degrading $E_1$ ($\Delta e_{1,T} < 0$) liberates free `PP2A` and **reduces** collateral phosphorylation ($\Delta y_2 < 0$), whereas trapping `PP2A` on $E_1^*$ (or accumulating phosphatase-accessible $E_1^*$) sequesters `PP2A` and **paradoxically hyper-phosphorylates** $E_2^*$ ($\Delta y_2 > 0$).

---

## 4. Theorem 3: Breaking `Erk-T188V` Global Monotonicity — Biphasic Dose–Response Curves

In Prabakaran et al. (2014), mutating Thr188 to Valine (`Erk-T188V`) restricted `Erk` to a single phosphorylation site, guaranteeing that all first derivatives have constant sign globally ($m(\theta_2) - m(\theta_1) = \int_{\theta_1}^{\theta_2} m'(\theta)\,d\theta$, p. 2727). Restoring wild-type multisite chemistry or docking competition breaks global monotonicity and creates **bell-shaped (biphasic) drug dose–response curves**:

1. **Theorem 3A (Distributive Two-Site Intermediate Surge):** In wild-type distributive dual phosphorylation ($E \to E_p \to E_{pp}$) driven by kinase $m^*$ against phosphatase $p$, let $a_k = \frac{\xi_k m^*}{\eta_k K_{Mk}} \frac{K_{Pk}}{p}$. In the unsaturated-complex regime ($E_T \approx e + e_1 + e_2$), steady-state monophosphorylated substrate satisfies:
   $$e_1(m^*) = \frac{a_1 m^*\, e_T}{1 + a_1 m^* + a_1 a_2 (m^*)^2}$$
   Under kinase inhibition $m^*(i) = \frac{m^*_0}{1 + i/K_i}$, differentiating with respect to inhibitor concentration $i$ gives:
   $$\frac{de_1}{di}\bigg|_{i=0} > 0 \iff a_1 a_2 (m^*_0)^2 > 1$$
   Whenever baseline pathway drive places the cell in the doubly phosphorylated regime ($e_2(0) > e_0(0)$), inhibiting the upstream kinase produces a **strictly biphasic bell-shaped surge** in monophosphorylated $E_p$ peaking at $m^*(i_{\text{peak}}) = (a_1 a_2)^{-1/2}$.

2. **Theorem 3B (D-Site Docking Competition Paradoxical Downstream Activation — extending Ref. [37], Bardwell et al. 2003):** Suppose active kinase $m^*$ (`Mekpp`) both phosphorylates $E \to E^*$ (`Erk` $\to$ `Erkp`) and binds product $E^*$ non-productively via the conserved MAPK D-site docking groove ($c_{\text{dock}} = m^* e^* / K_d$), competing with downstream substrate $Z$ (`Elk-1`). In the linear-phosphatase / excess-kinase regime ($m^*_0 > \sqrt{K_M K_d \, v_P / (\xi e_T)}$), free active $e^*(m^*)$ satisfies:
   $$e^*(m^*) = \frac{e_T}{\frac{K_M v_P}{\xi K_P m^*} + 1 + \frac{m^*}{K_d}}$$
   Thus **inhibiting the upstream kinase $m^*$** with a D-site/active-cleft blocker causes **free active `Erkp` and downstream `p-Elk1` ($z^*$) to strictly INCREASE at low-to-intermediate inhibitor doses** ($\frac{dz^*}{di}\big|_{i=0} > 0$), peaking at $m^*(i_{\text{peak}}) = \sqrt{\frac{K_M K_d v_P}{\xi K_P}}$ before declining to $0$ as $i \to \infty$.

---

## 5. Theorem 4: General Arbitrary-Network Bipartite Gauge M-Matrix Theorem & Sharpness on Cycles

To elevate the motif results (Theorems 1–3) to covalent-modification networks of **arbitrary size and degree**, consider a general mass-action network comprising $K$ kinases $\mathcal{M} = \{M_1, \dots, M_K\}$, $Q$ phosphatases $\mathcal{P} = \{P_1, \dots, P_Q\}$, and $R$ substrate cycles $\mathcal{S} = \{E_1, \dots, E_R\}$. Each substrate $r \in \{1, \dots, R\}$ is phosphorylated by kinase $M_{j(r)}$ (rates $\gamma_r, \delta_r, \xi_r$; $K_{Mr} = (\delta_r + \xi_r)/\gamma_r$) and dephosphorylated by phosphatase $P_{q(r)}$ (rates $\varphi_r, \psi_r, \eta_r$; $K_{Pr} = (\psi_r + \eta_r)/\varphi_r$), with conserved moiety totals $m^*_{j,T}$, $p_{q,T}$, and $e_{r,T}$.

### 5.1 Stoichiometric Subspace Non-Equivalence (Arbitrary Topology)
Let $z \in \mathbb{R}^S_{>0}$ be the full species vector and $L \in \{0,1\}^{N \times S}$ ($N = K + Q + R$) the moiety conservation matrix satisfying $L z = T$.
* Any **catalytic rate perturbation** ($\partial z^* / \partial \xi_r$) or **reversible occupancy inhibitor perturbation** ( conserving protein totals $L z^* = T$) satisfies $L v_{\text{inhib}} = 0$, hence $v_{\text{inhib}} \in \ker(L)$.
* Any **PROTAC / molecular glue / CRISPR perturbation** depleting target moiety $a$ ($v_{\text{PROTAC}} = -\Delta T_a (\partial z^* / \partial T_a)$ with $\Delta T_a > 0$) satisfies $L v_{\text{PROTAC}} = -\Delta T_a \mathbf{e}_a \notin \ker(L)$.

Consequently, when scaled to achieve **identical suppression of any primary on-target readout** ($\Phi(v_{\text{PROTAC}}) = \Phi(v_{\text{inhib}}) = -1$), the modality discordance vector $\Delta_{\text{mod}} = v_{\text{PROTAC}} - v_{\text{inhib}}$ satisfies $\Phi(\Delta_{\text{mod}}) = 0$ yet $L \Delta_{\text{mod}} = -\Delta T_a \mathbf{e}_a \neq 0$, forcing $\|\Delta_{\text{mod}}\|_1 \ge \Delta T_a > 0$ on **every network of arbitrary topology**.

### 5.2 Exact Reduction & Bipartite Gauge M-Matrix Sign Law

**Theorem 4 (Universal Checkerboard Polarity Law on Enzyme-Sharing Trees & Cycle Sharpness).**

1. **Exact Algebraic Elimination of All $4R$ Substrate Species:** *At any positive steady state, steady-state flux balance $\xi_r c_{mr} = \eta_r c_{pr}$ together with $e_r = (K_{Mr}/m^*_{j(r)})c_{mr}$ and $e^*_r = (K_{Pr}/p_{q(r)})c_{pr}$ yields the exact closed-form rational complex concentrations:*
   $$c_{pr}\big(m^*_{j(r)}, p_{q(r)}\big) = \frac{e_{r,T}}{1 + \frac{\eta_r}{\xi_r} + \frac{K_{Mr}\eta_r}{\xi_r m^*_{j(r)}} + \frac{K_{Pr}}{p_{q(r)}}}, \qquad c_{mr} = \frac{\eta_r}{\xi_r} c_{pr}$$
   *Substituting into the $K + Q$ enzyme conservation laws $F_j(m^*, p) = (1 + \beta_j/\alpha_j)m^*_j + \sum_{r \in \mathcal{S}(M_j)} c_{mr} = m^*_{j,T}$ and $G_q(m^*, p) = (1 + \tilde{\beta}_q/\tilde{\alpha}_q)p_q + \sum_{r \in \mathcal{S}(P_q)} c_{pr} = p_{q,T}$ yields the $(K+Q)\times(K+Q)$ Jacobian:*
   $$J = \begin{pmatrix} D_M & B_{MP} \\ B_{PM} & D_P \end{pmatrix}, \qquad D_M, D_P > 0 \text{ diagonal}, \quad B_{MP}, B_{PM} \ge 0$$

2. **Bipartite Parity Gauge Transformation:** *With $S = \operatorname{diag}(+I_K, -I_Q)$ ($S^2 = I$), the gauge-transformed Jacobian*
   $$\tilde{J} = S J S = \begin{pmatrix} D_M & -B_{MP} \\ -B_{PM} & D_P \end{pmatrix}$$
   *is a **Z-matrix** (all off-diagonal entries $\le 0$), with $J^{-1} = S \tilde{J}^{-1} S$.*

3. **Unconditional M-Matrix Positivity on Arbitrary Connected Bipartite Trees:** *Whenever the bipartite kinase–phosphatase sharing graph $\mathcal{B} = (\mathcal{M} \cup \mathcal{P}, \mathcal{S})$ is a connected tree of arbitrary size $K + Q$, $\tilde{J}$ is an **irreducible nonsingular M-matrix** ($\tilde{J}^{-1} > 0$ strictly entrywise for **all** positive rate constants and moiety totals). Therefore $J^{-1} = S \tilde{J}^{-1} S$ obeys the parameter-free **Checkerboard Sign Law** for every pair of nodes $u, v \in \mathcal{M} \cup \mathcal{P}$ at arbitrary graph distance $d(u,v) \ge 0$:*
   $$\operatorname{sign}\!\big((J^{-1})_{uv}\big) = (-1)^{d(u,v)} = \begin{cases} +1 & \text{if } u, v \text{ share catalytic polarity } (u,v \in \mathcal{M} \text{ or } u,v \in \mathcal{P}), \\ -1 & \text{if } u, v \text{ have opposite polarity } (u \in \mathcal{M}, v \in \mathcal{P} \text{ or vice versa}). \end{cases}$$
   *In particular, depleting vs. catalytically/complex-trapping any substrate $E_1$ induces **strictly opposite-signed shifts at every node across the entire connected component**, alternating in sign with each kinase–phosphatase hop.*

4. **Sharpness on Bipartite Cycles:** *If $\mathcal{B}$ contains an even cycle $C_{2\ell}$ ($\ell \ge 2$, e.g. $M_1 - P_1 - M_2 - P_2 - M_1$) with unbalanced turnover ratios ($\prod_{\text{cycle}} \frac{\eta_r}{\xi_r} \neq 1$), $\tilde{J}^{-1}$ need not remain positive (sequestration feedback around the cycle can invert distant sensitivities or induce multistability).*

**Proof.** Statements (1) and (2) follow by direct substitution and $S^{-1} = S$. For (3), proceed by induction on $N = K + Q$. For $N = 2$ ($K = Q = 1$, a single edge $r$), eliminating $p_1$ via $\delta G_1 = 0$ replaces $c_{mr}(m^*_1, p_1)$ in $\delta F_1$ by Lemma 1's single-branch load $\chi_r(m^*_1) > 0$ (or a strictly smaller subtraction if $\tilde{\beta}_1 > 0$, leaving a strictly larger positive residual $> \chi_r > 0$), so the Schur complement pivot is $1 + \beta_1/\alpha_1 + \tilde{\chi}_r > 1 > 0$. For $N > 2$, choose any leaf of the tree $\mathcal{B}$: if leaf $P_q$ connects via unique substrate edge $r$ to parent $M_j$, eliminating $P_q$ adds $\tilde{\chi}_r > 0$ strictly to $(D_M)_{jj}$ without creating any new off-diagonal fill-in (and symmetrically if leaf $M_j$ connects to parent $P_q$, adding $\tilde{\chi}^*_r > 0$ to $(D_P)_{qq}$ by kinase–phosphatase duality). By induction, every leading/leaf-ordered Gaussian elimination pivot of the Z-matrix $\tilde{J}$ is strictly positive ($> 1$), which by standard M-matrix theory (Berman & Plemmons, *Nonnegative Matrices in the Mathematical Sciences*, Ch. 6) implies $\tilde{J}$ is a nonsingular M-matrix; irreducibility on a connected tree guarantees $\tilde{J}^{-1} > 0$ strictly entrywise, and $J^{-1} = S\tilde{J}^{-1}S$ yields $(-1)^{d(u,v)}$. Statement (4) is proved constructively on $K_{4,4}$ in `verify_theorems.py`. $\square$
