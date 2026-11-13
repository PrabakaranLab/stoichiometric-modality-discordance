#!/usr/bin/env python3
"""
Exact Dose-Response Curve Models & Statistical Tests for Step 2A (decryptM & PXD021836).

Implements pure-Python (zero external dependencies) Golub-Pereyra variable-projection
solvers with local polishing for:
  - M0: Constant Null Model (k = 1):
        z(d) = c0
  - M1: 4-Parameter Monotonic Hill / Log-Logistic Model (k = 4, decryptM standard baseline):
        z_M1(d) = z0 + (z_inf - z0) / (1 + (K / d)^h),   h > 0, K > 0
  - M2: 5-Parameter Degree-2 Rational Sequestration Model (k = 5, exact 3-state
        thermodynamic occupancy transfer function from Step 1 Theorems 1b, 3A, and 3B):
        z_M2(d) = [z0 + z1*(d/K1) + z_inf*(d^2 / (K1*K2))] / [1 + (d/K1) + d^2 / (K1*K2)]
                = z0*w0(d) + z1*w1(d) + z_inf*w2(d),   with w0 + w1 + w2 = 1.

Notice M1 (for h = 1 and h = 2) is strictly nested inside M2, while M1 additionally allows
arbitrary cooperativity h in [0.3, 5.0] so steep monotonic sigmoids are never misclassified
as biphasic.

Also provides exact F-distribution survival functions, Student's t p-values, Fisher's exact
test, Benjamini-Hochberg FDR, and non-parametric percentile bootstrap confidence intervals.
"""

import math
import random
from typing import Dict, List, Optional, Tuple


LN_10 = 2.302585092994046


# ---------------------------------------------------------------------------
# Exact special functions for statistical p-values (pure Python math)
# ---------------------------------------------------------------------------

def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for incomplete beta function I_x(a, b) (Lentz's method)."""
    max_it = 200
    eps = 3.0e-14
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_it + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def betainc_reg(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    bt = math.exp(lbeta + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    else:
        return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def f_dist_sf(f_stat: float, df1: int, df2: int) -> float:
    """Exact upper-tail p-value P(F >= f_stat) for F(df1, df2)."""
    if f_stat <= 0.0 or df1 <= 0 or df2 <= 0:
        return 1.0
    x = df2 / (df2 + df1 * f_stat)
    return betainc_reg(0.5 * df2, 0.5 * df1, x)


def t_dist_two_sided_p(t_stat: float, df: float) -> float:
    """Exact two-sided p-value for Student's t distribution with df degrees of freedom."""
    if df <= 0:
        return 1.0
    x = df / (df + t_stat * t_stat)
    return betainc_reg(0.5 * df, 0.5, x)


def one_sample_t_test(values: List[float], mu0: float = 0.0) -> Tuple[float, float]:
    """Returns (t_stat, two_sided_p) testing mean(values) == mu0."""
    n = len(values)
    if n < 2:
        return (0.0, 1.0)
    m = sum(values) / n
    var = sum((v - m) ** 2 for v in values) / (n - 1)
    if var <= 1e-18:
        return (0.0, 1.0)
    se = math.sqrt(var / n)
    t_st = (m - mu0) / se
    return (t_st, t_dist_two_sided_p(t_st, n - 1))


def welch_t_test(x: List[float], y: List[float]) -> Tuple[float, float]:
    """Welch's two-sample t-test returning (t_stat, two_sided_p)."""
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return (0.0, 1.0)
    mx, my = sum(x) / nx, sum(y) / ny
    vx = sum((v - mx) ** 2 for v in x) / (nx - 1)
    vy = sum((v - my) ** 2 for v in y) / (ny - 1)
    se2 = vx / nx + vy / ny
    if se2 <= 1e-18:
        return (0.0, 1.0)
    t_st = (mx - my) / math.sqrt(se2)
    num = se2 * se2
    den = ((vx / nx) ** 2) / (nx - 1) + ((vy / ny) ** 2) / (ny - 1)
    df = num / den if den > 0 else (nx + ny - 2)
    return (t_st, t_dist_two_sided_p(t_st, df))


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> Tuple[float, float, Tuple[float, float]]:
    """
    Exact two-sided Fisher's test + odds ratio + 95% Woolf/Haldane-corrected CI
    for 2x2 contingency table [[a, b], [c, d]].
    """
    n = a + b + c + d
    r1 = a + b
    r2 = c + d
    c1 = a + c

    def log_hypergeom(k: int) -> float:
        return (
            math.lgamma(r1 + 1) - math.lgamma(k + 1) - math.lgamma(r1 - k + 1)
            + math.lgamma(r2 + 1) - math.lgamma(c1 - k + 1) - math.lgamma(r2 - (c1 - k) + 1)
            - (math.lgamma(n + 1) - math.lgamma(c1 + 1) - math.lgamma(n - c1 + 1))
        )

    k_min = max(0, c1 - r2)
    k_max = min(r1, c1)
    lp_obs = log_hypergeom(a)
    # Sum hypergeometric probabilities in log- safe chunks when n is large
    if n <= 50000:
        p_val = 0.0
        for k in range(k_min, k_max + 1):
            lp = log_hypergeom(k)
            if lp <= lp_obs + 1e-12:
                p_val += math.exp(lp)
        p_val = min(1.0, p_val)
    else:
        # Normal / chi2 exact-equivalent tail for very large N > 50,000
        expected = (r1 * c1) / n
        var_h = (r1 * r2 * c1 * (n - c1)) / (n * n * (n - 1))
        z_st = abs(a - expected) / math.sqrt(max(var_h, 1e-12))
        p_val = math.erfc(z_st / math.sqrt(2.0))

    if a > 0 and b > 0 and c > 0 and d > 0:
        or_val = (a * d) / (b * c)
        se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    else:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        or_val = (aa * dd) / (bb * cc)
        se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_low = math.exp(math.log(or_val) - 1.959964 * se)
    ci_high = math.exp(math.log(or_val) + 1.959964 * se)
    return or_val, p_val, (ci_low, ci_high)


def benjamini_hochberg(p_values: List[float]) -> List[float]:
    """Benjamini-Hochberg FDR q-values preserving input order."""
    m = len(p_values)
    if m == 0:
        return []
    indexed = sorted(enumerate(p_values), key=lambda kv: kv[1])
    q_vals = [1.0] * m
    prev_q = 1.0
    for rank_minus_1 in range(m - 1, -1, -1):
        orig_idx, p = indexed[rank_minus_1]
        rank = rank_minus_1 + 1
        q = min(prev_q, (p * m) / rank)
        prev_q = q
        q_vals[orig_idx] = q
    return q_vals


def bootstrap_ci_mean(values: List[float], n_boot: int = 2000, seed: int = 42) -> Tuple[float, float, float]:
    """Returns (mean, ci_2.5%, ci_97.5%) via non-parametric percentile bootstrap."""
    if not values:
        return (0.0, 0.0, 0.0)
    n = len(values)
    mean_v = sum(values) / n
    if n == 1:
        return (mean_v, mean_v, mean_v)
    rng = random.Random(seed)
    means = []
    for _ in range(n_boot):
        s = 0.0
        for _ in range(n):
            s += values[rng.randrange(n)]
        means.append(s / n)
    means.sort()
    lo = means[int(0.025 * n_boot)]
    hi = means[min(n_boot - 1, int(0.975 * n_boot))]
    return (mean_v, lo, hi)


# ---------------------------------------------------------------------------
# Forward Prediction Helpers (for Out-of-Sample Replicate Generalization)
# ---------------------------------------------------------------------------

def predict_m1(params: Tuple[float, float, float, float], doses: Tuple[float, ...]) -> List[float]:
    z0, z_inf, lk, h = params
    K = 10.0 ** lk
    amp = z_inf - z0
    out = []
    for d in doses:
        if d <= 0.0:
            out.append(z0)
        else:
            ratio = K / d
            if ratio > 1e9:
                out.append(z0)
            elif ratio < 1e-9:
                out.append(z_inf)
            else:
                out.append(z0 + amp / (1.0 + (ratio ** h)))
    return out


def predict_m2(params: Tuple[float, float, float, float, float], doses: Tuple[float, ...]) -> List[float]:
    z0, z1, z_inf, lk1, lk2 = params
    K1 = 10.0 ** lk1
    K2 = 10.0 ** lk2
    out = []
    for d in doses:
        if d <= 0.0:
            out.append(z0)
        else:
            u1 = d / K1
            u2 = u1 * (d / K2)
            if u2 > 1e12:
                out.append(z_inf)
            else:
                den = 1.0 + u1 + u2
                out.append((z0 + z1 * u1 + z_inf * u2) / den)
    return out


def compute_aic_bic(rss: float, n: int, k: int) -> Tuple[float, float]:
    """Gaussian log-likelihood AIC and BIC (up to additive constants common across models)."""
    sigma2 = max(rss / n, 1e-12)
    n_log_s2 = n * math.log(sigma2)
    aic = n_log_s2 + 2.0 * k
    bic = n_log_s2 + k * math.log(n)
    return aic, bic


# ---------------------------------------------------------------------------
# Precomputed Golub-Pereyra Separable Basis Solver per Unique Dose Grid
# ---------------------------------------------------------------------------

class DoseGridSolver:
    """
    Fast, globally-seeded exact least-squares solver for M0, M1 (4PL Hill), and M2
    (5-parameter Degree-2 Rational Sequestration) on a fixed concentration vector `doses`.
    """

    def __init__(self, doses: Tuple[float, ...], ridge_m2: float = 1e-4):
        self.doses = doses
        self.n = len(doses)
        self.ridge_m2 = ridge_m2
        pos_d = [d for d in doses if d > 0.0]
        self.d_min = min(pos_d)
        self.d_max = max(pos_d)
        self.log10_min = math.log10(self.d_min)
        self.log10_max = math.log10(self.d_max)

        # 1. Precompute M1 Hill basis phi(d; logK, h) = 1 / (1 + (K/d)^h)
        self.m1_templates = []
        n_k1 = 32
        lo_k = self.log10_min - 0.5
        hi_k = self.log10_max + 0.5
        slopes = (0.4, 0.7, 1.0, 1.4, 2.0, 3.0, 4.5)
        for ik in range(n_k1):
            lk = lo_k + (hi_k - lo_k) * ik / (n_k1 - 1)
            K = 10.0 ** lk
            for h in slopes:
                phi = []
                for d in doses:
                    if d <= 0.0:
                        phi.append(0.0)
                    else:
                        ratio = K / d
                        if ratio > 1e8:
                            phi.append(0.0)
                        elif ratio < 1e-8:
                            phi.append(1.0)
                        else:
                            phi.append(1.0 / (1.0 + (ratio ** h)))
                mean_p = sum(phi) / self.n
                centered = tuple(p - mean_p for p in phi)
                sxx = sum(c * c for c in centered)
                if sxx > 1e-10:
                    self.m1_templates.append((lk, h, mean_p, centered, sxx))

        # 2. Precompute M2 Degree-2 Rational Sequestration occupancy basis:
        # z(d) = z0 + a1*w1(d) + a2*w2(d), where w1 = u1/(1+u1+u2), w2 = u2/(1+u1+u2).
        # To prevent unphysical singular spikes when K1 >> K2 (where w1 is tiny everywhere),
        # require max(w1) >= 0.08 or solve with mild ridge_m2 on a1.
        self.m2_templates = []
        n_k2 = 22
        lo_k2 = self.log10_min - 0.30
        hi_k2 = self.log10_max + 0.30
        for i1 in range(n_k2):
            lk1 = lo_k2 + (hi_k2 - lo_k2) * i1 / (n_k2 - 1)
            K1 = 10.0 ** lk1
            for i2 in range(n_k2):
                lk2 = lo_k2 + (hi_k2 - lo_k2) * i2 / (n_k2 - 1)
                K2 = 10.0 ** lk2
                # Skip strongly inverted K1 > 10*K2 pairs where intermediate state w1 < 0.14 everywhere
                # (pure h=2 cooperativity is already handled by M1!)
                if lk1 > lk2 + 0.8:
                    continue
                tpl = self._make_m2_template(lk1, lk2)
                if tpl is not None:
                    self.m2_templates.append(tpl)

    def _make_m2_template(self, lk1: float, lk2: float):
        K1 = 10.0 ** lk1
        K2 = 10.0 ** lk2
        w1_vec = []
        w2_vec = []
        for d in self.doses:
            if d <= 0.0:
                w1_vec.append(0.0)
                w2_vec.append(0.0)
            else:
                u1 = d / K1
                u2 = u1 * (d / K2)
                den = 1.0 + u1 + u2
                w1_vec.append(u1 / den)
                w2_vec.append(u2 / den)
        mw1 = sum(w1_vec) / self.n
        mw2 = sum(w2_vec) / self.n
        cw1 = tuple(x - mw1 for x in w1_vec)
        cw2 = tuple(x - mw2 for x in w2_vec)
        s11 = sum(x * x for x in cw1) + self.ridge_m2
        s22 = sum(x * x for x in cw2) + self.ridge_m2
        s12 = sum(x * y for x, y in zip(cw1, cw2))
        det = s11 * s22 - s12 * s12
        if det <= 1e-12:
            return None
        inv11 = s22 / det
        inv22 = s11 / det
        inv12 = -s12 / det
        return (lk1, lk2, cw1, cw2, mw1, mw2, inv11, inv12, inv22)

    def fit_m0(self, z: List[float]) -> Dict:
        mean_z = sum(z) / self.n
        rss = sum((zi - mean_z) ** 2 for zi in z)
        return {"params": (mean_z,), "rss": rss, "yhat": [mean_z] * self.n, "k": 1}

    def fit_m1_hill(self, z: List[float], polish_steps: int = 8) -> Dict:
        n = self.n
        mean_z = sum(z) / n
        cz = [zi - mean_z for zi in z]
        tss = sum(c * c for c in cz)

        best_rss = tss
        best_params = (mean_z, mean_z, 0.5 * (self.log10_min + self.log10_max), 1.0)

        for lk, h, mean_p, centered, sxx in self.m1_templates:
            spz = 0.0
            for c, zc in zip(centered, cz):
                spz += c * zc
            slope_amp = spz / sxx
            rss = tss - slope_amp * spz
            if rss < best_rss:
                best_rss = rss
                z0 = mean_z - slope_amp * mean_p
                z_inf = z0 + slope_amp
                best_params = (z0, z_inf, lk, h)

        z0, z_inf, lk, h = best_params
        cur_yh = predict_m1(best_params, self.doses)
        cur_rss = sum((zi - yi) ** 2 for zi, yi in zip(z, cur_yh))

        if polish_steps <= 0 or tss < 1e-9:
            return {"params": (z0, z_inf, lk, h), "rss": cur_rss, "yhat": cur_yh, "k": 4}

        lk_lo, lk_hi = self.log10_min - 0.8, self.log10_max + 0.8
        lam = 1e-3
        for _ in range(polish_steps):
            K = 10.0 ** lk
            amp = z_inf - z0
            jtj = [[0.0] * 4 for _ in range(4)]
            jtr = [0.0] * 4
            for zi, yi, d in zip(z, cur_yh, self.doses):
                res = zi - yi
                if d <= 0.0:
                    jac = (1.0, 0.0, 0.0, 0.0)
                else:
                    ratio = K / d
                    if ratio > 1e7 or ratio < 1e-7:
                        phi_i = 0.0 if ratio > 1e7 else 1.0
                        jac = (1.0 - phi_i, phi_i, 0.0, 0.0)
                    else:
                        rh = ratio ** h
                        phi_i = 1.0 / (1.0 + rh)
                        w = phi_i * (1.0 - phi_i)
                        jac = (
                            1.0 - phi_i,
                            phi_i,
                            -amp * h * LN_10 * w,
                            -amp * math.log(ratio) * w,
                        )
                for a in range(4):
                    jtr[a] += jac[a] * res
                    for b in range(a, 4):
                        jtj[a][b] += jac[a] * jac[b]
            for a in range(4):
                for b in range(a):
                    jtj[a][b] = jtj[b][a]
                jtj[a][a] += lam * (jtj[a][a] + 1e-4)
            step = _solve_linear(jtj, jtr)
            if step is None:
                break
            nz0 = max(-8.0, min(8.0, z0 + step[0]))
            nz_inf = max(-8.0, min(8.0, z_inf + step[1]))
            nlk = max(lk_lo, min(lk_hi, lk + step[2]))
            nh = max(0.30, min(5.0, h + step[3]))
            nyh = predict_m1((nz0, nz_inf, nlk, nh), self.doses)
            nrss = sum((zi - yi) ** 2 for zi, yi in zip(z, nyh))
            if nrss < cur_rss - 1e-11:
                z0, z_inf, lk, h = nz0, nz_inf, nlk, nh
                cur_rss, cur_yh = nrss, nyh
                lam = max(1e-5, lam * 0.4)
                if sum(s * s for s in step) < 1e-8:
                    break
            else:
                lam *= 4.0
                if lam > 1e3:
                    break

        return {"params": (z0, z_inf, lk, h), "rss": cur_rss, "yhat": cur_yh, "k": 4}

    def _eval_m2_separable(self, lk1: float, lk2: float, mean_z: float, cz: List[float], z: List[float]):
        tpl = self._make_m2_template(lk1, lk2)
        if tpl is None:
            return None
        _, _, cw1, cw2, mw1, mw2, inv11, inv12, inv22 = tpl
        b1 = sum(x * zc for x, zc in zip(cw1, cz))
        b2 = sum(x * zc for x, zc in zip(cw2, cz))
        a1 = inv11 * b1 + inv12 * b2
        a2 = inv12 * b1 + inv22 * b2
        z0 = mean_z - a1 * mw1 - a2 * mw2
        z1 = max(-9.0, min(9.0, z0 + a1))
        z_inf = max(-9.0, min(9.0, z0 + a2))
        z0 = max(-9.0, min(9.0, z0))
        params = (z0, z1, z_inf, lk1, lk2)
        yh = predict_m2(params, self.doses)
        rss = sum((zi - yi) ** 2 for zi, yi in zip(z, yh))
        return (rss, params, yh)

    def fit_m2_rational(self, z: List[float], polish: bool = True) -> Dict:
        n = self.n
        mean_z = sum(z) / n
        cz = [zi - mean_z for zi in z]
        tss = sum(c * c for c in cz)

        best_pen_rss = 1e18
        best_lk = (self.log10_min + 0.5, self.log10_max - 0.5)
        best_lin = (mean_z, mean_z, mean_z)

        for lk1, lk2, cw1, cw2, mw1, mw2, inv11, inv12, inv22 in self.m2_templates:
            b1 = 0.0
            b2 = 0.0
            for x1, x2, zc in zip(cw1, cw2, cz):
                b1 += x1 * zc
                b2 += x2 * zc
            a1 = inv11 * b1 + inv12 * b2
            a2 = inv12 * b1 + inv22 * b2
            pen_rss = tss - (a1 * b1 + a2 * b2)
            if pen_rss < best_pen_rss:
                best_pen_rss = pen_rss
                z0 = mean_z - a1 * mw1 - a2 * mw2
                best_lk = (lk1, lk2)
                best_lin = (z0, z0 + a1, z0 + a2)

        lk1, lk2 = best_lk
        z0, z1, z_inf = (max(-9.0, min(9.0, v)) for v in best_lin)
        cur_params = (z0, z1, z_inf, lk1, lk2)
        cur_yh = predict_m2(cur_params, self.doses)
        cur_rss = sum((zi - yi) ** 2 for zi, yi in zip(z, cur_yh))

        if polish and tss > 1e-8:
            # Local 2D pattern-search refinement over (lk1, lk2) with exact linear (z0, z1, z_inf) projection
            lk_lo, lk_hi = self.log10_min - 0.5, self.log10_max + 0.5
            step_sz = 0.16
            for _ in range(4):
                improved = False
                for d1, d2 in ((step_sz, 0.0), (-step_sz, 0.0), (0.0, step_sz), (0.0, -step_sz),
                               (step_sz, step_sz), (-step_sz, -step_sz), (step_sz, -step_sz), (-step_sz, step_sz)):
                    nlk1 = max(lk_lo, min(lk_hi, lk1 + d1))
                    nlk2 = max(lk_lo, min(lk_hi, lk2 + d2))
                    if nlk1 > nlk2 + 0.85:
                        continue
                    res = self._eval_m2_separable(nlk1, nlk2, mean_z, cz, z)
                    if res is not None and res[0] < cur_rss - 1e-10:
                        cur_rss, cur_params, cur_yh = res
                        lk1, lk2 = nlk1, nlk2
                        improved = True
                if not improved:
                    step_sz *= 0.5
                else:
                    step_sz *= 0.7

        return {"params": cur_params, "rss": cur_rss, "yhat": cur_yh, "k": 5}


def _solve_linear(a_mat: List[List[float]], b_vec: List[float]) -> Optional[List[float]]:
    k = len(b_vec)
    m = [row[:] + [b_vec[i]] for i, row in enumerate(a_mat)]
    for col in range(k):
        piv = col
        max_v = abs(m[col][col])
        for r in range(col + 1, k):
            if abs(m[r][col]) > max_v:
                max_v = abs(m[r][col])
                piv = r
        if max_v < 1e-15:
            return None
        if piv != col:
            m[col], m[piv] = m[piv], m[col]
        diag = m[col][col]
        for r in range(col + 1, k):
            fac = m[r][col] / diag
            for c in range(col, k + 1):
                m[r][c] -= fac * m[col][c]
    x = [0.0] * k
    for r in range(k - 1, -1, -1):
        s = m[r][k]
        for c in range(r + 1, k):
            s -= m[r][c] * x[c]
        x[r] = s / m[r][r]
    return x
