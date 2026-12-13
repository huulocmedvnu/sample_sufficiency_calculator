"""
Between-replicate covariance Omega: estimation, and assembly of the inputs of the engine's replicate
term. This module contains no quota formula.

A replicate is a biological replicate: a separately transduced or transfected pool (a separately
treated culture in a chemical screen, or a plate on Tahoe). Its cells share an additive shift b with
mean zero and Cov(b) = Omega, independent between replicates. The centroid of the n cells of one
replicate therefore has covariance Omega + Sigma/n, where Sigma is the within-(condition x replicate)
covariance.

Method of moments. For a condition g with R_g >= 2 replicate-level estimates x_r whose sampling
covariance is Sigma * s_r, let SS_g = sum_r (x_r - xbar)(x_r - xbar)^T about their unweighted mean. Then

    Omega_raw = ( sum_g SS_g  -  Sigma * sum_g (R_g - 1)/R_g * sum_r s_gr ) / sum_g (R_g - 1)

is unbiased for Omega. The estimates and sampling factors depend on the control:
    * control pool shared across replicates, such as a per-line mean (large pool): x_r is the replicate
      centroid and s_r = 1/n_r. Omega is the covariance of the replicate shift.
    * within-replicate control (control cells from the same replicates as the treated cells: Tahoe's DMSO
      vehicle, an NTC pool): x_r is the treated minus the control centroid of the same replicate and
      s_r = 1/n_t,r + 1/n_c,r. The shift cancels and Omega is the between-replicate covariance of the
      effect. Use within_replicate_control_inputs for the engine inputs.

Omega_raw is a difference of two positive semi-definite matrices and is generally indefinite. It always
has negative eigenvalues when sum_g (R_g - 1) < d. Setting them to zero increases the trace, so the
returned matrix is the eigenvalue-clipped matrix rescaled to trace max(tr(Omega_raw), 0). A single Omega
is assumed for all conditions. If it varies, the estimate is an average weighted by R_g - 1.
tr_omega_boot_95 is a percentile bootstrap over conditions. It assumes independent conditions and
under-covers when conditions share replicates.
"""
import numpy as np


def effective_replicates(cells_per_replicate):
    """Effective number of replicates of a centroid computed over pooled cells, (sum n)^2 / sum n^2.
    It equals the number of replicates when the counts are equal."""
    n = np.asarray(cells_per_replicate, dtype=float)
    if not np.all(np.isfinite(n)) or np.any(n < 0) or not np.any(n > 0):
        raise ValueError("cell counts must be finite, non-negative and not all zero")
    return float(n.sum() ** 2 / (n * n).sum())


def _as_matrix(cov, d):
    cov = np.asarray(cov, dtype=float)
    M = np.diag(cov) if cov.ndim == 1 else cov
    if M.shape != (d, d):
        raise ValueError("Sigma must be length-d (diagonal) or d x d")
    return M


def _psd_with_trace(raw):
    """Set negative eigenvalues to zero, then rescale to trace max(tr(raw), 0)."""
    target = max(float(np.trace(raw)), 0.0)
    w, V = np.linalg.eigh((raw + raw.T) / 2.0)
    w = np.clip(w, 0.0, None)
    total = float(w.sum())
    if target <= 0.0 or total <= 0.0:
        return np.zeros_like(raw)
    return (V * (w * (target / total))) @ V.T


def replicate_moment_cov(estimates, sampling_factor, group_keys, Sigma, psd=True, n_boot=1000, seed=0):
    """The estimator of the module docstring. estimates (K, d) holds one vector per (condition, replicate),
    sampling_factor (K,) the s_k, and group_keys (K,) the condition of each. Conditions with one
    replicate are skipped.

    Returns (Omega, info) with info = tr_omega, tr_omega_raw (unbiased, can be negative),
    tr_omega_boot_95 (bootstrap over conditions, None if skipped), tr_sigma, equivalent_cells
    (tr_sigma / tr_omega), tr_scatter, tr_sampling, n_groups, dof. psd=False returns Omega_raw."""
    X = np.asarray(estimates, dtype=float)
    s = np.asarray(sampling_factor, dtype=float)
    g = np.asarray(group_keys)
    if X.ndim != 2 or len(s) != len(X) or len(g) != len(X):
        raise ValueError("estimates must be (K, d) with one sampling_factor and one group key per row")
    if not np.all(np.isfinite(X)) or not np.all(np.isfinite(s)) or np.any(s <= 0):
        raise ValueError("estimates must be finite and sampling_factor finite and > 0")
    d = X.shape[1]
    Sigma = _as_matrix(Sigma, d)
    tr_sigma = float(np.trace(Sigma))
    scatter = np.zeros((d, d))
    g_ss, g_c, g_dof = [], [], []
    for key in np.unique(g):
        idx = g == key
        R = int(idx.sum())
        if R < 2:
            continue
        C = X[idx] - X[idx].mean(0)
        scatter += C.T @ C
        g_ss.append(float((C * C).sum())); g_c.append((R - 1) / R * float(s[idx].sum())); g_dof.append(R - 1)
    if not g_dof:
        raise ValueError("no condition has two or more replicates: Omega cannot be estimated")
    g_ss = np.array(g_ss); g_c = np.array(g_c); g_dof = np.array(g_dof, dtype=float)
    dof = float(g_dof.sum()); samp = float(g_c.sum())
    raw = (scatter - samp * Sigma) / dof
    Omega = _psd_with_trace(raw) if psd else raw
    tr = float(np.trace(Omega))
    info = dict(tr_omega=tr, tr_omega_raw=float(np.trace(raw)), tr_omega_boot_95=None, tr_sigma=tr_sigma,
                equivalent_cells=(tr_sigma / tr) if tr > 0 else float("inf"),
                tr_scatter=float(g_ss.sum()) / dof, tr_sampling=samp * tr_sigma / dof,
                n_groups=len(g_dof), dof=int(dof))
    if n_boot and len(g_dof) >= 2:
        rng = np.random.default_rng(seed)
        pick = rng.integers(0, len(g_dof), size=(int(n_boot), len(g_dof)))
        boot = (g_ss[pick].sum(1) - tr_sigma * g_c[pick].sum(1)) / g_dof[pick].sum(1)
        info["tr_omega_boot_95"] = [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))]
    return Omega, info


def replicate_centroids(coords, condition_keys, replicate_keys, min_cells=2):
    """Per-(condition, replicate) centroids, counts, condition keys, replicate keys, and the pooled
    within-(condition x replicate) covariance Sigma, from per-cell coordinates."""
    coords = np.asarray(coords, dtype=float)
    cond = np.asarray(condition_keys); rep = np.asarray(replicate_keys)
    if len(cond) != len(coords) or len(rep) != len(coords):
        raise ValueError("one condition key and one replicate key per cell are required")
    d = coords.shape[1]
    _, cond_code = np.unique(cond, return_inverse=True)
    _, rep_code = np.unique(rep, return_inverse=True)
    group = cond_code.astype(np.int64) * (int(rep_code.max()) + 1) + rep_code
    cen, cnt, cg, rg = [], [], [], []
    resid = np.zeros((d, d)); dof = 0
    for p in np.unique(group):
        idx = np.flatnonzero(group == p)
        if idx.size < min_cells:
            continue
        Xp = coords[idx]; mu = Xp.mean(0)
        cen.append(mu); cnt.append(idx.size); cg.append(cond[idx[0]]); rg.append(rep[idx[0]])
        if idx.size > 1:
            C = Xp - mu
            resid += C.T @ C; dof += idx.size - 1
    if dof <= 0:
        raise ValueError("no (condition, replicate) group had >= 2 cells")
    return np.asarray(cen), np.asarray(cnt, dtype=float), np.asarray(cg), np.asarray(rg), resid / dof


def between_replicate_cov(coords, condition_keys, replicate_keys, Sigma=None, min_cells=2, psd=True,
                          n_boot=1000, seed=0):
    """Covariance of the replicate shift from per-cell embedding coordinates. `Sigma` defaults to the
    within-(condition x replicate) covariance of the same cells (returned in info["Sigma"])."""
    cen, cnt, cg, _, Sig_within = replicate_centroids(coords, condition_keys, replicate_keys, min_cells)
    Sig = Sig_within if Sigma is None else _as_matrix(Sigma, cen.shape[1])
    Omega, info = replicate_moment_cov(cen, 1.0 / cnt, cg, Sig, psd=psd, n_boot=n_boot, seed=seed)
    info["Sigma"] = Sig
    return Omega, info


def between_replicate_cov_moments(centroids, counts, condition_keys, Sigma, psd=True, n_boot=1000, seed=0):
    """Same statistic from streamed sufficient statistics: one centroid and one cell count per
    (condition, replicate)."""
    counts = np.asarray(counts, dtype=float)
    if not np.all(np.isfinite(counts)) or np.any(counts <= 0):
        raise ValueError("counts must be finite and > 0")
    return replicate_moment_cov(centroids, 1.0 / counts, condition_keys, Sigma, psd=psd, n_boot=n_boot, seed=seed)


def effect_by_replicate_cov(effects, n_t, n_c, condition_keys, Sigma, psd=True, n_boot=1000, seed=0):
    """Within-replicate control: between-replicate covariance of the effect. effects (K, d) is the treated minus
    the control centroid of the same replicate (the `effects` of within_replicate_control_inputs), and n_t, n_c
    (K,) are their cell counts."""
    n_t = np.asarray(n_t, dtype=float); n_c = np.asarray(n_c, dtype=float)
    if not (np.all(np.isfinite(n_t)) and np.all(np.isfinite(n_c))) or np.any(n_t <= 0) or np.any(n_c <= 0):
        raise ValueError("n_t and n_c must be finite and > 0")
    return replicate_moment_cov(effects, 1.0 / n_t + 1.0 / n_c, condition_keys, Sigma, psd=psd,
                                n_boot=n_boot, seed=seed)


def within_replicate_control_inputs(treated_centroids, treated_counts, control_centroids, control_counts):
    """Engine inputs for one condition with a within-replicate control, from its per-replicate centroids (R, d)
    and cell counts (R,). The replicate shift cancels in mu_t - mu_c only if both centroids weight
    replicate r by w_r = n_t,r / N_t, as pipelines/chemical.py does for Tahoe's vehicle:

        mu_t = sum w_r xbar_t,r     mu_c = sum w_r xbar_c,r     n_t = N_t     r_c = inf
        n_c = N_t^2 / sum (n_t,r^2 / n_c,r)                     r_t = N_t^2 / sum n_t,r^2

    Returns dict(mu_t, mu_c, n_t, n_c, r_t, r_c, effects, weights), with effects = xbar_t,r - xbar_c,r."""
    Xt = np.asarray(treated_centroids, dtype=float); Xc = np.asarray(control_centroids, dtype=float)
    nt = np.asarray(treated_counts, dtype=float); nc = np.asarray(control_counts, dtype=float)
    if Xt.ndim != 2 or Xt.shape != Xc.shape or nt.shape != (len(Xt),) or nc.shape != (len(Xt),):
        raise ValueError("centroids must be (R, d) for both arms with one count per replicate and arm")
    if not (np.all(np.isfinite(nt)) and np.all(np.isfinite(nc))) or np.any(nt <= 0) or np.any(nc <= 0):
        raise ValueError("every replicate listed must have treated and control cells")
    N = float(nt.sum())
    w = nt / N
    return dict(mu_t=w @ Xt, mu_c=w @ Xc, n_t=N, n_c=N * N / float((nt * nt / nc).sum()),
                r_t=N * N / float((nt * nt).sum()), r_c=float("inf"), effects=Xt - Xc, weights=w)
