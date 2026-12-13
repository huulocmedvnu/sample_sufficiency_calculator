"""
Unified sufficiency engine — ONE computation for every dataset (chemical AND genetic).

This is the single source of truth that fixes audit findings #1-#9 (docs/AUDIT_DENOMINATORS.md):
the calculation used to be duplicated across a chemical branch and a genetic branch that drifted
apart (genetic bias-corrected, chemical did not; genetic used snr>1.5, chemical a baseless 1.25;
genetic used the real control pool size, chemical hardcoded an equal-arm factor of 2; genetic used
the full two-arm quota, chemical hardcoded the equal-arm constant). The genetic branch was the only
one that was right. This module makes all four datasets go through its logic.

NO if-dataset, NO if-modality, NO hardcoded arm factor. Everything follows from the REAL n_c that the
pipeline supplies:
    sigma2      = tr(Sigma)/d                                   (within-condition residual variance)
    m_raw       = ||mu_t - mu_c||
    tr(S)       = tr(Sigma) * (1/n_t + 1/n_c)                   real n_c, no hardcoded factor
    m2_corr     = max(0, m_raw^2 - tr(S))                       bias-correction, every dataset
    detectable  = m_raw / sqrt(tr(S)) > 1.5                     one snr threshold, every dataset
    n*_t        = 1 / ( m2_corr*theta^2 / tr(P.Sigma.P) - 1/n_c )   full two-arm quota;
                  n_c ~ n_t  -> ~equal-arm (factor 2);  n_c >> n_t -> ~large-pool (factor 1),
                  automatically, with no manual regime switch.
    m_min       = sqrt( tr(P.Sigma.P) / (n_c*theta^2) )         control-pool floor, every dataset
    regime      = OVER / UNDER / GHOST / POOL-LIMITED / NOT-DETECTABLE
                  over the FULL condition set (no cell-count filter), for every dataset.

P = I - u u^T with u = (mu_t - mu_c)/m_raw, so tr(P.Sigma.P) = tr(Sigma) - u^T Sigma u.

Replicates (optional Omega, r_t, r_c, see docs/THEORY_PRIMER.md 6c). Cells of one biological replicate (a
separately transduced or transfected pool, or a plate on Tahoe) share an additive shift with covariance
Omega, whose contribution to a centroid decreases with the number of replicates, not of cells. With
r_t / r_c effective replicates contributing to the treated / control centroid:
    tr(S)      += tr(Omega) * (1/r_t + 1/r_c)                   detection floor and bias-correction
    rep_perp    = tr(P.Omega.P) * (1/r_t + 1/r_c)               between-replicate perpendicular noise
    n*_t        = 1 / ( (m2_corr*theta^2 - rep_perp) / tr(P.Sigma.P) - 1/n_c )
    m_min^2    += rep_perp / theta^2
    m_rep       = sqrt(rep_perp) / theta                        replicate floor (m_corr <= m_rep: REPLICATE-LIMITED)
Without Omega these terms are zero and all outputs are bit-identical to the engine without them.
Within-replicate control (control cells from the same replicates as the treated cells: Tahoe's DMSO vehicle, an
NTC pool): the shift cancels when mu_c and n_c are computed with the treated cells' replicate weights
(replicate_cov.within_replicate_control_inputs). Omega is then the between-replicate covariance of the effect
and r_c = inf. Control pool shared across replicates (per-line mean): r_c is the effective number of
replicates of the line. These include the treated replicates, so Omega (1/r_t + 1/r_c) is an upper bound
on the replicate term.
"""
import numpy as np

THETA_DEFAULT = 0.1
GHOST = 50_000.0
SNR_DETECT = 1.5


def quota_two_arm(trPSP, m2, n_c, theta, rep_perp=0.0):
    """THE cell quota (the only place it is defined). Treated-arm cells n* to hold the RMS angular error
    at `theta`, given the perpendicular-noise trace tr(P.Sigma.P), the squared effect magnitude `m2`
    (bias-corrected where the caller has finite samples), the REAL control-pool size `n_c`, and `theta`:

        n_t* = 1 / ( m2 * theta^2 / tr(P.Sigma.P)  -  1/n_c )

    Returns +inf (CONTROL-POOL-LIMITED) when m2 <= tr(P.Sigma.P)/(n_c*theta^2), i.e. below the floor
    m_min: no treated depth resolves the direction. Reduces to the equal-arm value 2*tr/(m2*theta^2)
    when n_c = n_t and to the large-pool limit tr/(m2*theta^2) as n_c -> inf. Scalar or array inputs.

    `rep_perp` is the between-replicate perpendicular noise tr(P.Omega.P)(1/r_t + 1/r_c). It does not
    depend on n_t or n_c and is subtracted from m2 * theta^2. The default 0 gives the formula above."""
    trPSP = np.asarray(trPSP, float); m2 = np.asarray(m2, float); n_c = np.asarray(n_c, float)
    rep_perp = np.asarray(rep_perp, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        denom = (m2 * theta ** 2 - rep_perp) / trPSP - 1.0 / n_c
        out = np.where(denom > 0, 1.0 / denom, np.inf)
    return out if out.ndim else float(out)


def m_min_floor(trPSP, n_c, theta, rep_perp=0.0):
    """Smallest magnitude resolvable at all given this control pool: m_min = sqrt(tr(P.Sigma.P)/(n_c theta^2)).
    m <= m_min  =>  quota_two_arm returns +inf (control-pool-limited). With `rep_perp`, m_min^2
    increases by rep_perp/theta^2."""
    return np.sqrt(np.asarray(trPSP, float) / (np.asarray(n_c, float) * theta ** 2)
                   + np.asarray(rep_perp, float) / theta ** 2)


def replicate_perp(trPOP, r_t, r_c):
    """Between-replicate perpendicular noise tr(P.Omega.P) * (1/r_t + 1/r_c), for r_t / r_c effective
    biological replicates contributing to the treated / control centroid
    (replicate_cov.effective_replicates)."""
    trPOP = np.asarray(trPOP, float)
    out = trPOP * (1.0 / np.asarray(r_t, float) + 1.0 / np.asarray(r_c, float))
    return out if out.ndim else float(out)


def m_rep_floor(trPOP, r_t, r_c, theta):
    """Replicate floor m_rep = sqrt( tr(P.Omega.P)(1/r_t + 1/r_c) ) / theta.
    m <= m_rep  =>  REPLICATE-LIMITED: quota_two_arm returns +inf for any n_t and n_c."""
    return np.sqrt(replicate_perp(trPOP, r_t, r_c)) / theta


def replicates_two_arm(trPOP, m2, r_c, theta, cell_perp=0.0):
    """Treated-arm replicates r_t* that hold the RMS angular error at `theta` for fixed n_t and n_c,

        r_t* = 1 / ( (m2 * theta^2 - cell_perp) / tr(P.Omega.P)  -  1/r_c ),

    where `cell_perp` = tr(P.Sigma.P)(1/n_t + 1/n_c) is the perpendicular sampling noise at those
    counts. This is quota_two_arm with the sampling and replicate terms exchanged."""
    return quota_two_arm(trPOP, m2, r_c, theta, rep_perp=cell_perp)


def check_covariance(M, shape):
    """Return M as an array after checking that it is a covariance matrix of the given shape (finite,
    symmetric, positive semi-definite). A negative eigenvalue would reduce tr(S) and the quota."""
    M = np.asarray(M, float)
    ok = M.shape == shape and bool(np.all(np.isfinite(M)))
    if ok:
        scale = max(float(np.abs(M).max()), 1e-300)
        ok = np.abs(M - M.T).max() <= 1e-8 * scale and np.linalg.eigvalsh((M + M.T) / 2.0).min() >= -1e-8 * scale
    if not ok:
        raise ValueError("Omega must be a finite, symmetric, positive semi-definite d x d matrix")
    return M


def compute(mu_t, mu_c, n_t, n_c, Sigma, theta=THETA_DEFAULT, ghost=GHOST, snr_detect=SNR_DETECT,
            Omega=None, r_t=None, r_c=None):
    """Per-condition sufficiency spectrum. All inputs come from a pipeline; no dataset knowledge here.

    mu_t (N,d), mu_c (N,d): treated and control centroids in the d-dim embedding.
    n_t (N,), n_c (N,): REAL treated and control cell counts (n_c is the control POOL size).
    Sigma (d,d): within-condition covariance (diagonal for the chemical sufficient-stat pipeline,
                 full for the genetic pipeline; the engine only uses tr(Sigma) and u^T Sigma u).
    Omega (d,d), r_t, r_c: optional between-replicate covariance and effective number of biological
                 replicates contributing to each centroid. Pass all three or none (r_c = inf for a
                 within-replicate control). With them, Sigma is the within-(condition x replicate) covariance.
    Returns a dict of per-condition arrays plus scalars.
    """
    mu_t = np.asarray(mu_t, float); mu_c = np.asarray(mu_c, float)
    n_t = np.asarray(n_t, float); n_c = np.asarray(n_c, float)
    Sigma = np.asarray(Sigma, float)
    d = Sigma.shape[0]
    trSig = float(np.trace(Sigma))
    sigma2 = trSig / d

    replicate_aware = Omega is not None
    if replicate_aware:
        if r_t is None or r_c is None:
            raise ValueError("Omega requires r_t and r_c (r_c = inf for a within-replicate control)")
        Omega = check_covariance(Omega, Sigma.shape)
    elif r_t is not None or r_c is not None:
        raise ValueError("r_t and r_c require Omega")
    else:
        Omega = np.zeros_like(Sigma); r_t = r_c = np.inf      # replicate terms are zero

    v = mu_t - mu_c
    m_raw = np.linalg.norm(v, axis=1)
    r_t = np.broadcast_to(np.asarray(r_t, float), m_raw.shape)
    r_c = np.broadcast_to(np.asarray(r_c, float), m_raw.shape)
    if not (np.all(r_t >= 1) and np.all(r_c >= 1)):        # also rejects NaN (inf is allowed)
        raise ValueError("r_t and r_c must be >= 1 and not NaN")
    safe = m_raw > 0
    u = np.zeros_like(v); u[safe] = v[safe] / m_raw[safe, None]
    uSu = np.einsum('ij,jk,ik->i', u, Sigma, u)          # u^T Sigma u
    trPSP = trSig - uSu                                   # tr(P Sigma P), P = I - uu^T
    trOm = float(np.trace(Omega))
    trPOP = np.maximum(trOm - np.einsum('ij,jk,ik->i', u, Omega, u), 0.0)   # tr(P Omega P)
    rep_perp = replicate_perp(trPOP, r_t, r_c)

    trS = trSig * (1.0 / n_t + 1.0 / n_c)                 # two-arm sampling floor, REAL n_c
    if replicate_aware:
        trS = trS + trOm * (1.0 / r_t + 1.0 / r_c)        # ... plus the between-replicate term
    snr = np.divide(m_raw, np.sqrt(trS), out=np.zeros_like(m_raw), where=trS > 0)
    detectable = snr > snr_detect

    m2_corr = np.maximum(m_raw ** 2 - trS, 0.0)           # bias-correction (every dataset)
    m_corr = np.sqrt(m2_corr)

    nstar = quota_two_arm(trPSP, m2_corr, n_c, theta, rep_perp)   # THE quota (defined once, above)
    m_min = m_min_floor(trPSP, n_c, theta, rep_perp)      # control-pool floor
    m_rep = m_rep_floor(trPOP, r_t, r_c, theta)           # replicate floor
    # replicates required at the acquired cell counts: floored at 1, NaN if tr(P Omega P) = 0
    r_star = replicates_two_arm(trPOP, m2_corr, r_c, theta, cell_perp=trPSP * (1.0 / n_t + 1.0 / n_c))
    r_star = np.where(np.isfinite(r_star), np.maximum(r_star, 1.0), r_star)
    r_star = np.where(trPOP > 0, r_star, np.nan)

    # regime, precedence: not-detectable -> replicate-limited -> pool-limited -> ghost -> over -> under
    regime = np.empty(len(m_raw), dtype=object)
    pool_lim = ~np.isfinite(nstar)
    rep_lim = (rep_perp > 0) & (m2_corr * theta ** 2 <= rep_perp)
    ghost_m = np.isfinite(nstar) & (nstar > ghost)
    over_m = np.isfinite(nstar) & (nstar < n_t)
    regime[:] = "UNDER"
    regime[over_m] = "OVER"
    regime[ghost_m] = "GHOST"
    regime[pool_lim] = "POOL-LIMITED"
    regime[rep_lim] = "REPLICATE-LIMITED"
    regime[~detectable] = "NOT-DETECTABLE"

    return dict(m_raw=m_raw, m_corr=m_corr, snr=snr, detectable=detectable,
                trPSP=trPSP, trS=trS, n_star=nstar, m_min=m_min, regime=regime,
                n_t=n_t, n_c=n_c, sigma2=sigma2, tr_Sigma=trSig, theta=theta,
                replicate_aware=replicate_aware, trPOP=trPOP, rep_perp=rep_perp, m_rep=m_rep,
                r_star=r_star, r_t=r_t, r_c=r_c, tr_Omega=trOm)


def summarize(res):
    """Aggregate spectrum over ALL conditions (no cell-count filter). Percentages sum to 100 across
    the five regimes. Also reports the detectable-subset over/under split (the genetic-style report).
    With Omega, REPLICATE-LIMITED is a sixth regime and the replicate fields are appended."""
    reg = res["regime"]; N = len(reg); det = res["detectable"]
    finite = np.isfinite(res["n_star"])
    pc = lambda mask: round(100.0 * np.count_nonzero(mask) / N, 1) if N else 0.0
    counts = {k: pc(reg == k) for k in ("OVER", "UNDER", "GHOST", "POOL-LIMITED", "NOT-DETECTABLE")}
    ndet = int(det.sum())
    over_det = round(100.0 * np.count_nonzero((reg == "OVER") & det) / ndet, 1) if ndet else 0.0
    under_det = round(100.0 * np.count_nonzero((reg == "UNDER") & det) / ndet, 1) if ndet else 0.0
    med_nstar = float(np.median(res["n_star"][finite])) if finite.any() else float("inf")
    out = dict(
        n_conditions=N, sigma2=round(res["sigma2"], 4),
        detectable_pct=round(100.0 * det.mean(), 1), not_detectable_pct=counts["NOT-DETECTABLE"],
        pct_over=counts["OVER"], pct_under=counts["UNDER"], pct_ghost=counts["GHOST"],
        pct_pool_limited=counts["POOL-LIMITED"],
        det_pct_over=over_det, det_pct_under=under_det,
        median_m_raw=round(float(np.median(res["m_raw"])), 3),
        median_m_corr=round(float(np.median(res["m_corr"])), 3),
        median_n_star=round(med_nstar) if np.isfinite(med_nstar) else None,
        median_n_t=int(np.median(res["n_t"])), median_n_c=int(np.median(res["n_c"])),
        median_m_min=round(float(np.median(res["m_min"])), 3),
        # effective quota constant for Table 1: large-pool bound (d-1)sigma^2/theta^2 (approached when
        # n_c >> n_t); equals half the equal-arm 2(d-1)sigma^2/theta^2 reached when n_c ~ n_t.
        C_largepool=round(_c_bound(res)),
    )
    if res.get("replicate_aware"):
        fin = np.isfinite(res["r_star"])
        out.update(
            pct_replicate_limited=pc(reg == "REPLICATE-LIMITED"),
            median_m_rep=round(float(np.median(res["m_rep"])), 3),
            median_r_star=round(float(np.median(res["r_star"][fin])), 1) if fin.any() else None,
            median_r_t=round(float(np.median(res["r_t"])), 2),
            tr_Omega=round(res["tr_Omega"], 4),
            equivalent_cells=round(res["tr_Sigma"] / res["tr_Omega"], 1) if res["tr_Omega"] > 0 else None,
        )
    return out


def _c_bound(res):
    d = int(round(res["tr_Sigma"] / res["sigma2"]))
    return (d - 1) * res["sigma2"] / res["theta"] ** 2
