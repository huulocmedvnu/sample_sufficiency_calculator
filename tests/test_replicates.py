"""Biological replicates: the between-replicate term of the engine and its estimator.

Covers
  * backward compatibility: without Omega the engine reproduces the sampling-only formulas bit for bit
    (they are restated here, independently of src/engine.py) and the summary keeps its keys
  * the closed forms and limits of the quota with the replicate term, the replicate floor and the
    replicates required at fixed cell counts
  * Monte-Carlo: with replicate shifts the realized angular error follows the two-term formula, which
    the sampling-only formula understates, and at the quota the realized RMS angle equals the target
  * the method-of-moments estimator of Omega: unbiased, zero when there is no replicate effect, equal
    in its per-cell and moment forms, and unaffected by the replicate shift for a within-replicate control
  * the public API in src/calculator.py
"""
import math
import numpy as np
import pytest

from engine import (compute, summarize, quota_two_arm, m_min_floor, replicate_perp, m_rep_floor,
                    replicates_two_arm, THETA_DEFAULT)
from calculator import cell_quota, cell_quota_replicated, cell_quota_replicated_report
from replicate_cov import (effective_replicates, replicate_moment_cov, replicate_centroids,
                           between_replicate_cov, between_replicate_cov_moments, effect_by_replicate_cov,
                           within_replicate_control_inputs)

LEGACY_SUMMARY_KEYS = {
    "n_conditions", "sigma2", "detectable_pct", "not_detectable_pct", "pct_over", "pct_under", "pct_ghost",
    "pct_pool_limited", "det_pct_over", "det_pct_under", "median_m_raw", "median_m_corr", "median_n_star",
    "median_n_t", "median_n_c", "median_m_min", "C_largepool"}
REGIMES5 = ("OVER", "UNDER", "GHOST", "POOL-LIMITED", "NOT-DETECTABLE")


def _screen(seed=0, N=400, d=12):
    """A synthetic screen spanning every regime: weak to strong effects, small to large arms."""
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((d, d)); Sigma = A @ A.T / d + 0.5 * np.eye(d)
    mu_c = rng.standard_normal((N, d))
    mag = 10 ** rng.uniform(-1.5, 1.2, N)
    dirs = rng.standard_normal((N, d)); dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    mu_t = mu_c + mag[:, None] * dirs
    n_t = rng.integers(5, 5000, N).astype(float)
    n_c = rng.integers(20, 20000, N).astype(float)
    return mu_t, mu_c, n_t, n_c, Sigma


def _omega(d, scale, seed=1):
    rng = np.random.default_rng(seed)
    B = rng.standard_normal((d, d))
    return scale * (B @ B.T / d + 0.2 * np.eye(d))


def angular_mse(trPSP, m2, n_t, n_c, rep_perp=0.0):
    """The measurement law: E[theta^2] = ( tr(P Sigma P)(1/n_t + 1/n_c) + rep_perp ) / m2."""
    return (trPSP * (1.0 / np.asarray(n_t, float) + 1.0 / np.asarray(n_c, float)) + rep_perp) / m2


def _angle(v, E):
    w = v + E
    c = (w @ v) / (np.linalg.norm(w, axis=1) * np.linalg.norm(v))
    return np.arccos(np.clip(c, -1.0, 1.0))


# ---------------------------------------------------------------- backward compatibility
def test_without_omega_engine_is_bit_identical_to_the_sampling_only_formulas():
    mu_t, mu_c, n_t, n_c, Sigma = _screen()
    th, ghost, snr_detect = 0.1, 50_000.0, 1.5
    res = compute(mu_t, mu_c, n_t, n_c, Sigma)
    # the sampling-only engine, restated
    v = mu_t - mu_c; m_raw = np.linalg.norm(v, axis=1); u = v / m_raw[:, None]
    trSig = float(np.trace(Sigma)); trPSP = trSig - np.einsum('ij,jk,ik->i', u, Sigma, u)
    trS = trSig * (1.0 / n_t + 1.0 / n_c)
    snr = m_raw / np.sqrt(trS); m2 = np.maximum(m_raw ** 2 - trS, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        denom = m2 * th ** 2 / trPSP - 1.0 / n_c
        nstar = np.where(denom > 0, 1.0 / denom, np.inf)
    m_min = np.sqrt(trPSP / (n_c * th ** 2))
    regime = np.full(len(m_raw), "UNDER", dtype=object)
    regime[np.isfinite(nstar) & (nstar < n_t)] = "OVER"
    regime[np.isfinite(nstar) & (nstar > ghost)] = "GHOST"
    regime[~np.isfinite(nstar)] = "POOL-LIMITED"
    regime[~(snr > snr_detect)] = "NOT-DETECTABLE"
    for key, ref in (("m_raw", m_raw), ("trPSP", trPSP), ("trS", trS), ("snr", snr), ("m_corr", np.sqrt(m2)),
                     ("n_star", nstar), ("m_min", m_min)):
        assert np.array_equal(res[key], ref), key                     # exact, not approximate
    assert np.array_equal(res["regime"], regime)
    assert set(np.unique(regime)) == set(REGIMES5)                    # the screen exercises all five
    assert not res["replicate_aware"] and np.all(res["rep_perp"] == 0) and np.all(res["m_rep"] == 0)
    s = summarize(res)
    assert set(s) == LEGACY_SUMMARY_KEYS                              # no new keys in a sampling-only summary
    assert abs(sum(s[k] for k in ("pct_over", "pct_under", "pct_ghost", "pct_pool_limited",
                                  "not_detectable_pct")) - 100) < 0.3


def test_zero_omega_or_unlimited_replicates_change_nothing():
    mu_t, mu_c, n_t, n_c, Sigma = _screen(seed=3)
    base = compute(mu_t, mu_c, n_t, n_c, Sigma)
    d = Sigma.shape[0]
    for kw in (dict(Omega=np.zeros((d, d)), r_t=3, r_c=2), dict(Omega=_omega(d, 0.3), r_t=np.inf, r_c=np.inf)):
        res = compute(mu_t, mu_c, n_t, n_c, Sigma, **kw)
        for key in ("m_corr", "snr", "n_star", "m_min", "trS"):
            assert np.array_equal(res[key], base[key]), key
        assert np.array_equal(res["regime"], base["regime"])
        s = summarize(res)
        assert s["pct_replicate_limited"] == 0.0
        assert {k: s[k] for k in LEGACY_SUMMARY_KEYS} == summarize(base)


def test_scalar_functions_default_to_the_sampling_only_law():
    tr, m2, n_c, th = 46.8783, 8.8209, 3113.0, 0.1
    assert quota_two_arm(tr, m2, n_c, th) == 1.0 / (m2 * th ** 2 / tr - 1.0 / n_c)
    assert quota_two_arm(tr, m2, n_c, th, rep_perp=0.0) == quota_two_arm(tr, m2, n_c, th)
    assert m_min_floor(tr, n_c, th) == math.sqrt(tr / (n_c * th ** 2))
    assert replicate_perp(0.0, 3, 2) == 0.0 and replicate_perp(1.7, np.inf, np.inf) == 0.0


def test_replicate_arguments_are_required_together():
    mu_t, mu_c, n_t, n_c, Sigma = _screen(N=5)
    Om = _omega(Sigma.shape[0], 0.01)
    with pytest.raises(ValueError):
        compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=Om)                       # no replicate numbers
    with pytest.raises(ValueError):
        compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=Om, r_t=3)                # r_c missing
    with pytest.raises(ValueError):
        compute(mu_t, mu_c, n_t, n_c, Sigma, r_t=3, r_c=3)                   # replicates without Omega
    with pytest.raises(ValueError):
        compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=Om, r_t=0, r_c=3)
    with pytest.raises(ValueError):
        compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=Om, r_t=[3, 3, np.nan, 3, 3], r_c=3)   # NaN is not a number of replicates
    with pytest.raises(ValueError):
        compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=Om, r_t=3, r_c=0.5)                    # nor is less than one
    assert compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=Om, r_t=3, r_c=np.inf)["replicate_aware"]
    # scalar cell counts keep the shape the sampling-only engine gives tr(S)
    assert np.ndim(compute(mu_t, mu_c, 50.0, 400.0, Sigma)["trS"]) == 0
    with pytest.raises(ValueError):
        compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=np.eye(3), r_t=3, r_c=3)  # wrong shape


# ---------------------------------------------------------------- closed forms and limits
def test_replicate_quota_closed_form_and_limits():
    d, s2, w2, m, th = 50, 0.9567, 0.001, 2.97, 0.1
    v = np.zeros(d); v[0] = m
    Sig = s2 * np.ones(d); Om = w2 * np.ones(d)
    trP, trO, allowed = (d - 1) * s2, (d - 1) * w2, m ** 2 * th ** 2
    n_c, r_t, r_c = 200_000, 4, 4
    rep = trO * (1 / r_t + 1 / r_c)
    got = cell_quota_replicated(v, Sig, th, n_c, Om, r_t, r_c)
    assert got == pytest.approx(1.0 / ((allowed - rep) / trP - 1.0 / n_c), rel=1e-12)
    base = cell_quota(v, Sig, th, n_c)
    assert got > base                                                 # replicates never lower the quota
    # more replicates -> fewer cells, converging to the sampling-only quota
    q = [cell_quota_replicated(v, Sig, th, n_c, Om, r, r) for r in (2, 4, 8, 64, 1e9)]
    assert all(a > b for a, b in zip(q, q[1:]))
    assert q[-1] == pytest.approx(base, rel=1e-6)
    assert cell_quota_replicated(v, Sig, th, n_c, 0.0 * Om, 2, 2) == base


def test_perpendicular_traces_are_used_for_anisotropic_noise():
    """The replicate share uses tr(P Omega P) and the quota tr(P Sigma P), not the full traces."""
    rng = np.random.default_rng(31)
    d, th = 9, 0.1
    A = rng.standard_normal((d, d)); Sig = A @ A.T / d + 0.3 * np.eye(d)
    w = np.geomspace(0.05, 0.0005, d); B = np.linalg.qr(rng.standard_normal((d, d)))[0]; Om = (B * w) @ B.T
    v = 4.0 * B[:, 0]                                       # along the largest replicate direction
    u = v / np.linalg.norm(v)
    trP, trO = np.trace(Sig) - u @ Sig @ u, np.trace(Om) - u @ Om @ u
    assert trO < 0.6 * np.trace(Om)                         # the full trace differs substantially
    rpt = cell_quota_replicated_report(v, Sig, th, 4000, Om, 3, 5)
    rep = trO * (1 / 3 + 1 / 5)
    assert rpt["perp_replicate_trace"] == pytest.approx(trO) and rpt["perp_noise_trace"] == pytest.approx(trP)
    assert rpt["equivalent_cells"] == pytest.approx(np.trace(Sig) / np.trace(Om))   # full traces, as upstream
    assert rpt["m_rep"] == pytest.approx(math.sqrt(rep) / th)
    assert rpt["required_cells_treated"] == pytest.approx(1.0 / ((16.0 * th ** 2 - rep) / trP - 1 / 4000))
    res = compute((v + 1.0)[None], np.ones((1, d)), [1e9], [4000.0], Sig, Omega=Om, r_t=3, r_c=5)
    assert res["trPOP"][0] == pytest.approx(trO) and res["rep_perp"][0] == pytest.approx(rep)


def test_replicate_floor_and_the_two_kinds_of_infinity():
    d, s2, w2, th = 50, 0.9567, 0.03, 0.1                     # tr(Omega) ~ 1.5, as measured on Tahoe plates
    Sig = s2 * np.ones(d); Om = w2 * np.ones(d)
    trO = (d - 1) * w2
    r_t = r_c = 6
    floor = m_rep_floor(trO, r_t, r_c, th)
    assert floor == pytest.approx(math.sqrt(trO * (1 / r_t + 1 / r_c)) / th)
    for m, expect_rep in ((0.98 * floor, True), (1.02 * floor, False)):
        v = np.zeros(d); v[0] = m
        rpt = cell_quota_replicated_report(v, Sig, th, math.inf, Om, r_t, r_c)
        assert rpt["replicate_limited"] is expect_rep
        assert math.isfinite(rpt["required_cells_treated"]) is (not expect_rep)
        assert rpt["m_rep"] == pytest.approx(floor)
    # above the replicate floor but below the combined floor: a larger control pool would help
    v = np.zeros(d); v[0] = 1.02 * floor
    rpt = cell_quota_replicated_report(v, Sig, th, 50, Om, r_t, r_c)
    assert rpt["required_cells_treated"] == math.inf
    assert rpt["control_pool_limited"] and not rpt["replicate_limited"]
    assert rpt["m_rep"] < 1.02 * floor < rpt["m_min"]
    assert rpt["m_min"] == pytest.approx(math.sqrt(((d - 1) * s2 / 50 + trO * (1 / r_t + 1 / r_c))) / th)
    assert rpt["equivalent_cells"] == pytest.approx(s2 / w2)


def test_replicate_quota_is_the_cell_quota_with_roles_exchanged():
    trP, trO, m2, th = 46.9, 1.47, 30.0, 0.1
    n_t, n_c, r_c = 4000.0, 9000.0, 40.0
    cell = trP * (1 / n_t + 1 / n_c)
    r = replicates_two_arm(trO, m2, r_c, th, cell_perp=cell)
    assert math.isfinite(r) and r > 0
    # at r_t = r* the measurement law returns the target exactly ...
    assert angular_mse(trP, m2, n_t, n_c, replicate_perp(trO, r, r_c)) == pytest.approx(th ** 2, rel=1e-12)
    # ... and so does the cell quota solved at that replicate number
    n = quota_two_arm(trP, m2, n_c, th, rep_perp=replicate_perp(trO, r, r_c))
    assert n == pytest.approx(n_t, rel=1e-9)
    # too few control replicates: no treated replicate number is enough
    assert replicates_two_arm(trO, m2, 3.0, th, cell_perp=cell) == math.inf
    # with no sampling noise it is the plain two-arm law on tr(P Omega P)
    assert replicates_two_arm(trO, m2, np.inf, th) == pytest.approx(trO / (m2 * th ** 2))
    assert replicates_two_arm(trO, m2, r_c, th) == pytest.approx(quota_two_arm(trO, m2, r_c, th))
    # when every added replicate brings k more cells (n_t = k r): the recipe of the docstring
    k = 100.0
    rk = replicates_two_arm(trO + trP / k, m2, np.inf, th, cell_perp=trP / n_c + trO / r_c)
    assert angular_mse(trP, m2, k * rk, n_c, replicate_perp(trO, rk, r_c)) == pytest.approx(th ** 2, rel=1e-12)


def test_within_replicate_control_uses_one_over_r():
    d, th = 20, 0.1
    v = np.zeros(d); v[0] = 3.0
    Sig = np.ones(d); OmD = 0.004 * np.ones(d)
    got = cell_quota_replicated(v, Sig, th, 5000, OmD, treated_replicates=4, control_replicates=math.inf)
    rep = (d - 1) * 0.004 / 4
    assert got == pytest.approx(1.0 / ((9.0 * th ** 2 - rep) / (d - 1) - 1 / 5000), rel=1e-12)


def test_readme_and_primer_worked_example():
    """The numbers printed in README.md (Quick start) and docs/THEORY_PRIMER.md (Section 6c)."""
    v = np.zeros(50); v[0] = 2.97
    Sigma = 0.9567 * np.ones(50); Omega = 0.0306 * np.ones(50)
    assert round(cell_quota(v, Sigma, 0.1, 200_000)) == 533
    assert cell_quota_replicated(v, Sigma, 0.1, 200_000, Omega, 4, math.inf) == math.inf
    assert cell_quota_replicated(v, Sigma, 0.1, 200_000, Omega, 17, math.inf) == math.inf
    assert math.isfinite(cell_quota_replicated(v, Sigma, 0.1, 200_000, Omega, 18, math.inf))
    assert round(cell_quota_replicated(v, Sigma, 0.1, 200_000, Omega, 32, math.inf)) == 1140
    rpt = cell_quota_replicated_report(v, Sigma, 0.1, 200_000, Omega, 4, math.inf)
    assert rpt["replicate_limited"] and not rpt["control_pool_limited"]
    assert round(rpt["m_rep"], 2) == 6.12
    assert round(rpt["required_replicates_treated"], 2) == 17.04
    assert round(rpt["equivalent_cells"], 1) == 31.3
    # at 0.3 rad m^2 theta^2 is nine times larger and two plates suffice
    assert cell_quota_replicated(v, Sigma, 0.3, 200_000, Omega, 1, math.inf) == math.inf
    assert math.isfinite(cell_quota_replicated(v, Sigma, 0.3, 200_000, Omega, 2, math.inf))
    # ... and the documents print those numbers
    import os
    root = os.path.join(os.path.dirname(__file__), "..")
    readme = open(os.path.join(root, "README.md"), encoding="utf-8").read()
    primer = open(os.path.join(root, "docs", "THEORY_PRIMER.md"), encoding="utf-8").read()
    for token in ("0.0306", "treated_replicates=32, control_replicates=np.inf)  # 1140",
                  "treated_replicates=4, control_replicates=np.inf)   # inf"):
        assert token in readme, token
    for token in ("17 plates or fewer", "1,140", "533", "31 cells per plate"):
        assert token in primer, token


def test_calculator_requires_replicate_numbers():
    v = np.zeros(10); v[0] = 2.0
    S = np.ones(10); O = 0.01 * np.ones(10)
    for bad in (dict(treated_replicates=None, control_replicates=3), dict(treated_replicates=3, control_replicates=0),
                dict(treated_replicates=math.nan, control_replicates=3), dict(treated_replicates=3, control_replicates=0.5),
                dict(treated_replicates=np.array([3.0, 4.0]), control_replicates=3)):
        with pytest.raises(ValueError):
            cell_quota_replicated(v, S, 0.1, 1000, O, **bad)
        with pytest.raises(ValueError):
            cell_quota_replicated_report(v, S, 0.1, 1000, O, **bad)
    # the replicate quota is at least one replicate, and undefined without replicate variance
    assert cell_quota_replicated_report(10 * v, S, 0.1, 1e9, O, 3, math.inf)["required_replicates_treated"] == 1.0
    assert math.isnan(cell_quota_replicated_report(v, S, 0.1, 1000, 0 * O, 3, 3)["required_replicates_treated"])
    with pytest.raises(ValueError):
        cell_quota_replicated(v, S, 0.1, None, O, 3, 3)
    with pytest.raises(ValueError):
        cell_quota_replicated_report(v, S, 0.0, 1000, O, 3, 3)


# ---------------------------------------------------------------- engine spectrum with replicates
def test_engine_spectrum_with_replicates():
    mu_t, mu_c, n_t, n_c, Sigma = _screen(seed=5, N=600)
    d = Sigma.shape[0]
    Om = _omega(d, 0.02)
    rng = np.random.default_rng(9)
    r_t = rng.integers(1, 6, len(n_t)).astype(float); r_c = 8.0
    base = compute(mu_t, mu_c, n_t, n_c, Sigma)
    res = compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=Om, r_t=r_t, r_c=r_c)
    th = THETA_DEFAULT
    assert res["replicate_aware"]
    # more noise: nothing becomes detectable, no magnitude grows, no quota shrinks
    assert not np.any(res["detectable"] & ~base["detectable"])
    assert np.all(res["m_corr"] <= base["m_corr"]) and np.all(res["n_star"] >= base["n_star"])
    assert np.all(res["m_min"] >= base["m_min"])
    # tr(S) and the replicate share, against the definitions
    assert np.allclose(res["trS"], base["trS"] + np.trace(Om) * (1 / r_t + 1 / r_c))
    v = mu_t - mu_c; u = v / np.linalg.norm(v, axis=1, keepdims=True)
    trPOP = np.trace(Om) - np.einsum('ij,jk,ik->i', u, Om, u)
    assert np.allclose(res["trPOP"], trPOP) and np.allclose(res["rep_perp"], trPOP * (1 / r_t + 1 / r_c))
    assert np.allclose(res["m_rep"], np.sqrt(res["rep_perp"]) / th)
    # regimes: replicate-limited is exactly "detectable and at or below the replicate floor"
    rep_lim = res["regime"] == "REPLICATE-LIMITED"
    assert rep_lim.any()
    assert np.array_equal(rep_lim, res["detectable"] & (res["m_corr"] ** 2 * th ** 2 <= res["rep_perp"]))
    assert np.all(~np.isfinite(res["n_star"][rep_lim]))
    pool = res["regime"] == "POOL-LIMITED"
    assert np.all(res["m_corr"][pool] > res["m_rep"][pool]) and np.all(res["m_corr"][pool] <= res["m_min"][pool])
    # the two quotas satisfy the measurement law at the target wherever they are finite
    m2 = res["m_corr"] ** 2
    fin = np.isfinite(res["n_star"])
    assert np.allclose(angular_mse(res["trPSP"][fin], m2[fin], res["n_star"][fin], n_c[fin], res["rep_perp"][fin]),
                       th ** 2, rtol=1e-9)
    assert np.all(res["r_star"][np.isfinite(res["r_star"])] >= 1.0)       # one replicate is the least
    finr = np.isfinite(res["r_star"]) & (res["r_star"] > 1.0)             # where the floor at 1 does not bind
    assert finr.sum() > 20
    assert np.allclose(angular_mse(res["trPSP"][finr], m2[finr], n_t[finr], n_c[finr],
                                   replicate_perp(res["trPOP"][finr], res["r_star"][finr], r_c)), th ** 2, rtol=1e-9)
    # a condition is sufficient in cells exactly when it is sufficient in replicates
    ok = res["detectable"] & fin & finr
    assert np.array_equal((res["n_star"] <= n_t)[ok], (res["r_star"] <= r_t)[ok])
    s = summarize(res)
    six = (s["pct_over"] + s["pct_under"] + s["pct_ghost"] + s["pct_pool_limited"]
           + s["pct_replicate_limited"] + s["not_detectable_pct"])
    assert abs(six - 100) < 0.35
    assert s["pct_replicate_limited"] > 0 and s["median_m_rep"] > 0
    assert s["equivalent_cells"] == pytest.approx(np.trace(Sigma) / np.trace(Om), abs=0.06)
    assert s["median_r_star"] == round(float(np.median(res["r_star"][np.isfinite(res["r_star"])])), 1)
    assert s["median_m_rep"] == round(float(np.median(res["m_rep"])), 3)


def test_replicate_limited_is_judged_on_the_bias_corrected_magnitude():
    """A measured length above the replicate floor is not enough: part of it is noise. The regime uses
    m_corr, and here m_raw clears the floor while m_corr does not."""
    d, th = 20, 0.1
    Sigma = np.eye(d); Om = 0.002 * np.eye(d)
    r_t = r_c = 4.0
    n_t = n_c = np.array([1e7])                                    # cell noise negligible
    trS = d * 0.002 * 0.5
    floor = math.sqrt((d - 1) * 0.002 * 0.5) / th                 # replicate floor, about 1.38
    m_raw = math.sqrt(floor ** 2 + 0.8 * trS)                     # above the floor, while m_corr is below it
    mu_t = np.zeros((1, d)); mu_t[0, 0] = m_raw
    res = compute(mu_t, np.zeros((1, d)), n_t, n_c, Sigma, Omega=Om, r_t=r_t, r_c=r_c, snr_detect=0.5)
    assert res["m_rep"][0] == pytest.approx(floor)
    assert res["m_raw"][0] > res["m_rep"][0] > res["m_corr"][0]
    assert res["regime"][0] == "REPLICATE-LIMITED" and res["n_star"][0] == np.inf
    # a slightly larger magnitude is resolvable
    mu_t[0, 0] = math.sqrt(floor ** 2 + 1.3 * trS)
    res = compute(mu_t, np.zeros((1, d)), n_t, n_c, Sigma, Omega=Om, r_t=r_t, r_c=r_c, snr_detect=0.5)
    assert res["m_corr"][0] > res["m_rep"][0] and res["regime"][0] != "REPLICATE-LIMITED"
    assert np.isfinite(res["n_star"][0])


# ---------------------------------------------------------------- Monte-Carlo: the two-term law
def _draw_errors(rng, T, ell, om, N_t, N_c, r_t, r_c):
    """Error of the centroid difference for diagonal Sigma = diag(ell), Omega = diag(om): the replicate
    shifts are drawn one per replicate and averaged. The cell part is drawn at the centroid level
    (exact for Gaussian cells, any split of the N cells over the replicates)."""
    d = len(ell)
    cells = rng.standard_normal((T, d)) * np.sqrt(ell * (1.0 / N_t + 1.0 / N_c))
    bt = (rng.standard_normal((T, r_t, d)) * np.sqrt(om)).mean(1)
    bc = (rng.standard_normal((T, r_c, d)) * np.sqrt(om)).mean(1)
    return cells + bt - bc


def test_monte_carlo_replicate_shifts_follow_the_two_term_law():
    rng = np.random.default_rng(20261213)
    d, T = 30, 20000
    ell = np.linspace(2.0, 0.5, d); om = np.linspace(0.08, 0.005, d)
    u = rng.standard_normal(d); u /= np.linalg.norm(u)
    m = 7.5; v = m * u
    N_t, N_c, r_t, r_c = 2000.0, 2000.0, 5, 5
    trPSP = ell.sum() - u @ (ell * u); trPOP = om.sum() - u @ (om * u)
    pred = angular_mse(trPSP, m ** 2, N_t, N_c, replicate_perp(trPOP, r_t, r_c))
    sampling_only = angular_mse(trPSP, m ** 2, N_t, N_c)
    realized = float(np.mean(_angle(v, _draw_errors(rng, T, ell, om, N_t, N_c, r_t, r_c)) ** 2))
    assert realized == pytest.approx(pred, rel=0.04)              # the law with the replicate term
    assert realized > 5 * sampling_only                              # the sampling-only law misses most of it


def test_monte_carlo_replicate_aware_quota_meets_the_target():
    rng = np.random.default_rng(7)
    d, T, th = 30, 20000, 0.1
    ell = np.linspace(2.0, 0.5, d); om = np.linspace(0.04, 0.004, d)
    u = rng.standard_normal(d); u /= np.linalg.norm(u)
    m = 6.0; v = m * u
    n_c, r_t, r_c = 3000.0, 8, 8
    n_rep = cell_quota_replicated(v, ell, th, n_c, om, r_t, r_c)
    n_cells = cell_quota(v, ell, th, n_c)
    assert math.isfinite(n_rep) and n_rep > 1.5 * n_cells
    rms = lambda n: math.sqrt(float(np.mean(_angle(v, _draw_errors(rng, T, ell, om, n, n_c, r_t, r_c)) ** 2)))
    assert rms(n_rep) == pytest.approx(th, rel=0.03)              # replicate-aware quota: on target
    assert rms(n_cells) > 1.15 * th                               # sampling-only quota: misses it


# ---------------------------------------------------------------- the estimator of Omega
def _replicate_table(rng, G, d, Sigma, Omega, n_lo=20, n_hi=120):
    """Replicate centroids of G conditions with 2-4 replicates each (drawn at the centroid level)."""
    Ls = np.linalg.cholesky(Sigma); Lo = np.linalg.cholesky(Omega + 1e-15 * np.eye(d))
    cen, cnt, gid = [], [], []
    for g in range(G):
        mu = 3.0 * rng.standard_normal(d)
        for _ in range(int(rng.integers(2, 5))):
            n = int(rng.integers(n_lo, n_hi))
            cen.append(mu + Lo @ rng.standard_normal(d) + Ls @ rng.standard_normal(d) / math.sqrt(n))
            cnt.append(n); gid.append(g)
    return np.array(cen), np.array(cnt, float), np.array(gid)


def test_omega_estimator_is_unbiased_where_the_naive_scatter_is_not():
    rng = np.random.default_rng(11)
    d, G = 8, 1500
    A = rng.standard_normal((d, d)); Sigma = A @ A.T / d + 0.5 * np.eye(d)
    Omega = _omega(d, 0.05, seed=4)
    cen, cnt, gid = _replicate_table(rng, G, d, Sigma, Omega)
    Om_hat, info = between_replicate_cov_moments(cen, cnt, gid, Sigma)
    assert info["n_groups"] == G and info["dof"] == len(cnt) - G
    assert info["tr_omega_raw"] == pytest.approx(np.trace(Omega), rel=0.08)
    assert np.linalg.norm(Om_hat - Omega) / np.linalg.norm(Omega) < 0.2
    # the scatter of replicate centroids alone also contains the sampling noise of each centroid
    assert info["tr_scatter"] == pytest.approx(info["tr_omega_raw"] + info["tr_sampling"], rel=1e-9)
    assert info["tr_scatter"] > 1.3 * np.trace(Omega)
    assert info["equivalent_cells"] == pytest.approx(np.trace(Sigma) / info["tr_omega"])


def test_omega_estimator_returns_zero_without_a_replicate_effect():
    rng = np.random.default_rng(12)
    d, G = 8, 1500
    A = rng.standard_normal((d, d)); Sigma = A @ A.T / d + 0.5 * np.eye(d)
    cen, cnt, gid = _replicate_table(rng, G, d, Sigma, np.zeros((d, d)))
    raw, info = replicate_moment_cov(cen, 1.0 / cnt, gid, Sigma, psd=False)
    assert abs(info["tr_omega_raw"]) < 0.08 * info["tr_sampling"]       # centred on zero
    assert np.linalg.eigvalsh(raw).min() < 0                      # ... so the raw matrix is indefinite
    psd, info2 = replicate_moment_cov(cen, 1.0 / cnt, gid, Sigma)
    assert np.linalg.eigvalsh(psd).min() > -1e-12
    assert info2["tr_omega"] == pytest.approx(max(info2["tr_omega_raw"], 0.0), abs=1e-12)   # the clip does not add trace
    assert np.trace(psd) == pytest.approx(info2["tr_omega"], abs=1e-12)


def test_few_replicated_conditions_do_not_inflate_the_trace():
    """With fewer degrees of freedom than dimensions the raw matrix is negative on a subspace of dimension d - dof
    for any Omega. Clipping alone would add about tr_sampling * (1 - dof/d) to the trace (+25% here,
    and a replicate effect of 0.38 where there is none). The returned matrix keeps the unbiased trace."""
    d, s2, n, G = 50, 0.9567, 100, 10                               # dof = 10 < d = 50
    for true_tr in (1.53, 0.0):
        raw_tr, out_tr = [], []
        for t in range(120):
            rng = np.random.default_rng(1000 + t)
            cen = np.repeat(rng.standard_normal((G, d)), 2, 0) \
                + rng.standard_normal((2 * G, d)) * math.sqrt(true_tr / d + s2 / n)
            Om, info = between_replicate_cov_moments(cen, np.full(2 * G, float(n)), np.repeat(np.arange(G), 2),
                                                     s2 * np.ones(d), n_boot=0)
            assert info["dof"] == G and np.linalg.eigvalsh(Om).min() > -1e-12
            assert np.trace(Om) == pytest.approx(max(info["tr_omega_raw"], 0.0), abs=1e-10)
            raw_tr.append(info["tr_omega_raw"]); out_tr.append(info["tr_omega"])
            if true_tr and t == 0:                                  # directions the raw estimate calls negative
                raw, _ = between_replicate_cov_moments(cen, np.full(2 * G, float(n)), np.repeat(np.arange(G), 2),
                                                       s2 * np.ones(d), psd=False, n_boot=0)
                w, V = np.linalg.eigh(raw)
                assert (w < 0).sum() >= d - G and info["tr_omega_raw"] > 0
                assert abs(V[:, 0] @ Om @ V[:, 0]) < 1e-10          # get no variance, not their absolute value
                assert V[:, -1] @ Om @ V[:, -1] > 0
        if true_tr:
            assert np.mean(raw_tr) == pytest.approx(true_tr, rel=0.03)
            assert np.mean(out_tr) == pytest.approx(true_tr, rel=0.03)      # 1.92 with clipping alone
        else:
            assert abs(np.mean(raw_tr)) < 0.01
            assert np.mean(out_tr) < 0.03                                    # 0.38 with clipping alone
    # with no replicate effect, the estimate does not produce a replicate-limited verdict
    rng = np.random.default_rng(5)
    cen = np.repeat(rng.standard_normal((G, d)), 2, 0) + rng.standard_normal((2 * G, d)) * math.sqrt(s2 / n)
    Om, _ = between_replicate_cov_moments(cen, np.full(2 * G, float(n)), np.repeat(np.arange(G), 2), s2 * np.ones(d))
    v = np.zeros(d); v[0] = 2.97
    rpt = cell_quota_replicated_report(v, s2 * np.ones(d), 0.1, 200_000, Om, 2, math.inf)
    assert not rpt["replicate_limited"] and rpt["required_cells_treated"] < 2 * cell_quota(v, s2 * np.ones(d), 0.1, 200_000)


def test_within_replicate_sigma_is_unbiased_for_tiny_groups():
    """Three cells per (condition, replicate): the pooled covariance must divide by n - 1, not n."""
    rng = np.random.default_rng(17)
    d, K, n = 4, 6000, 3
    A = rng.standard_normal((d, d)); Sigma = A @ A.T / d + 0.5 * np.eye(d)
    L = np.linalg.cholesky(Sigma)
    X = (np.repeat(5.0 * rng.standard_normal((K, d)), n, 0) + rng.standard_normal((K * n, d)) @ L.T)
    cond = np.repeat(np.arange(K) // 2, n); rep = np.repeat(np.arange(K) % 2, n)
    cen, cnt, cg, rg, Sig_hat = replicate_centroids(X, cond, rep)
    assert len(cnt) == K and np.all(cnt == n)
    assert np.linalg.norm(Sig_hat - Sigma) / np.linalg.norm(Sigma) < 0.04    # dividing by n would give 2/3


def test_per_cell_and_moment_forms_agree_and_sigma_is_within_replicate():
    rng = np.random.default_rng(13)
    d, G = 5, 30
    Sigma = np.diag(np.linspace(1.5, 0.5, d)); Omega = np.diag(np.linspace(0.6, 0.1, d))
    X, cond, rep = [], [], []
    for g in range(G):
        mu = rng.standard_normal(d)
        for r in range(3):
            n = int(rng.integers(150, 400))
            X.append(mu + rng.standard_normal(d) * np.sqrt(np.diag(Omega))
                     + rng.standard_normal((n, d)) * np.sqrt(np.diag(Sigma)))
            cond += [f"cond{g}"] * n; rep += [f"plate{r}"] * n
    X = np.vstack(X); cond = np.array(cond); rep = np.array(rep)
    Om_cells, info = between_replicate_cov(X, cond, rep)
    cen, cnt, cg, rg, Sig_within = replicate_centroids(X, cond, rep)
    assert len(cnt) == 3 * G and cnt.sum() == len(X)
    Om_mom, _ = between_replicate_cov_moments(cen, cnt, cg, Sig_within)
    assert np.allclose(Om_cells, Om_mom, atol=1e-12)
    # Sigma is centred within each replicate, so it does not include the replicate shift ...
    assert np.trace(info["Sigma"]) == pytest.approx(np.trace(Sigma), rel=0.03)
    # ... whereas centring on the condition mean would absorb about tr(Omega) of it
    pooled = np.zeros(d); dof = 0
    for g in np.unique(cond):
        Xg = X[cond == g]; pooled += ((Xg - Xg.mean(0)) ** 2).sum(0); dof += len(Xg) - 1
    assert pooled.sum() / dof > np.trace(Sigma) + 0.5 * np.trace(Omega)
    assert info["tr_omega_raw"] == pytest.approx(np.trace(Omega), rel=0.35)      # 60 degrees of freedom only


def test_conditions_with_one_replicate_are_skipped():
    rng = np.random.default_rng(14)
    cen = rng.standard_normal((5, 4)); cnt = np.full(5, 50.0)
    with pytest.raises(ValueError):
        between_replicate_cov_moments(cen, cnt, np.arange(5), np.eye(4))
    Om, info = between_replicate_cov_moments(cen, cnt, np.array([0, 0, 1, 2, 3]), np.ones(4))
    assert info["n_groups"] == 1 and info["dof"] == 1 and Om.shape == (4, 4)


def test_within_replicate_control_effect_covariance_is_recovered_with_unequal_cells():
    """Per-replicate effects with very unequal cell counts (so unequal sampling factors) and
    2 to 4 replicates per condition: the estimator returns the covariance of the within-replicate effect."""
    rng = np.random.default_rng(15)
    d, G = 6, 1500
    Sigma = np.diag(np.linspace(1.5, 0.5, d)); OmD = np.diag(np.linspace(0.05, 0.01, d))
    eff, nt, nc, gid = [], [], [], []
    for g in range(G):
        effect = rng.standard_normal(d)
        R = int(rng.integers(2, 5))
        a = rng.integers(5, 60, R).astype(float); b = rng.integers(40, 3000, R).astype(float)
        xt = effect + rng.standard_normal((R, d)) * np.sqrt(np.diag(OmD)) \
            + rng.standard_normal((R, d)) * np.sqrt(np.diag(Sigma) / a[:, None])
        xc = rng.standard_normal((R, d)) * np.sqrt(np.diag(Sigma) / b[:, None])
        eff.append(within_replicate_control_inputs(xt, a, xc, b)["effects"])
        nt.extend(a); nc.extend(b); gid.extend([g] * R)
    Om_hat, info = effect_by_replicate_cov(np.vstack(eff), nt, nc, np.array(gid), Sigma)
    assert info["tr_sampling"] > np.trace(OmD)                            # the sampling correction exceeds tr(Omega)
    assert info["tr_omega_raw"] == pytest.approx(np.trace(OmD), rel=0.1)
    assert np.linalg.norm(np.diag(Om_hat) - np.diag(OmD)) / np.linalg.norm(np.diag(OmD)) < 0.25


def test_effective_replicates():
    assert effective_replicates([200, 200, 200]) == pytest.approx(3.0)
    assert effective_replicates([1000]) == 1.0
    assert 1.0 < effective_replicates([1000, 10, 10]) < 1.05      # one plate dominates a cell-pooled centroid
    assert effective_replicates([300, 0, 300]) == pytest.approx(2.0)
    with pytest.raises(ValueError):
        effective_replicates([0, 0])


# ---------------------------------------------------------------- unbalanced replicates, within-replicate control
def test_cells_to_covariance_of_the_centroid_difference():
    """From actual cells: unbalanced replicates, full Sigma and Omega. The covariance of the cell-pooled
    centroid difference is Sigma (1/N_t + 1/N_c) + Omega (1/r_t + 1/r_c) with the effective r."""
    rng = np.random.default_rng(20)
    d, T = 4, 40000
    A = rng.standard_normal((d, d)); Sigma = A @ A.T / d + 0.5 * np.eye(d)
    B = rng.standard_normal((d, d)); Omega = 0.05 * (B @ B.T / d + 0.3 * np.eye(d))
    Ls, Lo = np.linalg.cholesky(Sigma), np.linalg.cholesky(Omega)
    nt, nc = np.array([40, 12, 5, 3]), np.array([60, 20, 10])

    def centroid(sizes):
        total = np.zeros((T, d))
        for n in sizes:                                             # one shift per replicate, n cells each
            shift = rng.standard_normal((T, d)) @ Lo.T
            total += n * shift + (rng.standard_normal((T, n, d)) @ Ls.T).sum(1)
        return total / sizes.sum()

    diff = centroid(nt) - centroid(nc)
    emp = diff.T @ diff / T
    r_t, r_c = effective_replicates(nt), effective_replicates(nc)
    S = Sigma * (1 / nt.sum() + 1 / nc.sum()) + Omega * (1 / r_t + 1 / r_c)
    assert np.linalg.norm(emp - S) / np.linalg.norm(S) < 0.03
    by_count = Sigma * (1 / nt.sum() + 1 / nc.sum()) + Omega * (1 / len(nt) + 1 / len(nc))
    assert np.trace(emp) > 1.1 * np.trace(by_count)                 # counting replicates understates it
    # the engine's tr(S) is the trace of that matrix
    res = compute(np.ones((1, d)), np.zeros((1, d)), [float(nt.sum())], [float(nc.sum())], Sigma,
                  Omega=Omega, r_t=r_t, r_c=r_c)
    assert res["trS"][0] == pytest.approx(np.trace(S), rel=1e-12)


def test_monte_carlo_unbalanced_replicates_need_the_effective_number():
    """A cell-pooled centroid weights replicates by their cells: the replicate term is Omega / r_eff
    with r_eff = (sum n)^2 / sum n^2, not Omega / (number of replicates)."""
    rng = np.random.default_rng(21)
    d, T = 30, 20000
    ell = np.linspace(2.0, 0.5, d); om = np.linspace(0.08, 0.005, d)
    u = rng.standard_normal(d); u /= np.linalg.norm(u); m = 7.5; v = m * u
    nt = np.array([1500.0, 300.0, 150.0, 50.0]); nc = np.array([800.0, 800.0])
    wt, wc = nt / nt.sum(), nc / nc.sum()
    bt = np.einsum('r,trd->td', wt, rng.standard_normal((T, len(nt), d)) * np.sqrt(om))
    bc = np.einsum('r,trd->td', wc, rng.standard_normal((T, len(nc), d)) * np.sqrt(om))
    cells = rng.standard_normal((T, d)) * np.sqrt(ell * (1 / nt.sum() + 1 / nc.sum()))
    realized = float(np.mean(_angle(v, cells + bt - bc) ** 2))
    trPSP = ell.sum() - u @ (ell * u); trPOP = om.sum() - u @ (om * u)
    r_t, r_c = effective_replicates(nt), effective_replicates(nc)
    assert r_t == pytest.approx(nt.sum() ** 2 / (nt ** 2).sum()) and r_t < 1.7 and r_c == pytest.approx(2.0)
    pred = angular_mse(trPSP, m ** 2, nt.sum(), nc.sum(), replicate_perp(trPOP, r_t, r_c))
    by_count = angular_mse(trPSP, m ** 2, nt.sum(), nc.sum(), replicate_perp(trPOP, len(nt), len(nc)))
    assert realized == pytest.approx(pred, rel=0.04)
    assert realized > 1.3 * by_count                              # counting replicates understates it


def _within_replicate_control_draw(rng, T, v, ell, om_effect, shift_var, nt, nc):
    """Per-replicate centroids of one condition with its control in the same replicates: a large shift common to both arms
    of a replicate, an effect that varies across replicates, and sampling noise."""
    R, d = len(nt), len(v)
    shift = rng.standard_normal((T, R, d)) * math.sqrt(shift_var)
    delta = rng.standard_normal((T, R, d)) * np.sqrt(om_effect)
    xt = v + shift + delta + rng.standard_normal((T, R, d)) * np.sqrt(ell / nt[:, None])
    xc = shift + rng.standard_normal((T, R, d)) * np.sqrt(ell / nc[:, None])
    return xt, xc


def test_within_replicate_control_inputs_cancel_the_replicate_shift_and_follow_the_law():
    rng = np.random.default_rng(22)
    d, T = 30, 20000
    ell = np.linspace(2.0, 0.5, d); om = np.linspace(0.04, 0.004, d)
    u = rng.standard_normal(d); u /= np.linalg.norm(u); m = 6.0; v = m * u
    nt = np.array([600.0, 200.0, 100.0, 60.0])                    # this guide's cells per transduction
    nc = np.array([3000.0, 500.0, 4000.0, 1500.0])                # NTC cells per transduction
    xt, xc = _within_replicate_control_draw(rng, T, v, ell, om, shift_var=0.5, nt=nt, nc=nc)
    one = within_replicate_control_inputs(xt[0], nt, xc[0], nc)
    w = nt / nt.sum()
    assert np.allclose(one["mu_t"], w @ xt[0]) and np.allclose(one["mu_c"], w @ xc[0])
    assert np.allclose(one["effects"], xt[0] - xc[0]) and one["r_c"] == math.inf
    assert one["n_t"] == nt.sum()
    assert one["n_c"] == pytest.approx(nt.sum() ** 2 / (nt ** 2 / nc).sum())
    assert one["r_t"] == pytest.approx(effective_replicates(nt))
    trPSP = ell.sum() - u @ (ell * u); trPOP = om.sum() - u @ (om * u)
    pred = angular_mse(trPSP, m ** 2, one["n_t"], one["n_c"], replicate_perp(trPOP, one["r_t"], one["r_c"]))
    weighted = np.einsum('r,trd->td', w, xt - xc)                  # what within_replicate_control_inputs builds
    assert float(np.mean(_angle(v, weighted - v) ** 2)) == pytest.approx(pred, rel=0.04)
    # pooling the control over its own cells weights replicates differently: the replicate shift does not cancel
    pooled = np.einsum('r,trd->td', w, xt) - np.einsum('r,trd->td', nc / nc.sum(), xc)
    assert float(np.mean(_angle(v, pooled - v) ** 2)) > 3 * pred
    # the engine, fed the assembled inputs, returns the same replicate share and tr(S)
    res = compute(one["mu_t"][None], one["mu_c"][None], [one["n_t"]], [one["n_c"]], np.diag(ell),
                  Omega=np.diag(om), r_t=one["r_t"], r_c=one["r_c"])
    assert res["trS"][0] == pytest.approx(ell.sum() * (1 / one["n_t"] + 1 / one["n_c"]) + om.sum() / one["r_t"])
    with pytest.raises(ValueError):
        within_replicate_control_inputs(xt[0], nt, xc[0], np.array([3000.0, 0.0, 4000.0, 1500.0]))
    with pytest.raises(ValueError):
        within_replicate_control_inputs(xt[0], nt[:3], xc[0], nc)


def test_variation_in_effect_strength_makes_the_pooled_estimate_conservative():
    """A documented limit of the pooled estimate. Replicates that differ in knockdown strength move an
    effect along its own direction, which does not rotate it. The pooled matrix stores that as
    variance along the direction of each condition, where it is perpendicular to the effect of every other condition."""
    d, G, R, w0 = 12, 2500, 3, 0.01
    Sigma = np.ones(d)

    def effects(seed, strength_sd):
        rng = np.random.default_rng(seed)
        eff, nt, nc, gid = [], [], [], []
        for g in range(G):
            u = rng.standard_normal(d); u /= np.linalg.norm(u)
            m = rng.uniform(4.0, 9.0)
            for _ in range(R):
                a, b = int(rng.integers(150, 400)), int(rng.integers(500, 2000))
                eff.append((1 + strength_sd * rng.standard_normal()) * m * u + math.sqrt(w0) * rng.standard_normal(d)
                           + rng.standard_normal(d) * math.sqrt(1 / a + 1 / b))
                nt.append(a); nc.append(b); gid.append(g)
        return np.array(eff), nt, nc, np.array(gid)

    true_perp = w0 * (d - 1)                                       # tr(P Omega_0 P): the part that rotates
    u = np.zeros(d); u[0] = 1.0
    Om0, _ = effect_by_replicate_cov(*effects(123, 0.0), Sigma)
    assert np.trace(Om0) - u @ Om0 @ u == pytest.approx(true_perp, rel=0.2)    # no strength variation: right
    Om, _ = effect_by_replicate_cov(*effects(23, 0.2), Sigma)
    assert np.trace(Om) - u @ Om @ u > 5 * true_perp                             # with it: several-fold too high
    v = 6.0 * u
    hi = cell_quota_replicated(v, Sigma, 0.1, 1e9, Om, 3, math.inf)
    lo = cell_quota_replicated(v, Sigma, 0.1, 1e9, Om0, 3, math.inf)
    assert hi > lo                                                               # i.e. the error is conservative


def test_bootstrap_interval_is_the_percentile_interval_over_conditions():
    rng = np.random.default_rng(24)
    d, G = 8, 300
    A = rng.standard_normal((d, d)); Sigma = A @ A.T / d + 0.5 * np.eye(d)
    Omega = _omega(d, 0.05, seed=4)
    cen, cnt, gid = _replicate_table(rng, G, d, Sigma, Omega)
    _, info = between_replicate_cov_moments(cen, cnt, gid, Sigma, n_boot=500, seed=7)
    # the same interval, recomputed here from per-condition pieces
    ss, c, dof = [], [], []
    for g in range(G):
        X = cen[gid == g]; R = len(X)
        ss.append(((X - X.mean(0)) ** 2).sum()); c.append((R - 1) / R * (1.0 / cnt[gid == g]).sum()); dof.append(R - 1)
    ss, c, dof = np.array(ss), np.array(c), np.array(dof, float)
    assert info["tr_omega_raw"] == pytest.approx((ss.sum() - np.trace(Sigma) * c.sum()) / dof.sum(), rel=1e-12)
    pick = np.random.default_rng(7).integers(0, G, size=(500, G))
    boot = (ss[pick].sum(1) - np.trace(Sigma) * c[pick].sum(1)) / dof[pick].sum(1)
    assert info["tr_omega_boot_95"] == pytest.approx([np.percentile(boot, 2.5), np.percentile(boot, 97.5)], rel=1e-12)
    lo, hi = info["tr_omega_boot_95"]
    assert lo < info["tr_omega_raw"] < hi
    _, other = between_replicate_cov_moments(cen, cnt, gid, Sigma, n_boot=500, seed=8)
    assert other["tr_omega_boot_95"] != info["tr_omega_boot_95"] and other["tr_omega_raw"] == info["tr_omega_raw"]
    _, none = between_replicate_cov_moments(cen, cnt, gid, Sigma, n_boot=0)
    assert none["tr_omega_boot_95"] is None
    _, one = between_replicate_cov_moments(cen[gid == 0], cnt[gid == 0], gid[gid == 0], Sigma)
    assert one["tr_omega_boot_95"] is None                                   # one condition: nothing to resample


def test_bootstrap_interval_coverage_with_independent_conditions():
    """Approximate, as documented: close to the nominal 95% when conditions are independent."""
    d, G, trials = 6, 60, 300
    Sigma = np.diag(np.linspace(1.5, 0.5, d)); Omega = np.diag(np.linspace(0.08, 0.01, d))
    hit = 0
    for t in range(trials):
        rng = np.random.default_rng(4000 + t)
        cen, cnt, gid = _replicate_table(rng, G, d, Sigma, Omega)
        _, info = between_replicate_cov_moments(cen, cnt, gid, Sigma, n_boot=400, seed=t)
        hit += info["tr_omega_boot_95"][0] < np.trace(Omega) < info["tr_omega_boot_95"][1]
    assert 0.88 <= hit / trials <= 0.99


def test_estimator_input_checks():
    rng = np.random.default_rng(25)
    d = 5
    Sigma = np.eye(d)
    cen, cnt, gid = _replicate_table(rng, 20, d, Sigma, 0.05 * np.eye(d))
    with pytest.raises(ValueError):
        between_replicate_cov_moments(cen, np.where(np.arange(len(cnt)) == 3, 0.0, cnt), gid, Sigma)
    with pytest.raises(ValueError):
        between_replicate_cov_moments(cen, np.where(np.arange(len(cnt)) == 3, np.nan, cnt), gid, Sigma)
    with pytest.raises(ValueError):
        replicate_moment_cov(np.where(np.arange(cen.size).reshape(cen.shape) == 5, np.nan, cen), 1 / cnt, gid, Sigma)
    with pytest.raises(ValueError):
        effect_by_replicate_cov(cen, cnt, np.zeros(len(cnt)), gid, Sigma)
    with pytest.raises(ValueError):
        replicate_moment_cov(cen, 1 / cnt, gid[:-1], Sigma)
    with pytest.raises(ValueError):
        effective_replicates([10, -1])


def test_replicate_covariance_must_be_a_covariance():
    mu_t, mu_c, n_t, n_c, Sigma = _screen(N=5)
    d = Sigma.shape[0]
    bad_sign = np.eye(d); bad_sign[0, 0] = -1.0
    bad_sym = np.eye(d); bad_sym[0, 1] = 0.5
    bad_nan = np.eye(d); bad_nan[2, 2] = np.nan
    for bad in (bad_sign, bad_sym, bad_nan, -0.01 * np.eye(d)):
        with pytest.raises(ValueError):
            compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=bad, r_t=3, r_c=3)
    v = np.zeros(d); v[0] = 3.0
    for bad in (bad_sign, bad_sym, -0.01 * np.ones(d)):
        with pytest.raises(ValueError):
            cell_quota_replicated(v, np.ones(d), 0.1, 1000, bad, 3, 3)
        with pytest.raises(ValueError):
            cell_quota_replicated_report(v, np.ones(d), 0.1, 1000, bad, 3, 3)
    # a tiny negative eigenvalue from round-off is accepted
    Om = _omega(d, 0.01); w, V = np.linalg.eigh(Om); w[0] = -1e-14
    assert compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=(V * w) @ V.T, r_t=3, r_c=3)["replicate_aware"]
    # the replicate quota is undefined, not zero, when there is no replicate variance
    assert np.all(np.isnan(compute(mu_t, mu_c, n_t, n_c, Sigma)["r_star"]))
    assert np.all(np.isnan(compute(mu_t, mu_c, n_t, n_c, Sigma, Omega=np.zeros((d, d)), r_t=2, r_c=2)["r_star"]))


# ---------------------------------------------------------------- end to end, from cells
def test_end_to_end_from_cells_to_spectrum():
    rng = np.random.default_rng(16)
    d, G, R, n = 6, 40, 3, 150
    Sigma = np.diag(np.linspace(1.5, 0.5, d)); Omega = np.diag(np.linspace(0.05, 0.01, d))
    mags = np.linspace(0.3, 8.0, G)
    X, cond, rep = [], [], []
    def arm(label, mean, first_plate):
        for r in range(R):
            X.append(mean + rng.standard_normal(d) * np.sqrt(np.diag(Omega))
                     + rng.standard_normal((n, d)) * np.sqrt(np.diag(Sigma)))
            cond.extend([label] * n); rep.extend([f"p{first_plate + r}"] * n)
    arm("control", np.zeros(d), 0)
    for g in range(G):
        u = rng.standard_normal(d); u /= np.linalg.norm(u)
        arm(f"g{g}", mags[g] * u, 10 * (g + 1))
    X = np.vstack(X); cond = np.array(cond); rep = np.array(rep)
    Om_hat, info = between_replicate_cov(X, cond, rep)
    Sig_hat = info["Sigma"]
    names = [f"g{g}" for g in range(G)]
    mu_t = np.stack([X[cond == k].mean(0) for k in names])
    mu_c = np.repeat(X[cond == "control"].mean(0)[None], G, 0)
    n_t = np.full(G, float(R * n)); n_c = np.full(G, float(R * n))
    r_eff = effective_replicates([n] * R)
    res = compute(mu_t, mu_c, n_t, n_c, Sig_hat, Omega=Om_hat, r_t=r_eff, r_c=r_eff)
    sampling_only = compute(mu_t, mu_c, n_t, n_c, Sig_hat)
    s = summarize(res)
    assert r_eff == pytest.approx(3.0) and s["median_r_t"] == 3.0
    # the sampling-only engine declares conditions sufficient that the replicate design cannot resolve
    assert (sampling_only["regime"] == "OVER").sum() > (res["regime"] == "OVER").sum()
    assert s["pct_replicate_limited"] > 0
    # replicate-limited conditions are the weaker effects
    rl = res["regime"] == "REPLICATE-LIMITED"
    assert mags[rl].max() < mags[res["regime"] == "OVER"].min() if (res["regime"] == "OVER").any() else True


def test_tahoe_fixture_is_reproduced_from_the_committed_statistics():
    """fixtures/tahoe_replicates.json (docs/TAHOE_REPLICATES.md): without Omega the engine returns the
    committed Tahoe-100M regimes (one condition at the ghost threshold differs, because the fixture stores
    m_raw and m_min to four decimals), and with it the spectrum of the fixture."""
    import importlib.util, json, os
    root = os.path.join(os.path.dirname(__file__), "..")
    spec = importlib.util.spec_from_file_location(
        "tahoe_replicates", os.path.join(root, "scripts", "applications", "tahoe_replicates.py"))
    tr = importlib.util.module_from_spec(spec); spec.loader.exec_module(tr)
    fixture = json.load(open(os.path.join(root, "fixtures", "tahoe_replicates.json")))
    cp, ell, rows, pairs = tr.load()
    c = tr.conditions(rows, pairs)
    tr_omega = cp["between_plate_component"]["tr_omega"]
    q = float(np.median(tr.perp_ratio(pairs, tr_omega)))
    res = tr.spectra(c, ell, tr_omega, q, thetas=(0.1,))
    same = int(np.sum(res[(0.1, "existing")]["regime"] == c["regime"]))
    assert same == fixture["check_without_omega"]["conditions_with_committed_regime"] >= len(c["regime"]) - 1
    assert np.allclose(res[(0.1, "pooled")]["trPOP"], q * tr_omega)
    for name in ("existing", "pooled", "one_third"):
        assert tr.shares(res[(0.1, name)]) == fixture["spectrum"]["0.1"][name]
