#!/usr/bin/env python
"""Split-sample validation of the operational two-arm quota on Tahoe-100M (independent cells throughout).

Design (fixed before the run):
  * Conditions: (drug x dose x line) conditions measured on one plate, referenced to the DMSO_TF vehicle
    pool of that plate and line.
  * The treated cells of each condition and the vehicle cells of each (plate, line) pool are each split at
    random into three disjoint thirds: A (pilot), B (test) and C (reference). Each vehicle split is shared
    by all conditions of its plate and line.
  * Pilot: the engine is applied to the A thirds (treated A vs vehicle A) with the atlas-pooled diagonal
    covariance, giving the bias-corrected magnitude, tr(P Sigma P) and detectability. The quota is the
    two-arm quota for a control pool of the size of vehicle third B.
  * A condition qualifies when its pilot is detectable, its quota is finite and the quota does not exceed
    the size of its treated third B.
  * Test: REPS draws of n = quota treated cells from third B, each referenced to the full vehicle third B.
    The angle is measured against the reference direction from third C (treated C vs vehicle C).
  * Reference uncertainty: with independent test and reference estimates the expected squared angle is
    the sum of the two errors. The reference term tr(P Sigma P)/m^2 (1/n_C + 1/n_cC) (pilot m and trace)
    is subtracted to give the test-arm angle.
  * Expectation under the model: the same pipeline is repeated with Gaussian cells drawn from the
    atlas-pooled covariance around the full-depth effect (SIM replicates per condition), giving the pass
    rates expected if the quota and its assumptions were exact.
  * Law check with independent controls: for every condition with a detectable pilot, the full third B
    (all its cells) against vehicle third B, compared with tr(P Sigma P)/m^2 (1/n_B + 1/n_cB) in bins of
    the predicted angle and by pilot regime (finite quota versus control-pool-limited).

Writes fixtures/revision/tahoe_split_sample.json (+ per-condition CSV).
"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src")); sys.path.insert(0, HERE)
from engine import compute, quota_two_arm
import tahoe_cells as tc

THETA = float(os.environ.get("THETA", "0.1")); REPS = int(os.environ.get("REPS", "200"))
SIM = int(os.environ.get("SIM", "10")); SIM_REPS = int(os.environ.get("SIM_REPS", "50"))
SEED = 20261209
OUT = os.path.join(tc.FIX, "revision"); os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(SEED)


def sq_angle(V, U):
    V = np.asarray(V, float); c = np.einsum("...k,...k->...", V, U) / np.linalg.norm(V, axis=-1)
    return np.arccos(np.clip(c, -1, 1)) ** 2


def pilot_quota(mu_a, mu_ca, n_a, n_ca, n_cb, ell):
    """Engine on the pilot thirds; quota for the test vehicle third. Returns dict of arrays."""
    r = compute(mu_a, mu_ca, n_a, n_ca, np.diag(ell), theta=THETA)
    q = quota_two_arm(r["trPSP"], r["m_corr"] ** 2, n_cb, THETA)
    uSu = r["tr_Sigma"] - r["trPSP"]
    rho2 = np.divide(r["m_corr"] ** 2, uSu, out=np.zeros_like(uSu), where=uSu > 0)
    return dict(det=r["detectable"], m=r["m_corr"], trPSP=r["trPSP"], q=np.asarray(q, float), rho2=rho2)


def simulate(v_true, nA, ncA, nB, ncB, nC, ncC, ell):
    """Model expectation: Gaussian centroid errors with the atlas covariance, same pipeline as the data."""
    K = len(v_true); sd = np.sqrt(ell)
    g = lambda n: rng.standard_normal((K, tc.D)) * (sd / np.sqrt(np.asarray(n, float))[:, None])
    out = []
    for _ in range(SIM):
        p = pilot_quota(v_true + g(nA), g(ncA), nA, ncA, ncB, ell)
        qual = p["det"] & np.isfinite(p["q"]) & (p["q"] <= nB)
        n = np.where(qual, np.minimum(np.ceil(np.where(np.isfinite(p["q"]), p["q"], 1)), nB), nB).astype(float)
        vB = v_true + g(nB); cB = g(ncB); vref = v_true + g(nC) - g(ncC)
        uref = tc.unit_dir(vref)
        # draws of n cells out of third B: finite-population deviation around the B centroid
        fp = np.sqrt(np.clip(1.0 / n - 1.0 / nB, 0, None))
        th = np.zeros(K)
        for _r in range(SIM_REPS):
            e = rng.standard_normal((K, tc.D)) * sd * fp[:, None]
            th += sq_angle(vB + e - cB, uref)
        th /= SIM_REPS
        ref2 = np.divide(p["trPSP"], np.maximum(p["m"], 1e-12) ** 2) * (1.0 / nC + 1.0 / ncC)
        out.append(dict(qual=qual, test2=th - ref2, full2=sq_angle(vB - cB, uref) - ref2,
                        pred_full2=np.divide(p["trPSP"], np.maximum(p["m"], 1e-12) ** 2) * (1.0 / nB + 1.0 / ncB),
                        det=p["det"], pool=p["det"] & ~np.isfinite(p["q"])))
    return out


def main():
    ell = tc.ell_tahoe()
    t, sums = tc.cond_table()
    cond, ctrl = tc.treated_and_controls(t, sums)
    one = cond[(cond.plates.map(len) == 1)].copy()
    one["plate"] = one.plates.map(lambda p: p[0])
    one = one[[(p, l) in ctrl for p, l in zip(one.plate, one.line)]].reset_index(drop=True)
    ckeys = sorted({(p, l) for p, l in zip(one.plate, one.line)})
    cpos = {k: i for i, k in enumerate(ckeys)}
    units = list(one.cids) + [ctrl[k]["cids"] for k in ckeys]
    up = os.path.join(tc.WORK, "split_units.tsv"); tc.write_units(up, units)
    cen, cnt = tc.split(up, os.path.join(tc.WORK, "split"), seed=SEED)
    K = len(one); ci = np.array([cpos[(p, l)] for p, l in zip(one.plate, one.line)]) + K
    muA, muB, muC = cen[:K, 0], cen[:K, 1], cen[:K, 2]
    nA, nB, nC = cnt[:K, 0], cnt[:K, 1], cnt[:K, 2]
    cA, cB, cC = cen[ci, 0], cen[ci, 1], cen[ci, 2]
    ncA, ncB, ncC = cnt[ci, 0], cnt[ci, 1], cnt[ci, 2]
    ok = (nA >= 2) & (nB >= 2) & (nC >= 2)

    p = pilot_quota(muA, cA, nA, ncA, ncB, ell)
    qual = ok & p["det"] & np.isfinite(p["q"]) & (p["q"] <= nB)
    uref = tc.unit_dir(muC - cC)
    ref2 = np.divide(p["trPSP"], np.maximum(p["m"], 1e-12) ** 2) * (1.0 / nC + 1.0 / ncC)

    # test draws for qualifying conditions (Rust engine, part B of the same split)
    qi = np.where(qual)[0]
    jobs = [(int(i), "B", int(np.ceil(p["q"][i])), REPS, 2) for i in qi]
    refs = np.stack([np.stack([cB[i], uref[i]]) for i in qi]) if len(qi) else np.zeros((0, 2, tc.D))
    th2, _ = tc.draw(up, jobs, refs=refs, seed=SEED, tag="split")
    obs2 = np.full(K, np.nan); obs2[qi] = [np.nanmean(x) for x in th2]
    test2 = obs2 - ref2
    rms = np.sqrt(np.clip(test2, 0, None))

    # law check with the full third B against vehicle third B (all detectable pilots)
    full2 = sq_angle(muB - cB, uref) - ref2
    pred_full2 = np.divide(p["trPSP"], np.maximum(p["m"], 1e-12) ** 2) * (1.0 / nB + 1.0 / ncB)
    det = ok & p["det"]; pool = det & ~np.isfinite(p["q"])

    # model expectation on the same design (truth = full-depth effect, bias-corrected magnitude)
    full = compute(np.stack(one.mu_t), np.stack([ctrl[(a, b)]["mu"] for a, b in zip(one.plate, one.line)]),
                   one.N0.values.astype(float), np.array([ctrl[(a, b)]["n"] for a, b in zip(one.plate, one.line)], float),
                   np.diag(ell), theta=THETA)
    vt = tc.unit_dir(np.stack(one.mu_t) - np.stack([ctrl[(a, b)]["mu"] for a, b in zip(one.plate, one.line)]))
    v_true = vt * full["m_corr"][:, None]
    sims = simulate(v_true[ok], nA[ok], ncA[ok], nB[ok], ncB[ok], nC[ok], ncC[ok], ell)

    def pass_rates(q, t2):
        r = np.sqrt(np.clip(t2[q], 0, None))
        return dict(n=int(q.sum()), le_theta=round(100 * float((r <= THETA).mean()), 2) if q.any() else None,
                    le_1p05=round(100 * float((r <= 1.05 * THETA).mean()), 2) if q.any() else None,
                    mean_test2_over_theta2=round(float(np.mean(t2[q]) / THETA ** 2), 4) if q.any() else None,
                    median_rms_deg=round(float(np.degrees(np.median(r))), 3) if q.any() else None)

    obs = pass_rates(qual, np.nan_to_num(test2))
    simr = [pass_rates(s["qual"], s["test2"]) for s in sims]
    expct = {k: round(float(np.mean([s[k] for s in simr if s[k] is not None])), 3) for k in
             ("n", "le_theta", "le_1p05", "mean_test2_over_theta2")}

    # binned law check: mean realized vs mean predicted squared angle (test arm, independent controls)
    edges = np.radians([0, 2, 4, 6, 8, 12, 20, 40, 180])
    pdeg = np.sqrt(np.clip(pred_full2, 0, None))
    bins = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        for lab, msk in (("finite quota", det & np.isfinite(p["q"])), ("pool-limited", pool)):
            s = msk & (pdeg >= lo) & (pdeg < hi)
            if s.sum() < 20:
                continue
            simm = [np.mean(si["full2"][(np.sqrt(np.clip(si["pred_full2"], 0, None)) >= lo) &
                                         (np.sqrt(np.clip(si["pred_full2"], 0, None)) < hi) & si["det"]]) /
                    max(np.mean(si["pred_full2"][(np.sqrt(np.clip(si["pred_full2"], 0, None)) >= lo) &
                                                  (np.sqrt(np.clip(si["pred_full2"], 0, None)) < hi) & si["det"]]), 1e-12)
                    for si in sims]
            bins.append(dict(pilot_regime=lab, pred_deg=[round(float(np.degrees(lo)), 1), round(float(np.degrees(hi)), 1)],
                             n=int(s.sum()), realized_over_predicted=round(float(np.mean(full2[s]) / np.mean(pred_full2[s])), 3),
                             model_expected_ratio=round(float(np.nanmean(simm)), 3),
                             frac_realized_above_theta=round(float((full2[s] > THETA ** 2).mean()), 3)))

    pool_exceed = round(100 * float((full2[pool] > THETA ** 2).mean()), 2) if pool.any() else None
    pool_exceed_sim = round(100 * float(np.mean([(s["full2"][s["pool"]] > THETA ** 2).mean() for s in sims])), 2)

    out = dict(
        theta=THETA, reps=REPS, sim_replicates=SIM, generator="scripts/revision/tahoe_split_sample.py",
        design="single-plate conditions; treated and vehicle cells split into disjoint thirds (pilot, test, reference)",
        n_single_plate_conditions=int(K), n_all_conditions=int(len(cond)),
        median_sizes=dict(treated_third=int(np.median(nB)), vehicle_third=int(np.median(ncB))),
        n_detectable_pilot=int(det.sum()), n_pool_limited_pilot=int(pool.sum()),
        qualifying=int(qual.sum()), observed=obs, expected_under_model=expct,
        pool_limited_full_B_angle_above_theta_pct=dict(observed=pool_exceed, expected_under_model=pool_exceed_sim),
        law_check_bins=bins)
    json.dump(out, open(os.path.join(OUT, "tahoe_split_sample.json"), "w"), indent=1)
    pd.DataFrame(dict(drug=one.drug, dose=one.dose, line=one.line, plate=one.plate, N0=one.N0, nA=nA, nB=nB, nC=nC,
                      ncA=ncA, ncB=ncB, ncC=ncC, pilot_detectable=p["det"], pilot_m=p["m"], pilot_rho2=p["rho2"],
                      pilot_quota=p["q"], qualifies=qual, realized_rms_deg=np.degrees(np.sqrt(np.clip(obs2, 0, None))),
                      ref_term_deg=np.degrees(np.sqrt(ref2)), test_rms_deg=np.degrees(rms),
                      fullB_test2=full2, fullB_pred2=pred_full2)).to_csv(
        os.path.join(OUT, "tahoe_split_sample.csv.gz"), index=False)
    print(json.dumps({k: v for k, v in out.items() if k != "law_check_bins"}, indent=1))
    for b in bins:
        print(b)


if __name__ == "__main__":
    main()
