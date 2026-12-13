#!/usr/bin/env python
"""Tahoe-100M with the between-replicate term (docs/TAHOE_REPLICATES.md), from the committed fixtures.

The measurement of a condition on one plate is treated as one biological replicate of that condition.
Tahoe-100M has 14 plates, so a condition has at most 14 replicates. Omega is the between-plate covariance of
Supplementary Table S12 (fixtures/revision/tahoe_cross_plate.json). The vehicle comes from the same
plates as the treated cells and is treated-weighted, so the control is within-replicate and r_c = inf.

All sufficiency numbers come from src/engine.py. The fixtures hold each condition's sufficient
statistics (N0, n_c, m_raw, m_min), not its centroids, so each condition is passed to engine.compute
as a centroid pair with the same m_raw and tr(P.Sigma.P) under the committed diagonal Sigma. Omega is
diagonal with tr(P.Omega.P) = q tr(Omega) for every condition, q being the median of that ratio over
the cross-plate pairs. Without Omega the committed regimes are reproduced (all but one condition, which
sits at the ghost threshold).

The cosine similarity of two single-plate directions is simulated without the small-angle step: the effect
along one axis, cell-sampling error isotropic in D dimensions, between-replicate error spread over k
perpendicular dimensions. The effect magnitude is the committed bias-corrected magnitude.

Reads fixtures/{tahoe_quota_per_condition.csv, chemical_within_cov.json, revision/tahoe_cross_plate.json,
revision/tahoe_cross_plate_pairs.csv.gz}. Writes fixtures/tahoe_replicates.json. Needs no raw data.
"""
import csv, gzip, io, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
from engine import compute, replicates_two_arm, SNR_DETECT
from replicate_cov import effective_replicates

FIX = os.path.join(HERE, "..", "..", "fixtures")
THETAS = (0.1, 0.2, 0.3)
THETA_FIXTURE = 0.1                  # tolerance of the committed m_min
SCALES = (("pooled", 1.0), ("one_third", 1.0 / 3.0))     # Omega as estimated, and one third of it
REGIMES = ("OVER", "UNDER", "GHOST", "POOL-LIMITED", "REPLICATE-LIMITED", "NOT-DETECTABLE")
D = 50
DRAWS = int(os.environ.get("DRAWS", "400"))
SEED = 20261213


def load():
    cp = json.load(open(os.path.join(FIX, "revision", "tahoe_cross_plate.json")))
    ell = np.array(json.load(open(os.path.join(FIX, "chemical_within_cov.json")))["tahoe"]["ell"])
    rows = list(csv.DictReader(open(os.path.join(FIX, "tahoe_quota_per_condition.csv"))))
    gz = gzip.open(os.path.join(FIX, "revision", "tahoe_cross_plate_pairs.csv.gz"))
    pairs = list(csv.DictReader(io.TextIOWrapper(gz, encoding="utf-8")))
    return cp, ell, rows, pairs


def conditions(rows, pairs):
    """Per-condition statistics, with the plates of each condition taken from the cross-plate pairs."""
    col = lambda c: np.array([float(r[c]) for r in rows])
    key = [(r["drug"], float(r["dose_uM"]), r["cvcl"]) for r in rows]
    cells = {}
    for p in pairs:
        d = cells.setdefault((p["drug"], float(p["dose"]), p["line"]), {})
        d[p["plate1"]] = float(p["n1"]); d[p["plate2"]] = float(p["n2"])
    r_t = np.array([effective_replicates(list(cells[k].values())) if k in cells else 1.0 for k in key])
    n_rep = np.array([len(cells[k]) if k in cells else 1 for k in key], dtype=float)
    return dict(key=key, n_t=col("N0"), n_c=col("n_c"), m_raw=col("m_raw"), m_min=col("m_min"),
                m_committed=col("m_corr"), regime=np.array([r["regime"] for r in rows], dtype=object),
                r_t=r_t, n_rep=n_rep)


def centroid_pairs(c, ell):
    """A centroid pair per condition with the committed m_raw and tr(P.Sigma.P) under Sigma = diag(ell).
    The direction lies in the plane of the largest (a) and smallest (b) variance components."""
    a, b = int(np.argmax(ell)), int(np.argmin(ell))
    perp = np.square(c["m_min"] * THETA_FIXTURE) * c["n_c"]      # tr(P.Sigma.P), from the committed m_min
    w = np.clip((ell.sum() - perp - ell[b]) / (ell[a] - ell[b]), 0.0, 1.0)
    mu_t = np.zeros((len(perp), len(ell)))
    mu_t[:, a] = c["m_raw"] * np.sqrt(w); mu_t[:, b] = c["m_raw"] * np.sqrt(1.0 - w)
    return mu_t, np.zeros_like(mu_t), a, b


def omega_diag(tr_omega, q, a, b):
    """Diagonal Omega with tr(P.Omega.P) = q tr(Omega) for every direction in the (a, b) plane."""
    w = np.full(D, tr_omega * (2.0 * q - 1.0) / (D - 2))
    w[a] = w[b] = tr_omega * (1.0 - q)
    return np.diag(w)


def shares(res):
    return {name: round(100.0 * float(np.mean(res["regime"] == name)), 1) for name in REGIMES}


def spectra(c, ell, tr_omega, q, thetas=THETAS):
    """Engine results without Omega and with it (pooled, one third), at each tolerance."""
    mu_t, mu_c, a, b = centroid_pairs(c, ell)
    Sigma = np.diag(ell); Omega = omega_diag(tr_omega, q, a, b)
    out = {}
    for th in thetas:
        out[(th, "existing")] = compute(mu_t, mu_c, c["n_t"], c["n_c"], Sigma, theta=th)
        for name, s in SCALES:
            out[(th, name)] = compute(mu_t, mu_c, c["n_t"], c["n_c"], Sigma, theta=th,
                                      Omega=s * Omega, r_t=c["r_t"], r_c=np.inf)
    return out


def perp_ratio(pairs, tr_omega):
    """tr(P.Omega.P)/tr(Omega) of each cross-plate pair, from its committed single-plate floor."""
    return np.array([math.radians(float(p["plate_floor_deg"])) ** 2 * float(p["m"]) ** 2 / tr_omega
                     for p in pairs if float(p["m"]) > 0 and math.isfinite(float(p["plate_floor_deg"]))])


def simulate(P, om, k, seed):
    """Simulated angle (rad) between the two single-plate directions of every pair, DRAWS per pair.
    om: perpendicular between-replicate variance of one plate, spread over k perpendicular dimensions."""
    rng = np.random.default_rng(seed)
    out = np.empty((len(P["m"]), DRAWS))
    for lo in range(0, len(out), 500):
        hi = min(lo + 500, len(out)); n = hi - lo
        v = np.zeros((n, 1, D)); v[:, 0, 0] = P["m"][lo:hi]
        x = v + rng.standard_normal((n, DRAWS, D)) * np.sqrt(P["trP"][lo:hi] * P["s1"][lo:hi] / (D - 1))[:, None, None]
        y = v + rng.standard_normal((n, DRAWS, D)) * np.sqrt(P["trP"][lo:hi] * P["s2"][lo:hi] / (D - 1))[:, None, None]
        if om > 0:
            x[:, :, 1:1 + k] += rng.standard_normal((n, DRAWS, k)) * math.sqrt(om / k)
            y[:, :, 1:1 + k] += rng.standard_normal((n, DRAWS, k)) * math.sqrt(om / k)
        cs = (x * y).sum(-1) / (np.linalg.norm(x, axis=-1) * np.linalg.norm(y, axis=-1))
        out[lo:hi] = np.arccos(np.clip(cs, -1.0, 1.0))
    return out


def angle_row(obs, sim=None, mask=None):
    """Median cosine similarity of the two directions of a pair (and the median angle in degrees, of which it
    is the cosine): observed, or the median over pairs of the simulated medians."""
    mask = np.ones(len(obs), bool) if mask is None else mask
    ang = float(np.median(obs[mask] if sim is None else np.median(sim[mask], axis=1)))
    row = dict(median_cosine=round(math.cos(ang), 2), median_angle_deg=round(math.degrees(ang), 1))
    if sim is not None:        # where the observed cosine falls among the simulated cosines of its pair
        p = (sim[mask] >= obs[mask, None]).mean(1)
        row.update(pct_cosine_below_5th_percentile=round(100.0 * float(np.mean(p < 0.05)), 1),
                   pct_cosine_above_95th_percentile=round(100.0 * float(np.mean(p > 0.95)), 1))
    return row


def main():
    cp, ell, rows, pairs = load()
    comp = cp["between_plate_component"]; dec = comp["decomposition"]
    tr_omega, tr_sigma = comp["tr_omega"], float(ell.sum())
    c = conditions(rows, pairs); N = len(c["m_raw"])
    qs = perp_ratio(pairs, tr_omega); q = float(np.median(qs))
    res = spectra(c, ell, tr_omega, q)

    # ---- inputs, and one replicate at the acquired depth
    single = c["n_rep"] == 1
    k_t = float(np.median(c["n_t"] / c["n_rep"])); k_c = float(np.median(c["n_c"] / c["r_t"]))
    m_med = float(np.median(c["m_committed"]))
    r0, r1 = res[(0.1, "existing")], res[(0.1, "pooled")]
    cell_perp = r1["trPSP"] * (1.0 / c["n_t"] + 1.0 / c["n_c"])
    plates = sorted({p[k] for p in pairs for k in ("plate1", "plate2")})
    out = dict(
        generator="scripts/applications/tahoe_replicates.py",
        note="the measurement of a condition on one Tahoe-100M plate is treated as one biological replicate of that "
             "condition; computed from committed fixtures",
        inputs=dict(
            conditions=N, plates=len(plates),
            conditions_in_two_or_more_replicates=cp["conditions_on_multiple_plates"],
            pct_conditions_in_one_replicate=round(100.0 * (1 - cp["conditions_on_multiple_plates"] / N), 1),
            conditions_with_replicate_pairs=int((c["n_rep"] > 1).sum()),
            conditions_with_two_replicates=int((c["n_rep"] == 2).sum()),
            conditions_with_three_or_more_replicates=int((c["n_rep"] > 2).sum()),
            max_replicates_of_a_condition=int(c["n_rep"].max()),
            tr_sigma=round(tr_sigma, 4), tr_omega=tr_omega, tr_omega_boot_95=comp["tr_omega_boot_95"],
            equivalent_cells=comp["equivalent_cells"],
            perp_ratio_median=round(q, 3), perp_ratio_p10_p90=[round(float(np.percentile(qs, x)), 3) for x in (10, 90)],
            median_treated_cells_per_replicate=round(k_t), median_vehicle_cells_per_replicate=round(k_c),
            median_committed_magnitude=round(m_med, 3)),
        # the fixture stores m_raw and m_min to four decimals, which can move a condition across a threshold
        check_without_omega=dict(
            conditions_with_committed_regime=int(np.sum(res[(0.1, "existing")]["regime"] == c["regime"]))),
        single_replicate=dict(
            # median magnitude over the root of tr(Omega): signal-to-noise ratio of one replicate
            signal_to_noise=round(m_med / math.sqrt(tr_omega), 2),
            # share of the perpendicular error variance of a single-replicate condition that is between-replicate
            pct_error_variance_between_replicate=round(
                100.0 * float(np.median((r1["rep_perp"] / (r1["rep_perp"] + cell_perp))[single])), 1),
            between_replicate_over_cell_sampling=round(
                float(np.median((r1["rep_perp"] / cell_perp)[single])), 1),
            treated_cells_per_replicate_over_equivalent_cells=round(k_t / comp["equivalent_cells"], 1),
            # detection floor SNR_DETECT * sqrt(tr S) of a single-replicate condition, against its m_raw
            median_detection_floor_existing=round(SNR_DETECT * float(np.median(np.sqrt(r0["trS"][single]))), 2),
            median_detection_floor_with_omega=round(SNR_DETECT * float(np.median(np.sqrt(r1["trS"][single]))), 2),
            median_m_raw=round(float(np.median(c["m_raw"][single])), 2)),
        spectrum={f"{th}": {name: shares(res[(th, name)]) for name in ("existing",) + tuple(n for n, _ in SCALES)}
                  for th in THETAS})

    # ---- replicates required for the median magnitude, cells per replicate fixed (or unlimited)
    trP_med = float(np.median(r1["trPSP"]))
    def replicates_required(scale, th, cells_t, cells_c):
        per_replicate = q * tr_omega * scale + trP_med * (1.0 / cells_t + 1.0 / cells_c)
        return int(math.ceil(float(replicates_two_arm(per_replicate, m_med * m_med, np.inf, th)) - 1e-9))
    out["replicates_required"] = {
        f"{th}": dict(pooled=replicates_required(1.0, th, k_t, k_c),
                      pooled_unlimited_cells=replicates_required(1.0, th, np.inf, np.inf),
                      one_third=replicates_required(1.0 / 3.0, th, k_t, k_c))
        for th in THETAS}

    # ---- pairs of replicates of one condition: observed angle against the two noise models
    P = [p for p in pairs if float(p["m"]) > 0]
    f = lambda name: np.array([float(p[name]) for p in P])
    A = dict(m=f("m"), trP=f("trPSP"), s1=1.0 / f("n1") + 1.0 / f("nc1"), s2=1.0 / f("n2") + 1.0 / f("nc2"))
    obs = f("obs")
    sims = dict(cell_sampling_only=simulate(A, 0.0, D - 1, SEED),
                pooled=simulate(A, q * tr_omega, D - 1, SEED + 1),
                one_third=simulate(A, q * tr_omega / 3.0, D - 1, SEED + 2),
                pooled_three_dimensions=simulate(A, q * tr_omega, 3, SEED + 3))
    out["replicate_pairs"] = dict(pairs=len(P), draws=DRAWS, observed=angle_row(obs),
                                  **{name: angle_row(obs, s) for name, s in sims.items()})

    # ---- subsets of pairs: one covariance does not describe every pair of replicates
    drug = np.array([p["drug"] for p in P]); p1 = np.array([p["plate1"] for p in P]); p2 = np.array([p["plate2"] for p in P])
    top = max(set(drug), key=lambda x: int((drug == x).sum()))             # the most repeated drug
    has13 = (p1 == "plate13") | (p2 == "plate13")
    is614 = ((p1 == "plate6") & (p2 == "plate14")) | ((p1 == "plate14") & (p2 == "plate6"))
    subsets = (("most_repeated_drug", drug == top), ("other_drugs_plates_6_and_14", (drug != top) & is614),
               ("other_drugs_pairs_with_plate_13", (drug != top) & has13),
               ("other_drugs_remaining_pairs", (drug != top) & ~has13 & ~is614))
    out["pair_subsets"] = dict(most_repeated_drug_name=top, most_repeated_drug_plates=len(
        set(p1[drug == top]) | set(p2[drug == top])))
    for name, mk in subsets:
        out["pair_subsets"][name] = dict(
            pairs=int(mk.sum()), drugs=len(set(drug[mk])), median_magnitude=round(float(np.median(A["m"][mk])), 2),
            pct_cosine_not_positive=round(100.0 * float(np.mean(np.cos(obs[mk]) <= 0)), 1),
            observed=angle_row(obs, mask=mk),
            **{s: {k: v for k, v in angle_row(obs, sims[s], mk).items() if k in ("median_cosine", "median_angle_deg")}
               for s in ("cell_sampling_only", "pooled", "one_third")})

    # ---- over-sampled conditions that have replicate pairs: observed angle between two replicates.
    # Twice theta is the expected RMS angle between the two plates of a two-plate condition at its quota,
    # so the cosine of twice theta is the cosine similarity expected between those two plates.
    idx = {k: i for i, k in enumerate(c["key"])}
    per = {}
    for p in P:
        per.setdefault(idx[(p["drug"], float(p["dose"]), p["line"])], []).append(float(p["obs"]))
    ci = np.array(sorted(per)); med = np.array([np.median(per[i]) for i in ci])
    def group(mk, th):
        if not mk.any():
            return dict(conditions=0)
        return dict(conditions=int(mk.sum()), median_cosine=round(math.cos(float(np.median(med[mk]))), 2),
                    median_angle_deg=round(math.degrees(float(np.median(med[mk]))), 1),
                    cosine_of_twice_theta=round(math.cos(2 * th), 2),
                    pct_cosine_at_least_cosine_of_twice_theta=round(100.0 * float(np.mean(med[mk] <= 2 * th)), 1))
    out["conditions_with_replicate_pairs"] = {
        f"{th}": {name: group(res[(th, name)]["regime"][ci] == "OVER", th)
                  for name in ("existing",) + tuple(n for n, _ in SCALES)}
        for th in THETAS}

    # ---- composition of the between-replicate variance (Supplementary Table S12) against the vehicle's sampling variance
    out["composition"] = dict(
        pct_common_to_conditions_of_a_replicate_pair_and_line=round(100.0 * dec["shared_component_tr"] / tr_omega, 1),
        pct_condition_specific=round(100.0 * dec["condition_specific_tr"] / tr_omega, 1),
        pct_vehicle_cell_sampling=round(100.0 * tr_sigma / k_c / tr_omega, 1),
        common_over_vehicle_cell_sampling=round(dec["shared_component_tr"] / (tr_sigma / k_c), 1))

    with open(os.path.join(FIX, "tahoe_replicates.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
