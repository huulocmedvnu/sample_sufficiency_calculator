#!/usr/bin/env python
"""Cross-plate replicates in Tahoe-100M: same drug, dose and cell line measured on different plates.

For every (drug, dose, line) measured on two or more plates, the direction on each plate is estimated
against that plate's own pooled DMSO_TF vehicle. For each pair of plates the angle between the two
directions is compared with the angle expected from sampling error in both estimates,
    E[theta^2] = tr(P Sigma P)/m^2 * (1/n_1 + 1/n_c1 + 1/n_2 + 1/n_c2),
with the atlas-pooled diagonal Sigma and the bias-corrected magnitude of the pooled condition (engine).
A sampling-only null for each pair is built by drawing both centroid errors from N(0, Sigma/n) around
the pooled effect (NULL draws); the pair p-value is the share of null angles at least as large as the
observed one. Under sampling error alone the p-values are uniform and the observed/expected ratio is
about one; between-plate variation raises both.

Writes fixtures/revision/tahoe_cross_plate.json (+ per-pair CSV).
"""
import os, sys, json, itertools, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src")); sys.path.insert(0, HERE)
from engine import compute
import tahoe_cells as tc

THETA = 0.1; NULL = int(os.environ.get("NULL", "2000"))
OUT = os.path.join(tc.FIX, "revision"); os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261209)


def ang(a, b):
    c = np.einsum("...k,...k->...", a, b) / (np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1))
    return np.arccos(np.clip(c, -1, 1))


def main():
    ell = tc.ell_tahoe(); sd = np.sqrt(ell)
    t, sums = tc.cond_table()
    cond, ctrl = tc.treated_and_controls(t, sums)
    t = t[t.drug.notna() & (t.n > 0) & (t.drug != tc.CTRL)]
    combos = t.groupby(["drug", "dose"]).plate.nunique()
    n_combo = int(len(combos)); n_multi = int((combos > 1).sum())
    multi = cond[cond.plates.map(len) > 1].reset_index(drop=True)
    rows = []
    for _, c in multi.iterrows():
        g = t[(t.drug == c.drug) & (t.dose == c.dose) & (t.line == c.line)]
        per = {}
        for p, gp in g.groupby("plate"):
            if (p, c.line) not in ctrl:
                continue
            n = int(gp.n.sum())
            if n < 2:
                continue
            per[p] = (sums[gp.cid.values].sum(0) / n - ctrl[(p, c.line)]["mu"], n, ctrl[(p, c.line)]["n"])
        if len(per) < 2:
            continue
        # pooled condition against its treated-weighted matched vehicles (as in the headline pipeline)
        tot = sum(v[1] for v in per.values())
        mu_c = sum(v[1] * ctrl[(p, c.line)]["mu"] for p, v in per.items()) / tot
        nc = tot * tot / sum(v[1] ** 2 / v[2] for v in per.values())
        r = compute(c.mu_t[None, :], mu_c[None, :], np.array([float(c.N0)]), np.array([nc]), np.diag(ell), theta=THETA)
        m = float(r["m_corr"][0]); trPSP = float(r["trPSP"][0]); uSu = float(r["tr_Sigma"] - trPSP)
        u = tc.unit_dir(c.mu_t - mu_c)
        for (p1, a), (p2, b) in itertools.combinations(sorted(per.items()), 2):
            s = 1 / a[1] + 1 / a[2] + 1 / b[1] + 1 / b[2]
            rows.append(dict(drug=c.drug, dose=c.dose, line=c.line, plate1=p1, plate2=p2, n1=a[1], nc1=a[2], n2=b[1], nc2=b[2],
                             m=m, rho2=m * m / uSu if uSu > 0 else 0.0, detectable=bool(r["detectable"][0]),
                             obs=float(ang(a[0], b[0])), exp2=(trPSP / m ** 2 * s) if m > 0 else np.inf,
                             _v=u * m, _s=(1 / a[1] + 1 / a[2], 1 / b[1] + 1 / b[2]), _d=a[0] - b[0], _u=u,
                             trPSP=trPSP))
    df = pd.DataFrame(rows)
    # sampling-only null, vectorised per pair
    pv = np.empty(len(df))
    for i, (v, (s1, s2), o) in enumerate(zip(df._v, df._s, df.obs)):
        e1 = rng.standard_normal((NULL, tc.D)) * sd * np.sqrt(s1); e2 = rng.standard_normal((NULL, tc.D)) * sd * np.sqrt(s2)
        pv[i] = (1 + np.sum(ang(v + e1, v + e2) >= o)) / (NULL + 1)
    df["p_sampling"] = pv; df["ratio"] = df.obs ** 2 / df.exp2

    # between-plate variance component (method of moments, per PC): for two independent plate estimates
    # E[(v1 - v2)_k^2] = ell_k (s1 + s2) + 2 omega_k. Conditions weighted equally (pairs averaged within condition).
    df["_key"] = df.drug + "|" + df.dose.astype(str) + "|" + df.line
    exc = np.stack([dd ** 2 - ell * (s1 + s2) for dd, (s1, s2) in zip(df._d, df._s)]) / 2.0
    w = 1.0 / df.groupby("_key")._key.transform("size").values
    omega = np.maximum((exc * w[:, None]).sum(0) / w.sum(), 0.0)
    boot = []
    keys = df._key.values; uk = np.unique(keys); idx = {k: np.where(keys == k)[0] for k in uk}
    for _ in range(200):
        pick = np.concatenate([idx[k] for k in rng.choice(uk, len(uk))])
        boot.append(np.maximum((exc[pick] * w[pick, None]).sum(0) / w[pick].sum(), 0.0).sum())
    trO = float(omega.sum())

    # decomposition: a shift shared by every condition of a (plate pair, line) comes from the two plates'
    # vehicle references (and any plate-wide effect); the rest is specific to the condition.
    D_all = np.stack(df._d.values); grp = (df.plate1 + "|" + df.plate2 + "|" + df.line).values
    shared_sq, resid_sq, ng, sizes = [], [], 0, []
    for gk in np.unique(grp):
        ii = np.where(grp == gk)[0]
        if len(ii) < 10:
            continue
        ng += 1; sizes.append(len(ii))
        mean_d = D_all[ii].mean(0)
        s_bar = np.mean([df._s.values[i][0] + df._s.values[i][1] for i in ii])
        shared_sq.append(float(mean_d @ mean_d) - float(ell.sum()) * s_bar / len(ii))
        r = D_all[ii] - mean_d
        resid_sq.extend((np.einsum("ij,ij->i", r, r) * len(ii) / (len(ii) - 1)
                         - float(ell.sum()) * np.array([df._s.values[i][0] + df._s.values[i][1] for i in ii])).tolist())
    decomposition = dict(groups_plate_pair_line=ng,
                         # the condition-specific part contributes resid/n to the squared mean difference
                         shared_component_tr=round(max(float(np.mean(shared_sq)) -
                                                       float(np.mean(resid_sq)) * float(np.mean(1.0 / np.array(sizes))), 0.0) / 2.0, 4),
                         condition_specific_tr=round(max(float(np.mean(resid_sq)), 0.0) / 2.0, 4),
                         condition_specific_tr_median=round(float(np.median(resid_sq)) / 2.0, 4),
                         note="per-plate variance traces; shared = common to all conditions of a plate pair and line")
    trPOP = np.array([trO - float(uu @ (omega * uu)) for uu in df._u])
    df["exp2_with_plate"] = np.where(df.m > 0, (df.trPSP * (df.exp2 * df.m ** 2 / df.trPSP) + 2 * trPOP) / df.m ** 2, np.inf)
    df["ratio_with_plate"] = df.obs ** 2 / df.exp2_with_plate
    df["plate_floor_deg"] = np.degrees(np.sqrt(np.where(df.m > 0, trPOP / df.m ** 2, np.inf)))
    df = df.drop(columns=["_v", "_s", "_d", "_u", "_key"])
    df.to_csv(os.path.join(OUT, "tahoe_cross_plate_pairs.csv.gz"), index=False)

    def summ(x):
        return dict(pairs=int(len(x)), conditions=int(x[["drug", "dose", "line"]].drop_duplicates().shape[0]),
                    median_obs_deg=round(float(np.degrees(np.median(x.obs))), 2) if len(x) else None,
                    median_ratio_obs_over_expected=round(float(np.median(x.ratio)), 3) if len(x) else None,
                    ratio_p10_p90=[round(float(np.percentile(x.ratio, q)), 3) for q in (10, 90)] if len(x) else None,
                    pct_p_below_0p05=round(100 * float((x.p_sampling < 0.05).mean()), 1) if len(x) else None,
                    median_ratio_with_plate_component=round(float(np.median(x.ratio_with_plate)), 3) if len(x) else None,
                    median_plate_floor_deg=round(float(np.median(x.plate_floor_deg)), 2) if len(x) else None)
    det = df[df.detectable]
    strata = {}
    for lab, lo, hi in (("rho2<0.3", 0, 0.3), ("0.3<=rho2<1", 0.3, 1), ("1<=rho2<3", 1, 3), ("rho2>=3", 3, np.inf)):
        strata[lab] = summ(det[(det.rho2 >= lo) & (det.rho2 < hi)])
    out = dict(generator="scripts/revision/tahoe_cross_plate.py", null_draws=NULL,
               drug_dose_combinations=n_combo, combinations_on_multiple_plates=n_multi,
               pct_single_plate=round(100 * (1 - n_multi / n_combo), 1),
               conditions_on_multiple_plates=int(len(multi)), all_pairs=summ(df), detectable_pairs=summ(det),
               by_signal_to_noise=strata,
               between_plate_component=dict(
                   tr_omega=round(trO, 5), tr_omega_boot_95=[round(float(np.percentile(boot, q)), 5) for q in (2.5, 97.5)],
                   tr_sigma=round(float(ell.sum()), 4),
                   equivalent_cells=round(float(ell.sum() / trO), 0) if trO > 0 else None,
                   decomposition=decomposition,
                   note="plate-to-plate variance of a condition centroid equals the sampling variance of a centroid of "
                        "tr(Sigma)/tr(Omega) cells"),
               excluding_most_repeated_drug=summ(det[det.drug != det.drug.value_counts().index[0]]))
    json.dump(out, open(os.path.join(OUT, "tahoe_cross_plate.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
