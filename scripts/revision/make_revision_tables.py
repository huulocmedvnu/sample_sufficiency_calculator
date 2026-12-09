#!/usr/bin/env python
"""Supplementary Tables S10-S15 of the revised manuscript, rendered from the committed fixtures.

S10 pilot decision rule (simulation block C), S11 split-sample law check, S12 cross-plate replicates,
S13 mechanism-label neighbors at two angular targets, S14 held-out slope ratio by signal-to-noise at the
smallest test depth, S15 TRADE held-out test at 400 and 120 cells. Writes fixtures/revision/tables_S10_S15.md,
which docs/SUPPLEMENTARY.md includes verbatim between the TABLES markers.
"""
import json, os
from decimal import Decimal, ROUND_HALF_UP
FX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "fixtures")


def load(*p):
    return json.load(open(os.path.join(FX, *p)))


def hu(x, d):
    """Round half up, the convention of the manuscript text."""
    return str(Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP))


def pct(x, d=1):
    return "–" if x is None else f"{hu(100 * x, d)}%"


def f2(x, d=2):
    return "–" if x is None else f"{hu(x, d)}"


def q3(q):
    return "–" if not q else ", ".join(f"{hu(v, 2)}" for v in q)


def comma(x):
    return f"{x:,}"


out = []

# ---------------- S10
rows = load("simulation_summary.json")["block_c"]["rows"]
out.append("**Supplementary Table S10. Block C, inconclusive-pilot rule** (2,000 pilots per row, base case otherwise, "
           "planned control pool \\(n_c=3{,}100\\)). \\(k\\) is the true magnitude in units of the control-pool floor. The rule "
           "recommends a quota when the pilot's bias-corrected squared magnitude exceeds the squared floor by more than 1.645 "
           "standard errors, declares the condition pool-limited when it falls more than 1.645 standard errors below, and is "
           "inconclusive otherwise. Pilots whose effect is not detected receive no call, so the 3 shares sum to less than 100% "
           "where such pilots occur. *Recommend (conservative)* is the share of pilots recommended with a finite conservative "
           "quota. *Met* is the share of recommended pilots whose realized root-mean-square angle at the quota is "
           "at most \\(1.05\\,\\theta_\\star\\), for the plug-in quota and for the conservative quota computed from the one-sided "
           "95% bounds of the squared magnitude and of the perpendicular-noise trace. The last column gives the 5th, 50th and "
           "95th percentiles of the conservative quota divided by the true quota (shown where the true quota is finite).\n")
out.append("| pilot cells per arm | covariance | \\(k\\) | recommend | pool-limited | inconclusive | met (plug-in) | recommend (conservative) | met (conservative) | conservative / true quota |")
out.append("|--:|:--|--:|--:|--:|--:|--:|--:|--:|:--|")
for r in rows:
    out.append(f"| {comma(r['n_pilot'])} | {'sample' if r['estimator'] == 'sample' else 'Ledoit–Wolf'} | {r['k_nominal']:g} | "
               f"{pct(r['rule_frac_recommend'])} | {pct(r['rule_frac_pool_limited'])} | {pct(r['rule_frac_inconclusive'])} | "
               f"{pct(r['rule_frac_target_met'])} | {pct(r['rule_cons_frac_recommend'])} | {pct(r['rule_cons_frac_target_met'])} | "
               f"{q3(r['rule_cons_n_over_true_q'])} |")
out.append("")

# ---------------- S11
ss = load("revision", "tahoe_split_sample.json")
out.append("**Supplementary Table S11. Split-sample law check with independent controls** (Tahoe-100M, single-plate conditions with "
           "a detectable pilot). For each condition the whole treated test third is referenced to the whole vehicle test third and "
           "its squared angle to the reference direction is compared with the prediction "
           "\\(\\operatorname{tr}(\\mathbf{P}\\boldsymbol{\\Sigma}\\mathbf{P})/m^2\\,(1/n_t+1/n_c)\\) from the pilot, after subtraction "
           "of the reference term. Rows are bins of the predicted angle, split by the pilot's verdict. The ratio is the mean "
           "realized over the mean predicted squared angle. The model column repeats the pipeline with Gaussian cells drawn from "
           "the atlas-pooled covariance, and its ratio falls below one at large predicted angles, where the small-angle "
           "expansion overstates the angle. Bins with fewer than 20 conditions are not shown.\n")
out.append("| pilot verdict | predicted angle | conditions | realized / predicted | model | realized angle \\(>\\theta_\\star\\) |")
out.append("|:--|:--|--:|--:|--:|--:|")
for b in ss["law_check_bins"]:
    lo, hi = b["pred_deg"]
    rng = f"{hu(lo, 0)}° to {hu(hi, 0)}°" if hi < 179 else f"above {hu(lo, 0)}°"
    out.append(f"| {b['pilot_regime']} | {rng} | {comma(b['n'])} | {hu(b['realized_over_predicted'], 2)} | "
               f"{hu(b['model_expected_ratio'], 2)} | {pct(b['frac_realized_above_theta'])} |")
out.append("")

# ---------------- S12
cp = load("revision", "tahoe_cross_plate.json")
out.append("**Supplementary Table S12. Cross-plate replicates in Tahoe-100M** (each direction against the DMSO_TF vehicle of its own "
           f"plate). {cp['combinations_on_multiple_plates']} of {comma(cp['drug_dose_combinations'])} drug–dose combinations were "
           "measured on more than one plate. The ratio is the observed squared angle between the two plates' directions divided by "
           "its expectation under sampling error in both estimates. *Beyond the 5% point* is the share of pairs whose angle exceeds "
           "the 95th percentile of a sampling-only null with 2,000 draws per pair. \\(\\rho^2\\) is the per-cell signal-to-noise "
           "ratio of the pooled condition. The row excluding adagrasib, the most repeated drug, is computed on detectable conditions.\n")
out.append("| subset | plate pairs | conditions | median angle | median ratio (10th–90th percentile) | beyond the 5% point |")
out.append("|:--|--:|--:|--:|--:|--:|")
lab = [("all pairs", cp["all_pairs"]), ("detectable conditions", cp["detectable_pairs"])]
RHO = {"rho2<0.3": "\\(\\rho^2<0.3\\)", "0.3<=rho2<1": "\\(0.3\\le\\rho^2<1\\)",
       "1<=rho2<3": "\\(1\\le\\rho^2<3\\)", "rho2>=3": "\\(\\rho^2\\ge3\\)"}
for k, v in cp["by_signal_to_noise"].items():
    lab.append((RHO[k], v))
lab.append(("excluding adagrasib", cp["excluding_most_repeated_drug"]))
for name, v in lab:
    lo, hi = v["ratio_p10_p90"]
    out.append(f"| {name} | {comma(v['pairs'])} | {comma(v['conditions'])} | {hu(v['median_obs_deg'], 1)}° | "
               f"{hu(v['median_ratio_obs_over_expected'], 1)} ({hu(lo, 2)}–{hu(hi, 1)}) | {hu(v['pct_p_below_0p05'], 1)}% |")
bp = cp["between_plate_component"]; dc = bp["decomposition"]
out.append("")
out.append(f"Between-plate covariance: \\(\\operatorname{{tr}}\\boldsymbol{{\\Omega}}={hu(bp['tr_omega'], 2)}\\) (95% bootstrap interval "
           f"{hu(bp['tr_omega_boot_95'][0], 2)} to {hu(bp['tr_omega_boot_95'][1], 2)}) against "
           f"\\(\\operatorname{{tr}}\\boldsymbol{{\\Sigma}}={hu(bp['tr_sigma'], 1)}\\), the sampling variance of a centroid of "
           f"{hu(bp['equivalent_cells'], 0)} cells. Over {dc['groups_plate_pair_line']} groups of a plate pair and line with at least "
           f"ten conditions, the part shared by all conditions of a group was {hu(dc['shared_component_tr'], 2)} per plate and the part "
           f"specific to each condition {hu(dc['condition_specific_tr'], 2)} (median {hu(dc['condition_specific_tr_median'], 2)}).\n")

# ---------------- S13
mo = load("revision", "tahoe_moa_targets.json")
t1, t3 = mo["targets"]["0.1"], mo["targets"]["0.3"]
out.append("**Supplementary Table S13. Mechanism-label neighbors at two angular targets** (Tahoe-100M, 5 µM, "
           f"{comma(mo['nodes'])} drug × line nodes, {mo['drugs']} drugs, {mo['labels']} fine mechanism labels shared by at least two "
           f"drugs, {mo['lines']} lines, {mo['reps']} subsamples per node). A node is sampled at its quota when that is finite and "
           "below its acquired depth, and at its acquired depth otherwise. *Top-1 hit* is the share of nodes whose nearest "
           "other-drug node in the same line carries the same label (mean over subsamples, with its standard deviation across the 50 subsamples). "
           f"At full depth the hit rate is {pct(mo['full_depth_top1_hit'])}, against {pct(mo['chance_top1']['mean'])} under label "
           f"permutation across drugs (95% range {pct(mo['chance_top1']['p2p5_p97p5'][0])} to {pct(mo['chance_top1']['p2p5_p97p5'][1])}).\n")
out.append("| target | resolved nodes | pool-limited nodes | treated cells used | top-1 hit, all nodes | top-1 hit, nodes resolved at 17.2° |")
out.append("|:--|--:|--:|--:|--:|--:|")
for th, t in (("5.7°", t1), ("17.2°", t3)):
    out.append(f"| {th} | {comma(t['nodes_resolved'])} | {comma(t['nodes_pool_limited'])} | {comma(t['treated_cells_used'])} | "
               f"{hu(t['top1_hit_all'][0], 3)} ({hu(t['top1_hit_all'][1], 3)}) | {hu(t['top1_hit_loose_resolved'][0], 3)} ({hu(t['top1_hit_loose_resolved'][1], 3)}) |")
out.append("")
out.append(f"At 5.7°, {comma(mo['tight_target_unresolved'])} nodes are unresolved. For {comma(mo['tight_target_fixable_by_larger_vehicle'])} "
           f"of them the acquired treated depth would suffice with a larger vehicle (median pool {comma(int(mo['vehicle_pool_needed_median']))} "
           f"cells against {comma(int(mo['vehicle_pool_actual_median']))} acquired, {hu(mo['vehicle_pool_fold_median'], 1)}-fold). "
           f"{comma(mo['tight_target_not_fixable_with_acquired_treated_depth'])} would need more treated cells than were acquired even "
           "with an unlimited vehicle.\n")

# ---------------- S14
hs = load("heldout_summary.json")
out.append("**Supplementary Table S14. Held-out slope ratio by signal-to-noise at the smallest test depth** (all groups with "
           "\\(N\\ge400\\)). \\(\\rho^2_{20}=\\rho^2/(1/20-1/N)\\) is the signal-to-noise ratio of a 20-cell subsample, the first depth "
           "of every grid. Each cell gives the median (10th to 90th percentile) and the number of groups.\n")
bins = ["\\(\\rho^2_{20}<3\\)", "3 to 10", "10 to 30", "30 to 100", "\\(\\ge100\\)"]
out.append("| dataset | " + " | ".join(bins) + " |")
out.append("|---|" + "--:|" * len(bins))
for r in hs["rows"]:
    cells = []
    for b in r["sensitivity_test_depth"]["ratio_by_rho2_test_bin"]:
        if b["n"] == 0:
            cells.append("–")
        elif b["n"] == 1:
            cells.append(f"{hu(b['median'], 2)}, 1")
        else:
            cells.append(f"{hu(b['median'], 2)} ({hu(b['p10'], 2)}–{hu(b['p90'], 2)}), {comma(b['n'])}")
    out.append(f"| {r['dataset']} | " + " | ".join(cells) + " |")
out.append("")

# ---------------- S15
out.append("**Supplementary Table S15. TRADE held-out test at two cell-count thresholds.** The signal-to-noise ratio is the per-cell "
           "\\(\\rho^2\\) of every other screen. Ratios are the realized over the predicted slope of \\(\\theta^2\\) on \\((1/n-1/N)\\). "
           "Strong knockdowns are those with full-depth \\(m>4\\). Spearman is the rank correlation between the slope deficit and "
           "\\(1/\\rho^2\\).\n")
out.append("| screen | threshold | groups | \\(n(\\rho^2\\ge3)\\) | median ratio (\\(\\rho^2\\ge3\\)) | median ratio (all) | strong knockdowns | median ratio (strong, \\(R^2\\)) | maximum \\(\\rho^2\\) | Spearman |")
out.append("|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
for line, nm in (("jurkat", "TRADE Jurkat"), ("hepg2", "TRADE HepG2")):
    d = load(f"trade_{line}_falsification.json")
    for key, thr in (("summary_N400", "400"), ("summary_N120", "120")):
        s = d[key]
        out.append(f"| {nm} | {thr} | {comma(s['n_knockdowns_tested'])} | {s['n_in_regime']} | {f2(s['median_ratio_in_regime'])} | "
                   f"{f2(s['median_ratio_all'])} | {s['n_strong']} | {f2(s['median_ratio_strong'])} ({f2(s['median_r2_strong'], 3)}) | "
                   f"{hu(s['max_rho2'], 1)} | {hu(s['spearman_deficit_vs_inv_rho2'], 2)} |")
out.append("")

path = os.path.join(FX, "revision", "tables_S10_S15.md")
open(path, "w", encoding="utf-8").write("\n".join(out))
print("wrote", os.path.relpath(path))
