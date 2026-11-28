"""m1_report — aggregate m1_sensitivity shards into the robustness readout (R2 M1).

Reads all results/m1_sens_*.json, applies the pre-frozen robustness criterion,
and writes results/m1_report_<tag>.md. Batch-gate round-3 semantics:
- cohort: per arm, ONLY the max run_id's shards are loaded and MERGED (tags are
  disjoint across shards); cohort header recorded in the report body;
- per (arm, condition, profile): default vs each setting on the SAME eligible
  paired intersection; unpaired/error accounting for BOTH sides;
- paired inference: exact McNemar (Holm-adjusted across settings within the
  block), cluster bootstrap 95% CI for the paired success delta (clusters =
  part for physical, design for synthetic), Clopper-Pearson one-sided 95%
  upper bound on the default-ok->setting-fail loss rate;
- verdict (pre-frozen): 'supports stability' requires (a) paired delta point
  >= -5 pp, (b) paired median-delta p50 <= max(0.02 mm, 20% of the PAIRED
  default median), (c) CP upper bound on loss <= 5 pp. Point-only compliance
  = 'compatible, underpowered'; outside = 'sensitive'.
Usage: python m1_report.py [--glob 'm1_sens_*.json'] [--out report.md]
"""
import os, sys, json, glob, math, argparse, time
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(HERE, "results")
PHYS_CONDS = ("intact", "crop50", "crop30")
SYN_CONDS = ("full", "crop50_noise", "occl30")


def wilson(k, n, z=1.959963985):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def clopper_pearson_upper(k, n, alpha=0.05):
    if n == 0:
        return float("nan")
    from scipy.stats import beta
    return float(beta.ppf(1 - alpha, k + 1, n - k)) if k < n else 1.0


def holm(pvals):
    m = len(pvals)
    idx = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    run = 0.0
    for rank, i in enumerate(idx):
        run = max(run, (m - rank) * pvals[i])
        adj[i] = min(1.0, run)
    return adj


def med(xs):
    xs = sorted(x for x in xs if x is not None and x == x)
    n = len(xs)
    return float("nan") if not n else (xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2]))


def mcnemar_exact(b, c):
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    tail = sum(comb(n, i) for i in range(0, k + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def unique_out(p):
    if not os.path.exists(p):
        return p
    base, ext = os.path.splitext(p)
    i = 1
    while True:
        q = f"{base}.{int(time.time())}.{i}{ext or '.md'}"
        if not os.path.exists(q):
            return q
        i += 1


def load_shards(pat):
    """Cohort isolation with shard MERGE: per arm take the max run_id, then
    UNION every shard file of that run_id (tags are disjoint across shards).
    Duplicate tags resolve by file mtime; older run_ids never mix in."""
    import collections
    per_run = collections.defaultdict(list)
    for f in glob.glob(os.path.join(OUTDIR, pat)):
        d = json.load(open(f))
        per_run[(d["protocol"]["arm"], d["protocol"].get("run_id", 0))].append(
            (os.path.getmtime(f), f, d))
    inputs, arms, cohort = {}, set(), {}
    for arm in {a for a, _ in per_run}:
        rid_max = max(r for a, r in per_run if a == arm)
        files = sorted(per_run[(arm, rid_max)])
        seen = {}
        for mt, f, d in files:
            for tag in d.get("inputs", {}):
                if tag not in seen or mt > seen[tag][0]:
                    seen[tag] = (mt, d["inputs"][tag])
        for tag, (_, rec) in seen.items():
            inputs[(arm, tag)] = rec
        arms.add(arm)
        cohort[arm] = dict(run_id=rid_max, n_shards=len(files), n_inputs=len(seen))
    return inputs, arms, cohort


def cell_ok(cell, arm):
    """Frozen criterion per arm: physical = geometric p2m; synthetic = pose.
    None = error/skip cell (excluded from stats, counted separately)."""
    if "error" in cell or "skipped" in cell:
        return None
    key = "geo_success" if arm == "physical" else "pose_success"
    if key not in cell:
        raise KeyError(f"arm {arm} cell missing {key}: {sorted(cell)}")
    return bool(cell[key])


def cluster_of(tag):
    return tag.split("_", 1)[0]


def cluster_bootstrap_ci(pairs, clusters, n_boot=1000, seed=20261105):
    """Percentile bootstrap of the paired success delta, resampling CLUSTERS."""
    import numpy as np
    by_c = {}
    for (t, d_ok, v_ok) in pairs:
        by_c.setdefault(clusters[t], []).append((d_ok, v_ok))
    keys = sorted(by_c)
    rng = np.random.default_rng(seed)
    deltas = []
    for _ in range(n_boot):
        sel = rng.integers(len(keys), size=len(keys))
        dd = [x for i in sel for x in by_c[keys[i]]]
        if not dd:
            continue
        d_ok = sum(1 for a, _ in dd if a)
        v_ok = sum(1 for _, b in dd if b)
        deltas.append((v_ok - d_ok) / len(dd))
    q = np.nanpercentile(deltas, [2.5, 97.5])
    return float(q[0]), float(q[1])


def cond_of(tag):
    import re
    m = re.match(r"^(?:si\d+|d\d+)_(.+)_t\d+$", tag)
    if not m or (m.group(1) not in PHYS_CONDS and m.group(1) not in SYN_CONDS):
        raise ValueError(f"unparseable condition in tag {tag!r}")
    return m.group(1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glob", default="m1_sens_*.json")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    inputs, arms, cohort = load_shards(a.glob)
    if not inputs:
        sys.exit(f"no shards matching {a.glob}")
    print("cohort:", json.dumps(cohort, sort_keys=True))

    cells = {}
    cellless = {}          # (arm, cond) -> inputs that produced NO metric cells
    for (arm, tag), rec in inputs.items():
        cond = cond_of(tag)
        if not any(isinstance(c, dict) and ("|" in k) for k, c in rec.items()):
            cellless.setdefault((arm, cond), []).append(tag)
        for key, cell in rec.items():
            if key in ("_settings", "init", "n_pts", "realized_retention",
                       "lambda_min_selected", "kappa_selected", "eval_note") \
                    or not isinstance(cell, dict):
                continue
            prof, sname = key.split("|", 1)
            cells.setdefault((arm, cond, prof, sname), []).append(
                (tag, cell_ok(cell, arm), cell.get("median")))

    cnote = " | ".join(f"arm {arm}: run_id={c['run_id']} shards={c['n_shards']} "
                       f"inputs={c['n_inputs']}" for arm, c in sorted(cohort.items()))
    lines = ["# M1 sensitivity readout (pre-frozen criterion)",
             f"cohort: {cnote}", "",
             "- paired endpoints on the SAME eligible intersection; McNemar Holm-adjusted "
             "within block; cluster bootstrap CI (part/design clusters); CP95 upper bound "
             "on loss (verdict gate, not a Wilson-overlap heuristic)",
             "- verdict: supports stability requires delta >= -5pp AND paired median p50 "
             "within tolerance AND CP95 loss upper <= 5pp", ""]
    for arm in sorted(arms):
        role_note = ("single-acquisition development profiles (physical scans)"
                     if arm == "physical" else "Fusion360 synthetic gallery")
        lines.append(f"\n## arm = {arm} — {role_note}\n")
        for cond in sorted({k[1] for k in cells if k[0] == arm} |
                           {c for (a, c) in cellless if a == arm}):
            gone = cellless.get((arm, cond), [])
            if gone:
                lines.append(f"\n### {cond} — {len(gone)} input(s) produced NO metric cells "
                             f"(all error/skipped): {', '.join(sorted(gone)[:6])}"
                             f"{' …' if len(gone) > 6 else ''}")
            for prof in sorted({k[2] for k in cells if k[0] == arm and k[1] == cond}):
                sub = {k[3]: v for k, v in cells.items()
                       if k[0] == arm and k[1] == cond and k[2] == prof}
                if "default" not in sub:
                    continue
                ddef = [(t, ok, m) for t, ok, m in sub["default"] if ok is not None]
                d_err = len(sub["default"]) - len(ddef)
                n_row_err = sum(1 for (aa, tt) in inputs if aa == arm
                                and cond_of(tt) == cond
                                and "input_error" in inputs[(aa, tt)])
                n_skip = sum(1 for (aa, tt) in inputs if aa == arm
                             and cond_of(tt) == cond
                             and "skipped" in inputs[(aa, tt)])
                if not ddef:
                    lines.append(f"\n### {cond} / `{prof}` — NO valid default cells "
                                 f"({d_err} cell errors, {n_row_err} input_errors, "
                                 f"{n_skip} skipped rows); section skipped")
                    continue
                d_ok = sum(1 for _, ok, _ in ddef if ok)
                d_med = med(m for _, _, m in ddef)
                lo, hi = wilson(d_ok, len(ddef))
                dmap = {t: ok for t, ok, _ in ddef}
                dmeds = {t: m for t, _, m in ddef}
                stats = {}
                for sname, v in sub.items():
                    if sname == "default":
                        continue
                    vmap0 = {t: ok for t, ok, _ in v if ok is not None}
                    common = [t for t in vmap0 if t in dmap]
                    b = sum(1 for t in common if dmap[t] and not vmap0[t])
                    c_ = sum(1 for t in common if not dmap[t] and vmap0[t])
                    stats[sname] = dict(b=b, c=c_, common=common, vmap0=vmap0,
                                        n_v=len(v), n_err=len(v) - len(vmap0))
                padj = holm([mcnemar_exact(st["b"], st["c"]) for st in stats.values()]) \
                    if stats else []
                adjmap = dict(zip(stats.keys(), padj))
                lines.append(f"\n### {cond} / profile `{prof}` — default: "
                             f"{d_ok}/{len(ddef)} valid (Wilson [{lo:.3f},{hi:.3f}]), "
                             f"med {d_med:.4f} mm, default-errors {d_err}, "
                             f"input_errors {n_row_err}, skipped {n_skip}\n")
                lines.append("| setting | paired ok/n | d.pp (95% cluster CI) | flips d/u | "
                             "McNemar p (Holm) | CP95 loss upper | med p50 delta | verdict |")
                lines.append("|---|---|---|---|---|---|---|---|")
                for sname, st in sorted(stats.items()):
                    common = st["common"]
                    n_c = len(common)
                    if not n_c:
                        n_def_only = len(ddef)          # no common pair at all
                        n_var_only = len(st["vmap0"])
                        lines.append(f"| {sname} | — | — | — | — | — | — | no paired inputs "
                                     f"[{st['n_err']} err, {n_def_only} default-only, "
                                     f"{n_var_only} variant-only] |")
                        continue
                    d_ok_c = sum(1 for t in common if dmap[t])
                    ok_c = sum(1 for t in common if st["vmap0"][t])
                    dpp = 100 * ((ok_c - d_ok_c) / n_c)
                    vmeds = {t: m for t, ok, m in sub[sname] if ok is not None}
                    dm = [vmeds[t] - dmeds[t] for t in common if t in vmeds and t in dmeds]
                    m_delta = med(dm) if dm else float("nan")
                    d_med_paired = med(dmeds[t] for t in common if t in dmeds)
                    v_med = med(vmeds[t] for t in common if t in vmeds)
                    ci = cluster_bootstrap_ci(
                        [(t, dmap[t], st["vmap0"][t]) for t in common],
                        {t: cluster_of(t) for t in common})
                    cp95 = clopper_pearson_upper(st["b"], n_c)
                    tol = max(0.02, 0.2 * abs(d_med_paired)) if d_med_paired == d_med_paired \
                        else float("inf")
                    stable = (dpp >= -5) and (m_delta == m_delta and m_delta <= tol)
                    conclusive = stable and cp95 <= 0.05
                    verdict = ("supports stability" if conclusive else
                               "compatible, underpowered" if stable else "sensitive")
                    n_unpaired = (len(ddef) - n_c) + (len(st["vmap0"]) - n_c)
                    if st["n_err"] or n_unpaired:
                        verdict += f" [{st['n_err']} err, {n_unpaired} unpaired]"
                    lines.append(
                        f"| {sname} | {ok_c}/{n_c} | {dpp:+.1f} "
                        f"([{100*ci[0]:+.1f},{100*ci[1]:+.1f}]) | {st['b']}/{st['c']} | "
                        f"{adjmap[sname]:.3f} | {cp95:.3f} | {m_delta:+.4f} "
                        f"(v-med {v_med:.4f}) | {verdict} |")
    out = a.out or os.path.join(OUTDIR, "m1_report.md")
    out = unique_out(out)
    with open(out, "w") as f:
        f.write("\n".join(lines))
        f.write(f"\n\ncohort provenance: {json.dumps(cohort, sort_keys=True)}\n")
    print("saved", out)


if __name__ == "__main__":
    main()
