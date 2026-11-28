"""e8r_report — nested aggregation of e8r re-acquisition results vs e8e development reference.

Statistical unit: part -> acquisition -> computational trial (15x10 is NOT 150
independent physical samples). Reports:
  1. Per acquisition: unperturbed p2m + per-arm success k/n, pooled median.
  2. Per part (across its test acquisitions): per-arm success per acq + total;
     vs e8e dev (same part, same seeds -> paired per trial index).
  3. Pooled: per-arm trial-level success; acquisition-level COMPLETE success
     counts (all expected-n trials successful) with Wilson 95% CI (unit=acquisition).
Guards: refuses mock-dev (SMOKE) sources unless --allow-mock; an explicit
--src that does not exist is a hard error (no silent fallback).
Never overwrites: collision-proof suffix loop.
Usage: python e8r_report.py [--src e8r_reacq.json] [--dev e8e_bench.1788642147.json]
                           [--allow-mock] [--out report.md]
"""
import os, sys, json, glob, math, re, argparse, time

HERE = os.path.dirname(os.path.abspath(__file__))
ARMS = ["icp_p2p", "icp_p2plane", "gicp", "trimmed_icp",
        "geop2e_e8", "geop2e_all", "geop2e_cal_oracle"]
DEV_DEFAULT = os.path.join(HERE, "results", "e8e_bench.1788642147.json")
SI2P = {1: "P1", 2: "P2", 3: "P4", 4: "P5", 5: "P3"}   # e8e scan idx -> P tag


def wilson(k, n, z=1.959963985):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def med(xs):
    xs = sorted(xs)
    n = len(xs)
    if n == 0:
        return float("nan")
    return xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def unique_path(p):
    if not os.path.exists(p):
        return p
    base, ext = os.path.splitext(p)
    i = 1
    while True:
        q = f"{base}.{int(time.time())}.{i}{ext or '.md'}"
        if not os.path.exists(q):
            return q
        i += 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="")
    ap.add_argument("--dev", default=DEV_DEFAULT)
    ap.add_argument("--allow-mock", action="store_true")
    ap.add_argument("--out", default="")
    a = ap.parse_args()

    if a.src:
        if not os.path.exists(a.src):
            sys.exit(f"ERROR: explicit --src not found: {a.src} (no fallback)")
        src = a.src
    else:
        cands = sorted(glob.glob(os.path.join(HERE, "results", "e8r_reacq*.json")),
                       key=os.path.getmtime)
        if not cands:
            sys.exit("no e8r_reacq*.json found")
        src = cands[-1]
    res = json.load(open(src))
    proto = res.get("protocol", {})
    is_mock = bool(proto.get("mock_dev")) or "SMOKE" in str(proto.get("role", ""))
    has_acq0 = any(re.search(r"_acq0($|_)", k) for k in res.get("acquisitions", {}))
    if (is_mock or has_acq0) and not a.allow_mock:
        sys.exit(f"ERROR: {os.path.basename(src)} is a MOCK-DEV/SMOKE run (or contains acq0 "
                 "development sessions) — refusing to report as test results "
                 "(use --allow-mock to explicitly request a SMOKE-labeled report)")
    exp_n = res.get("protocol", {}).get("expected_n_trials", 10)
    dev = json.load(open(a.dev)) if os.path.exists(a.dev) else None
    acqs = res["acquisitions"]
    if not acqs:
        sys.exit("source has no acquisitions")

    banner = "⚠ SMOKE / DEVELOPMENT-DATA REPORT — NOT TEST RESULTS ⚠" if is_mock else ""
    lines = [f"# e8r re-acquisition report — source `{os.path.basename(src)}`"]
    if banner:
        lines += ["", f"# {banner}", "",
                  "- this source ran on DEVELOPMENT scans with --allow-mock; "
                  "every table below is smoke-validation only"]
    lines += ["", f"- statistical unit: part -> acquisition -> computational trial (nested)",
              f"- expected trials per acquisition: {exp_n}", ""]

    lines += ["## 1. Per acquisition", "",
              "| P/acq | ref p2m med | unpert med (cal arm) | arm success k/n (pooled p2m med mm) |",
              "|---|---|---|---|"]
    for key, ac in sorted(acqs.items()):
        unp = ac.get("unperturbed") or {}
        cal_unp = unp.get("geop2e_cal_oracle", {})
        cells = []
        for arm in ARMS:
            if not ac["trials"] or arm not in ac["trials"][0]:
                continue
            ks = sum(1 for t in ac["trials"] if t[arm]["success"])
            cells.append(f"{arm} {ks}/{len(ac['trials'])} "
                         f"({med(t[arm]['median'] for t in ac['trials']):.3f})")
        lines.append(f"| {key} | {ac['ref_p2m']['median']:.3f} | "
                     f"{cal_unp.get('median', float('nan')):.3f} | {'; '.join(cells)} |")

    lines += ["", "## 2. Per part (test acquisitions vs e8e development)", "",
              "| P | #test acqs | arm | test success (per acq, total) | dev success/n | dev pooled med |",
              "|---|---|---|---|---|---|"]
    by_part = {}
    for key, ac in acqs.items():
        by_part.setdefault(ac["ptag"], []).append(ac)
    dev_by_p = {}
    if dev:
        for scan, pa in dev["parts"].items():
            dev_by_p[SI2P[int(scan.replace("scan", ""))]] = pa
    for p, lst in sorted(by_part.items()):
        for arm in ARMS:
            if not lst[0]["trials"] or arm not in lst[0]["trials"][0]:
                continue
            per, tot_k, tot_n = [], 0, 0
            for ac in lst:
                ks = sum(1 for t in ac["trials"] if t[arm]["success"])
                per.append(f"{ks}/{len(ac['trials'])}")
                tot_k += ks
                tot_n += len(ac["trials"])
            dcell, dmed = "—", ""
            if p in dev_by_p:
                dtr = dev_by_p[p]["trials"]
                if dtr and arm in dtr[0]:
                    kd = sum(1 for t in dtr if t[arm]["success"])
                    dcell = f"{kd}/{len(dtr)}"   # actual dev n (10 in canonical e8e)
                    dmed = f"{med(t[arm]['median'] for t in dtr):.3f}"
            lines.append(f"| {p} | {len(lst)} | {arm} | {' / '.join(per)} "
                         f"(tot {tot_k}/{tot_n}) | {dcell} | {dmed} |")

    lines += ["", "## 3. Pooled (all test acquisitions)", "",
              f"| arm | trial-level success | COMPLETE acquisitions ({exp_n}/{exp_n}) | "
              "Wilson 95% CI (unit=complete acquisition) |",
              "|---|---|---|---|"]
    for arm in ARMS:
        if not any(ac["trials"] and arm in ac["trials"][0] for ac in acqs.values()):
            continue
        k = sum(1 for ac in acqs.values() for t in ac["trials"] if t[arm]["success"])
        n_trials = sum(len(ac["trials"]) for ac in acqs.values())
        complete = sum(1 for ac in acqs.values()
                       if len(ac["trials"]) == exp_n
                       and all(t[arm]["success"] for t in ac["trials"]))
        n_complete = sum(1 for ac in acqs.values() if len(ac["trials"]) == exp_n)
        if n_complete:
            lo, hi = wilson(complete, n_complete)
            ci = f"[{lo:.3f}, {hi:.3f}]"
        else:
            ci = "— (no complete acquisition)"
        lines.append(f"| {arm} | {k}/{n_trials} | {complete}/{n_complete} | {ci} |")
    lines += ["", "_Nested structure: trial-level counts overstate independent evidence; "
              "the acquisition-level Wilson CI (complete acquisitions only) is the honest "
              "summary. Dev-vs-test pairing holds per trial index (same per-part seeds)._"]

    out = a.out or os.path.join(
        HERE, "results", f"e8r_report_{os.path.basename(src).replace('.json','')}.md")
    out = unique_path(out)
    open(out, "w").write("\n".join(lines))
    print("saved", out)


if __name__ == "__main__":
    main()
