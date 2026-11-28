"""m2 — E-optimality scale-up: paired cross-geometry criteria comparison (R2 Methods-M2).

Frozen design (EXPERIMENT_PROTOCOL_FREEZE.md §C):
- Part A (pool scale-up): the archived 11-primitive redundant scene
  (experiments.make_redundant_scene, verbatim) with the SAME per-criterion
  selections as E2b, extended from 10 to 210 paired trials: per-trial
  rng = default_rng(RNG_SEED+800+s), s in 0..209 (original 10 retained;
  200 NEW). Success: rot<1.0 deg AND trans<0.05 (E2b criterion, verbatim).
  Paired per trial index across criteria -> exact McNemar / paired diff CI.
- Part B (cross-geometry): 30 Fusion360 designs x 3 conditions (m1 SYN_COND)
  x 30 seeds; per input, SHARED init (PCA-24 + light ICP) reused across the
  8 criterion arms (e/d/a/trace/area/cond/random/all -> target_size=8,
  min_features=5, per-input rng for guide + selection). Success: symmetry-free
  RRE<1 deg AND TTE<0.005*D (M1 synthetic criterion). Design-clustered
  reporting (design = independent unit), NOT pooled-by-trial.
- Never overwrites: results/m2_pool_<tag>.json / m2_cad_<tag>.json.
Usage:
  python m2_criteria.py --part pool --trials 210
  python m2_criteria.py --part cad --designs 0-29 --seeds 30
"""
import os, sys, json, time, argparse

import numpy as np
import open3d as o3d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import experiments as X
import e8_print_scans as E
import e6_auto as A
import e8e_bench as B
import e4p_parsed_study as P
from solver import register, estimate_normals
from selection import greedy_select
from m1_sensitivity import (DESIGNS, SYN_COND, M1_SEED0, synth_scan_fixed_keep,
                             coarse_init_scaled, atomic_dump)

CRITERIA = ["e", "d", "a", "trace", "area", "cond", "all"]
OUTDIR = os.path.join(HERE, "results")


def unique_out(path):
    n = 0
    while os.path.exists(path):
        n += 1
        base, ext = os.path.splitext(path)
        path = f"{base}.{int(time.time())}.{n}{ext}"
    return path


def run_pool(n_trials, out):
    feats = X.make_redundant_scene()
    rng = np.random.default_rng(X.RNG_SEED)
    guide = [f.generate_points(400, extent=X.EXTENT, rng=rng) for f in feats]
    selmap = {}
    for crit in CRITERIA:
        selmap[crit] = [feats[i] for i in greedy_select(feats, guide, criterion=crit,
                                                        target_size=6, min_features=4, rng=rng)]
    res = {"protocol": dict(run_id=int(os.environ.get("M1_RUN_EPOCH", int(time.time()) * 10000000 + os.getpid())), part="pool", scene="experiments.make_redundant_scene (11 prims)",
                            selections={c: sorted(int(feats.index(f)) for f in v)
                                        for c, v in selmap.items()},
                            trials=n_trials, pairing="per-trial rng=RNG_SEED+800+s, identical across criteria",
                            success="rot<1.0 AND trans<0.05 (E2b verbatim)",
                            pairing_note="the 7 deterministic criteria share each trial's input; "
                                         "random reselects its subset per trial from rng=RNG_SEED+880+s "
                                         "(archived E2b convention) so its input stream differs — "
                                         "reproduce-comparable, not matched-input",
                            note="trials 0-9 = archived E2b; 10+ are NEW"),
           "rows": []}
    for s in range(n_trials):
        row = dict(trial=s)
        for crit, sub in selmap.items():
            r = np.random.default_rng(X.RNG_SEED + 800 + s)   # fresh per (crit, s): E2b parity
            try:
                re, te, dt = X._trial(sub, feats, r, rot_deg=3.0, trans=0.2)
                row[crit] = dict(rot=re, trans=te, time_s=dt,
                                 success=bool(re < 1.0 and te < 0.05))
            except Exception as ex:
                row[crit] = dict(error=repr(ex)[:120])
        rr = np.random.default_rng(X.RNG_SEED + 880 + s)
        selr = greedy_select(feats, guide, criterion="random", target_size=6, rng=rr)
        try:
            t0 = time.perf_counter()
            re, te, _ = X._trial([feats[i] for i in selr], feats, rr, rot_deg=3.0, trans=0.2)
            row["random"] = dict(rot=re, trans=te, time_s=time.perf_counter() - t0,
                                 success=bool(re < 1.0 and te < 0.05),
                                 subset=sorted(int(i) for i in selr))
        except Exception as ex:
            row["random"] = dict(error=repr(ex)[:120], subset=sorted(int(i) for i in selr))
        res["rows"].append(row)
        if s % 20 == 0 or s == n_trials - 1:
            atomic_dump(res, out)
            ks = {c: sum(1 for rr in res["rows"] if c in rr and rr[c].get("success"))
                  for c in CRITERIA + ["random"]}
            print(f"trial {s}: {ks}", flush=True)
    atomic_dump(res, out)
    return out


def run_cad(didx, n_seeds, out):
    res = {"protocol": dict(run_id=int(os.environ.get("M1_RUN_EPOCH", int(time.time()) * 10000000 + os.getpid())), part="cad", designs=len(didx), seeds=n_seeds,
                            input_parity="identical preparation to m1 synthetic arm: "
                                         "synth_scan_fixed_keep + coarse_init_scaled + "
                                         f"default_rng({M1_SEED0}+100000+di*1000+ci*100+tr)",
                            sel_rng="default_rng(seed+500000) per input x criterion",
                            conditions=[c[0] for c in SYN_COND],
                            criteria=CRITERIA + ["random"],
                            success="RRE<1deg AND TTE<0.005*D raw (asymmetric designs)",
                            pairing="shared init per input across criteria; design = independent unit"),
           "inputs": {}}
    for di in didx:
        rec = DESIGNS[di]
        part = A.load_parsed_part(rec["path"])
        part["_scan_pts"], part["_scan_nrms"] = A.support_cloud(part)
        part["_scan_nrms"] = estimate_normals(part["_scan_pts"], radius=0.02 * part["D"], max_nn=30)
        tcad = A.TrimmedCAD(part)
        D = tcad.D
        ev = o3d.geometry.PointCloud()
        ev.points = o3d.utility.Vector3dVector(tcad.pts)
        tgt = ev.voxel_down_sample(max(0.3, 0.02 * D))
        tgt.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=0.12 * D, max_nn=30))
        reg_kw = dict(B.GEO_REG, k_huber=0.012 * D, init_radius=0.02 * D)
        for ci, (clab, cc) in enumerate(SYN_COND):
            for tr in range(n_seeds):
                rng = np.random.default_rng(M1_SEED0 + 100000 + di * 1000 + ci * 100 + tr)
                src, T_gt, _nk, _nt = synth_scan_fixed_keep(
                    tcad, rng, cc["keep"], cc["sig"], outliers=cc["outliers"])
                if len(src) < 200:
                    res["inputs"].setdefault(f"d{di}_{clab}_t{tr}",
                                             dict(skipped=f"len(src)={len(src)}<200"))
                    continue
                w = o3d.geometry.PointCloud()
                w.points = o3d.utility.Vector3dVector(src)
                w.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=0.02 * D, max_nn=30))
                pts, nrm = np.asarray(w.points), np.asarray(w.normals)
                nrm = nrm / np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-9)
                t0 = time.perf_counter()
                T0 = coarse_init_scaled(w, tgt, w.voxel_down_sample(0.02 * D),
                                        tgt.voxel_down_sample(0.02 * D), D)
                init_rt = time.perf_counter() - t0
                guides = [m["pts"][np.random.default_rng(1).choice(len(m["pts"]), min(200, len(m["pts"])), replace=False)]
                          for m in part["supports"]]
                tag = f"d{di}_{clab}_t{tr}"
                rec_in = res["inputs"].setdefault(tag, dict(init=dict(runtime_s=init_rt, **E.p2m(pts, T0, ev)),
                                                            criteria={}))
                T_exp = np.linalg.inv(T_gt)
                for crit in CRITERIA + ["random"]:
                    input_seed = M1_SEED0 + 100000 + di * 1000 + ci * 100 + tr
                    selrng = np.random.default_rng(input_seed + 500000)
                    sel = greedy_select(tcad.feats, guides, criterion=crit, target_size=8,
                                        min_features=5, rng=selrng)
                    feats_c = [tcad.feats[j] for j in sel]
                    t0 = time.perf_counter(); tc0 = time.process_time()
                    try:
                        Tm, _ = register(pts, nrm, feats_c, init_T=T0.copy(), **reg_kw)
                        rre, tte = B.pose_err_sym(Tm, T_exp, [np.eye(4)])
                        rec_in["criteria"][crit] = dict(
                            runtime_s=time.perf_counter() - t0,
                            cpu_s=time.process_time() - tc0, rre_deg=rre, tte_mm=tte,
                            n_feats=len(feats_c),
                            success=bool(rre < 1.0 and tte < 0.005 * D))
                    except Exception as ex:
                        rec_in["criteria"][crit] = dict(error=repr(ex)[:120], n_feats=len(feats_c))
                atomic_dump(res, out)
        print(f"[D {rec['design']}] done", flush=True)
    atomic_dump(res, out)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["pool", "cad"], required=True)
    ap.add_argument("--trials", type=int, default=210)
    ap.add_argument("--designs", default="0-29")
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--shardtag", default="")
    a = ap.parse_args()

    def parse_idx(spec, lo, hi):
        out = []
        for tok in spec.split(","):
            if "-" in tok:
                x, y = tok.split("-"); out += list(range(int(x), int(y) + 1))
            elif tok:
                out.append(int(tok))
        return [i for i in out if lo <= i <= hi]

    os.makedirs(OUTDIR, exist_ok=True)
    tag = a.shardtag or (str(a.trials) if a.part == "pool"
                         else a.designs.replace(",", "").replace("-", "to"))
    out = unique_out(os.path.join(OUTDIR, f"m2_{a.part}_{tag}.json"))
    if a.part == "pool":
        run_pool(a.trials, out)
    else:
        run_cad(parse_idx(a.designs, 0, len(DESIGNS) - 1), a.seeds, out)
    print("saved", out)


if __name__ == "__main__":
    main()
