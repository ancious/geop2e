"""m1 — six-parameter sensitivity sweep (R2 round-2, Methods-M1).

Frozen design (EXPERIMENT_PROTOCOL_FREEZE.md §B; GPT strategy §3):
- 25 settings = 17 OFAT (4 params x 4 non-default multipliers + shared default)
  + 8 interaction cells (r x theta, delta x mu). Multipliers act on
  arm-specific ANCHORS: physical common-all r0=3.0 mm / 30 deg / 0.012*ext /
  1e-3; physical CALIB arm anchors = frozen per-part e8e CALIB values;
  synthetic arm anchors = production defaults with D-scaled Huber.
- Physical arm: 5 original scans (DEVELOPMENT data, labeled as such) x 3
  conditions {intact, crop keep 50%, crop keep 30%} x 30 NEW seeds
  (M1_SEED0=20261101 + si*1000 + ci*100 + tr; NOT paired to e8e) x
  25 settings x 2 profiles (common-all, frozen CALIB). Per-part T_ref +
  symmetry group recomputed exactly as e8e (deterministic on same scans).
- Synthetic arm: 30 Fusion360 designs (m1_designs.json; named honestly, NOT
  ABC) x 3 conditions {full low-noise keep=1.0 sigma=5e-4*D;
  crop keep=0.5 sigma=2e-3*D outliers=0.10 (noise+contamination);
  severe occlusion keep=0.3 sigma=5e-4*D} x 30 seeds x 25 settings x 1
  profile (E-opt-8 production selection). synth_scan from e4p (verbatim).
- SHARED per input: perturbed(+cropped) cloud, 3 mm (physical) / 0.02D
  (synthetic) downsample, and coarse init are computed ONCE and reused across
  all settings (the single biggest cost saver; ~25x).
- Metrics per (input, profile, setting): runtime, p2m median/p95 vs full CAD
  cloud, physical both criteria (e8e pose RRE<0.5deg & TTE<0.5mm sym-aware;
  e8h geometric med<0.5 & p95<2.0); synthetic RRE<1deg & TTE<0.005*D (raw,
  designs treated as asymmetric). Persist raw values; NEVER rounded criteria.
- Robustness readout (pre-frozen): success drop <=5 pp and median increase
  <= max(0.02 mm, 20% of default) inside the core window = "supports
  stability"; point-estimate-only = "compatible but underpowered".
- Parallelism: --part / --design indices shard the work; run 8-16 processes
  (one per shard); OMP threads pinned to 1 by launcher.
- Never overwrites: results/m1_sens_<arm>_<shardtag>.json.
Usage:
  python m1_sensitivity.py --arm physical --parts 1,2            (shard)
  python m1_sensitivity.py --arm synthetic --designs 0-9
  python m1_sensitivity.py --arm physical --parts 1 --seeds 3 --settings default   (pilot)
"""
import os, sys, json, time, argparse


def atomic_dump(obj, path):
    tmp = f"{path}.tmp{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(obj, f, default=float, indent=1)
    os.replace(tmp, path)

import numpy as np
import open3d as o3d
from scipy.spatial.transform import Rotation as Rot

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import e8_print_scans as E
import e6_auto as A
import e8e_bench as B
import e4p_parsed_study as P
from solver import register
from selection import greedy_select, primitive_info, spectral

M1_SEED0 = 20261101
SETTINGS = json.load(open(os.path.join(HERE, "m1_settings.json")))["settings"]
DESIGNS = json.load(open(os.path.join(HERE, "m1_designs.json")))["designs"]
PHYS_COND = [("intact", None), ("crop50", 0.5), ("crop30", 0.7)]   # (label, keep-quantile)
SYN_COND = [("full", dict(keep=1.0, sig=5e-4, outliers=0.0)),
            ("crop50_noise", dict(keep=0.5, sig=2e-3, outliers=0.10)),
            ("occl30", dict(keep=0.3, sig=5e-4, outliers=0.0))]
N_SEEDS = 30
OUTDIR = os.path.join(HERE, "results")


def coarse_init_scaled(src_work, tgt, src_ds, tgt_ds, D):
    """D-scaled coarse init for the synthetic arm (e8e ratios x D/148mm):
    light ICP thr=10mm@148 -> 0.068D; prog ICP (15,5,2)mm@148 -> (0.101,0.034,0.014)D.
    (Pre-gate fix: absolute-mm thresholds are 4.5-7x oversized for D=20-33mm designs.)"""
    s3 = np.asarray(src_ds.points)
    best = None
    for T0 in B.pca24(s3, np.asarray(tgt_ds.points)):
        Tl = B.light_icp(src_ds, tgt_ds, T0, thr=0.068 * D)
        q = o3d.geometry.PointCloud()
        q.points = o3d.utility.Vector3dVector(s3 @ Tl[:3, :3].T + Tl[:3, 3])
        med = float(np.median(np.asarray(q.compute_point_cloud_distance(tgt_ds))))
        if best is None or med < best[1]:
            best = (Tl, med)
    return E.prog_icp(src_work, tgt, best[0], (0.101 * D, 0.034 * D, 0.014 * D))


def synth_scan_fixed_keep(tcad, rng, keep, sigma_frac, outliers=0.0):
    """e4p.synth_scan with DETERMINISTIC crop side: keep the LOWER proj side
    (proj < quantile(keep)) ∩ visibility. `keep` is the half-space quantile;
    realized retention after the visibility mask is recorded per input by the
    caller (pre-gate fixes: e4p's random side flip; retention != keep claim)."""
    pts, nrm = tcad.part["_scan_pts"], tcad.part["_scan_nrms"]
    v = rng.normal(size=3); v /= np.linalg.norm(v)
    vis = (nrm @ v) < 0.1
    if keep < 1.0:
        ax = rng.normal(size=3); ax /= np.linalg.norm(ax)
        proj = pts @ ax
        cut = np.quantile(proj, keep)
        keep_m = (proj < cut) & vis
    else:
        keep_m = vis | (rng.random(len(pts)) < 0.3)
    src = pts[keep_m]
    D = tcad.D
    rot_deg = rng.uniform(5, 45)
    trans_frac = rng.uniform(0.02, 0.10)
    axr = rng.normal(size=3); axr /= np.linalg.norm(axr)
    R = Rot.from_rotvec(axr * np.deg2rad(rot_deg)).as_matrix()
    t = rng.uniform(-1, 1, 3) * D * trans_frac
    src = src @ R.T + t + rng.normal(0, sigma_frac * D, src.shape)
    if outliers > 0:
        lo, hi = src.min(0), src.max(0)
        n_out = int(outliers * len(src))
        src = np.vstack([src, rng.uniform(lo, hi, (n_out, 3))])
    T_gt = np.eye(4); T_gt[:3, :3] = R; T_gt[:3, 3] = t
    n_kept, n_total = int(keep_m.sum()), len(pts)
    if len(src) > P.SCAN_N:
        idx = rng.choice(len(src), P.SCAN_N, replace=False)
        src = src[idx]
    return src, T_gt, n_kept, n_total


def geop_params(base_reg, mult, ext):
    """Apply setting multipliers to a GeoP2E register() kwargs dict."""
    rg = dict(base_reg)
    if "r" in mult:
        rg["init_radius"] = rg["init_radius"] * mult["r"]
    if "th" in mult:
        rg["angle_thresh_deg"] = rg["angle_thresh_deg"] * mult["th"]
    if "dh" in mult:
        rg["k_huber"] = rg["k_huber"] * mult["dh"]
    if "mu" in mult:
        rg["lam"] = rg["lam"] * mult["mu"]
    return rg


def sweep_input(pts, nrm, T0, feats_pair, ev, tag, rows, phys_ctx=None):
    """Run the 25-setting x profile sweep for ONE prepared input (init cached)."""
    settings = rows[tag]["_settings"]
    rec = rows.setdefault(tag, {})
    rec["n_pts"] = int(len(pts))
    for prof, feats, base in feats_pair:
        for st in settings:
            rg = geop_params(base, st, None)
            t0 = time.perf_counter()
            try:
                tc0 = time.process_time()
                Tm, _ = register(pts, nrm, feats, init_T=T0.copy(), **rg)
                rt = time.perf_counter() - t0
                cpu = time.process_time() - tc0
                m = E.p2m(pts, Tm, ev)
                cell = dict(runtime_s=rt, cpu_s=cpu, **m,
                            geo_success=bool(m["median"] < 0.5 and m["p95"] < 2.0))
                if phys_ctx is not None:
                    rre, tte = B.pose_err_sym(Tm, phys_ctx["T_exp"], phys_ctx["sym"])
                    thr = phys_ctx.get("thr", (0.5, 0.5))
                    cell.update(rre_deg=rre, tte_mm=tte,
                                pose_success=bool(rre < thr[0] and tte < thr[1]))
                rec[f"{prof}|{st['name']}"] = cell
            except Exception as ex:
                rec[f"{prof}|{st['name']}"] = dict(error=repr(ex)[:120])
    return rec


def run_physical(parts, n_seeds, setting_names, out):
    res = {"protocol": dict(run_id=int(os.environ.get("M1_RUN_EPOCH", int(time.time()) * 10000000 + os.getpid())), arm="physical", role="single-acquisition development profiles",
                            seeds=f"physical: default_rng({M1_SEED0}+si*1000+ci*100+tr), NEW (not e8e-paired)",
                            settings_all=not setting_names,
                            settings=[s["name"] for s in SETTINGS],
                            conditions=[c[0] for c in PHYS_COND],
                            calib_snapshot=json.dumps(B.CALIB, sort_keys=True),
                            geo_reg_snapshot=json.dumps(B.GEO_REG, sort_keys=True)),
           "inputs": {}}
    for si in parts:
        stem = B.PARTS[si]
        pts0, nrm0, _ = E.load_scan(si)
        work, _ = E.clean_downsample(pts0, nrm0)
        src = np.asarray(work.points); sn = np.asarray(work.normals)
        ev, tgt, _ = E.cad_clouds(stem)
        tgt_3mm = tgt.voxel_down_sample(3.0)
        src_3mm = work.voxel_down_sample(3.0)
        part = A.load_parsed_part(os.path.join(E.PACK, f"{stem}_scaled.step"))
        tcad = A.TrimmedCAD(part)
        ext = float(np.linalg.norm(np.ptp(tcad.pts, axis=0)))
        guides = [m["pts"][np.random.default_rng(1).choice(len(m["pts"]), min(200, len(m["pts"])), replace=False)]
                  for m in part["supports"]]
        sel = greedy_select(tcad.feats, guides, criterion="e", target_size=8,
                            min_features=5, rng=np.random.default_rng(0))
        feats8 = [tcad.feats[j] for j in sel]
        feats_all = list(tcad.feats)
        # per-part reference + symmetry group, exactly as e8e (deterministic)
        best = None
        for T0c in B.pca24(np.asarray(src_3mm.points), np.asarray(tgt_3mm.points)):
            Tl = B.light_icp(src_3mm, tgt_3mm, T0c)
            q = o3d.geometry.PointCloud()
            q.points = o3d.utility.Vector3dVector(np.asarray(src_3mm.points) @ Tl[:3, :3].T + Tl[:3, 3])
            med = float(np.median(np.asarray(q.compute_point_cloud_distance(tgt_3mm))))
            if best is None or med < best[1]:
                best = (Tl, med)
        T_ref = E.prog_icp(work, tgt, best[0], (15.0, 5.0, 2.0, 1.0))
        ref_p2m = E.p2m(src, T_ref, ev)
        sym = B.empirical_symmetry_group(src, ev, T_ref, ref_p2m["median"], ref_p2m["p95"])
        cal = B.CALIB[si]
        feats_cal = feats8 if cal["sel"] == "e8" else feats_all
        common = dict(B.GEO_REG, k_huber=ext * 0.012)
        calib_base = dict(common, lam=cal["lam"], angle_thresh_deg=cal["ang"])
        print(f"[P si={si}] ref med={ref_p2m['median']:.3f} sym={len(sym)} ext={ext:.0f}mm", flush=True)
        for ci, (clab, keepq) in enumerate(PHYS_COND):
            for tr in range(n_seeds):
                rng = np.random.default_rng(M1_SEED0 + si * 1000 + ci * 100 + tr)
                ax = rng.normal(size=3); ax /= np.linalg.norm(ax)
                ang = rng.uniform(*B.ROT_RANGE)
                Rg = Rot.from_rotvec(ax * np.deg2rad(ang)).as_matrix()
                tg = rng.uniform(-1, 1, 3) * B.TRANS_FRAC * ext
                pts_p = src @ Rg.T + tg
                nrm_p = sn @ Rg.T
                if keepq is not None:
                    ca = rng.normal(size=3); ca /= np.linalg.norm(ca)
                    qcut = np.quantile(pts_p @ ca, keepq)
                    keep_m = (pts_p @ ca) >= qcut
                    pts_p, nrm_p = pts_p[keep_m], nrm_p[keep_m]
                G = np.eye(4); G[:3, :3] = Rg; G[:3, 3] = tg
                T_exp = T_ref @ np.linalg.inv(G)
                w_p = o3d.geometry.PointCloud()
                w_p.points = o3d.utility.Vector3dVector(pts_p)
                w_p.normals = o3d.utility.Vector3dVector(nrm_p)
                s3_p = w_p.voxel_down_sample(3.0)
                if not s3_p.has_normals():
                    s3_p.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=8.0, max_nn=30))
                n3 = np.asarray(s3_p.normals); n3 /= np.maximum(np.linalg.norm(n3, axis=1, keepdims=True), 1e-9)
                s3_p.normals = o3d.utility.Vector3dVector(n3)   # e8e parity renorm
                nw = np.asarray(w_p.normals); nw /= np.maximum(np.linalg.norm(nw, axis=1, keepdims=True), 1e-9)
                w_p.normals = o3d.utility.Vector3dVector(nw)
                pts_p, nrm_p = np.asarray(w_p.points), np.asarray(w_p.normals)
                t0 = time.perf_counter()
                T0 = B.coarse_init(w_p, tgt, s3_p, tgt_3mm)
                init_rt = time.perf_counter() - t0
                tag = f"si{si}_{clab}_t{tr}"
                rows = res["inputs"]
                rows.setdefault(tag, {})["_settings"] = [s for s in SETTINGS
                                                         if not setting_names or s["name"] in setting_names]
                rows[tag]["init"] = dict(runtime_s=init_rt, **E.p2m(pts_p, T0, ev))
                sweep_input(pts_p, nrm_p, T0,
                            [("common_all", feats_all, common), ("calib", feats_cal, calib_base)],
                            ev, tag, rows, phys_ctx=dict(T_exp=T_exp, sym=sym))
                atomic_dump(res, out)
                print(f"  {tag} done", flush=True)
    return out


def run_synthetic(didx, n_seeds, setting_names, out):
    res = {"protocol": dict(run_id=int(os.environ.get("M1_RUN_EPOCH", int(time.time()) * 10000000 + os.getpid())), arm="synthetic", source="Fusion360 segmentation gallery (NOT ABC)",
                            seeds=f"synthetic: default_rng({M1_SEED0}+100000+di*1000+ci*100+tr) "
                                  f"(disjoint from physical si seeds; +100000 offset)",
                            settings_all=not setting_names,
                            settings=[s["name"] for s in SETTINGS],
                            conditions=[c[0] for c in SYN_COND],
                            success="RRE<1deg & TTE<0.005*D raw (designs treated asymmetric)"),
           "inputs": {}}
    for di in didx:
        rec = DESIGNS[di]
        part = A.load_parsed_part(rec["path"])
        part["_scan_pts"], part["_scan_nrms"] = A.support_cloud(part)
        from solver import estimate_normals as _en
        part["_scan_nrms"] = _en(part["_scan_pts"], radius=0.02 * part["D"], max_nn=30)
        tcad = A.TrimmedCAD(part)
        D = tcad.D
        guides = [m["pts"][np.random.default_rng(1).choice(len(m["pts"]), min(200, len(m["pts"])), replace=False)]
                  for m in part["supports"]]
        sel = greedy_select(tcad.feats, guides, criterion="e", target_size=8,
                            min_features=5, rng=np.random.default_rng(0))
        feats8 = [tcad.feats[j] for j in sel]
        sel_guides = [guides[j] for j in sel]
        ev = o3d.geometry.PointCloud()
        ev.points = o3d.utility.Vector3dVector(tcad.pts)
        tgt = ev.voxel_down_sample(max(0.3, 0.02 * D))
        tgt.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=0.12 * D, max_nn=30))
        common = dict(B.GEO_REG, k_huber=0.012 * D, init_radius=0.02 * D)
        print(f"[D {rec['design']}] D={D:.1f} supports={len(part['supports'])}", flush=True)
        for ci, (clab, cc) in enumerate(SYN_COND):
            for tr in range(n_seeds):
             try:
                rng = np.random.default_rng(M1_SEED0 + 100000 + di * 1000 + ci * 100 + tr)
                src, T_gt, n_kept, n_total = synth_scan_fixed_keep(
                    tcad, rng, cc["keep"], cc["sig"], outliers=cc["outliers"])
                tag = f"d{di}_{clab}_t{tr}"
                if len(src) < 200:                       # guard BEFORE any cloud work
                    res["inputs"].setdefault(tag, dict(skipped=f"len(src)={len(src)}<200"))
                    atomic_dump(res, out)
                    continue
                w = o3d.geometry.PointCloud()
                w.points = o3d.utility.Vector3dVector(src)
                w.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=0.02 * D, max_nn=30))
                pts, nrm = np.asarray(w.points), np.asarray(w.normals)
                nrm = nrm / np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-9)
                t0 = time.perf_counter()
                T0 = coarse_init_scaled(w, tgt, w.voxel_down_sample(0.02 * D), tgt.voxel_down_sample(0.02 * D), D)
                init_rt = time.perf_counter() - t0
                rows = res["inputs"]
                H_sel = np.sum([primitive_info(f, g) for f, g in zip(feats8, sel_guides)], axis=0)
                _spec = spectral(H_sel)
                rows.setdefault(tag, {})["_settings"] = [s for s in SETTINGS
                                                         if not setting_names or s["name"] in setting_names]
                rows[tag].update(
                    realized_retention=float(n_kept / max(1, n_total)),
                    lambda_min_selected=float(_spec["lambda_min"]),
                    kappa_selected=float(_spec["kappa"]),
                    eval_note="p2m vs analytic-support sample of tcad.pts (support-surface fit, not whole mesh)")
                rows[tag]["init"] = dict(runtime_s=init_rt, **E.p2m(pts, T0, ev))
                sweep_input(pts, nrm, T0, [("prod_e8", feats8, common)], ev, tag, rows,
                            phys_ctx=dict(T_exp=np.linalg.inv(T_gt),
                                          sym=[np.eye(4)], thr=(1.0, 0.005 * D)))
                atomic_dump(res, out)
             except Exception as ex:
                _t = f"d{di}_{clab}_t{tr}"
                res["inputs"].setdefault(_t, {})
                res["inputs"][_t]["input_error"] = repr(ex)[:160]   # row-level flag
                if not res["inputs"][_t].get("skipped"):
                    res["inputs"][_t].setdefault("n_pts", -1)
                atomic_dump(res, out)
                print(f"  d{di}_{clab}_t{tr}: INPUT-ERROR {ex!r:.90}", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", choices=["physical", "synthetic"], required=True)
    ap.add_argument("--parts", default="1,2,3,4,5")
    ap.add_argument("--designs", default="0-29")
    ap.add_argument("--seeds", type=int, default=N_SEEDS)
    ap.add_argument("--settings", default="", help="comma list; empty = all 25")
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

    st_names = set(x.strip() for x in a.settings.split(",") if x.strip())
    tag = a.shardtag or (a.parts.replace(",", "") if a.arm == "physical"
                         else a.designs.replace(",", "").replace("-", "to"))
    out = os.path.join(OUTDIR, f"m1_sens_{a.arm}_{tag}.json")
    n = 0
    while os.path.exists(out):
        n += 1
        base, ext = os.path.splitext(out)
        out = f"{base}.{int(time.time())}.{n}{ext}"
    os.makedirs(OUTDIR, exist_ok=True)
    if a.arm == "physical":
        run_physical(parse_idx(a.parts, 1, 5), a.seeds, st_names, out)
    else:
        run_synthetic(parse_idx(a.designs, 0, len(DESIGNS) - 1), a.seeds, st_names, out)
    print("saved", out)


if __name__ == "__main__":
    main()
