"""m3 — conditional Monte-Carlo uncertainty propagation on the 5 physical scans (R2 M3).

Frozen design (EXPERIMENT_PROTOCOL_FREEZE.md §D):
- Budget goal: propagation of LISTED input uncertainties through THIS pipeline
  for THIS acquisition — NOT a complete manufacturing/metrology GUM claim.
- Per part: reference solution = deterministic e8e T_ref (best-of PCA-24 +
  prog ICP). Then N draws per scenario:
    (C1) coordinate noise: Gaussian sigma in {0.01, 0.02, 0.04} mm
         (scenario bands low/mid/high; scanner spec sheet NOT yet verified —
         bands are declared scenario inputs, not measured Type B values);
    (C2) preprocessing variability: voxel-grid phase jitter — translate the
         CLEANED working-cloud points by U(-v/2, v/2)^3 (v = 0.5 mm work voxel)
         before re-downsampling (raw-stage outlier removal hoisted out of the
         draw loop: common to reference and all draws — amendment recorded);
    (C3) normal estimation: normals re-estimated from the perturbed cloud
         (vendor normals discarded in MC path) with radius in {1.0, 1.5, 2.0} mm;
    (C4) registration: frozen common-all profile from a per-draw shared coarse
         init (honest propagation; init recomputed on the perturbed cloud).
- Outputs per draw: dR (deg) & dt (mm) vs reference solution, per-axis pose
  deltas, p2m median; running-quantile convergence at 250/500/750/1000 draws
  (extend to 2000 only on MC-precision trigger, never for nicer intervals).
- Multimodal outputs are NOT Gaussianized: report quantiles + mode note.
- One-at-a-time attribution: draws also run with only C1 active (sigma=mid)
  and only C2+C3 active, to separate coordinate-noise from pipeline variance.
- Never overwrites: results/m3_mc_si<si>_<tag>.json.
Usage:
  python m3_mc.py --parts 1,2,3,4,5 --draws 1000
  python m3_mc.py --parts 2 --draws 50 --scenarios mid    (pilot)
"""
import os, sys, json, time, argparse


def atomic_dump(obj, path):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, default=float, indent=1)
    os.replace(tmp, path)

import numpy as np
import open3d as o3d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from m1_sensitivity import atomic_dump
import e8_print_scans as E
import e6_auto as A
import e8e_bench as B
from solver import register
from selection import greedy_select

M3_SEED0 = 20261102
MODE_FLAGS = {   # (C1 sigma, C2 phase, C3 radius-jitter)
    "full": (True, True, True),
    "C1": (True, False, False),
    "C2C3": (False, True, True),
}
MODE_IDX = {"full": 0, "C1": 1, "C2C3": 2}
SCEN = {"low": 0.01, "mid": 0.02, "high": 0.04}      # mm coordinate-noise sigma
NORM_RAD = (1.0, 1.5, 2.0)                            # mm normal-est radius set
VOX = E.VOX_WORK                                       # 0.5 mm
OUTDIR = os.path.join(HERE, "results")


def unique_out(path):
    n = 0
    while os.path.exists(path):
        n += 1
        base, ext = os.path.splitext(path)
        path = f"{base}.{int(time.time())}.{n}{ext}"
    return path


def voxel_down_sample_external(pts, voxel, origin):
    """Voxel downsample on an EXTERNAL lattice origin, per-voxel CENTROID
    (Open3D semantics; no input-order dependence). Point coordinates unchanged;
    only grid membership shifts with `origin`. Replaces the broken
    translate-then-o3d approach (no-op + rigid shift) AND the first-point
    variant (algorithm switch between branches)."""
    key = np.floor((pts - origin) / voxel).astype(np.int64)
    k1 = (key[:, 0] << 42) + (key[:, 1] << 21) + key[:, 2]   # 63-bit hash of int64 keys
    order = np.lexsort((k1,))
    k1s = k1[order]
    ps = pts[order]
    starts = np.flatnonzero(np.r_[True, k1s[1:] != k1s[:-1]])
    sums = np.add.reduceat(ps, starts, axis=0)
    counts = np.diff(np.r_[starts, len(ps)])
    return sums / counts[:, None]


def mc_prep(work_pts, rng, c1_sigma=0.0, c2_phase=False, c3_radius=False):
    """One MC draw on the CLEANED working cloud. Components are explicit flags
    (batch-gate attribution fix): C1 coordinate noise; C2 external-lattice voxel
    phase; C3 normal-estimation radius draw. Vendor normals always discarded."""
    p = work_pts + rng.normal(0, c1_sigma, work_pts.shape) if c1_sigma > 0 else work_pts.copy()
    origin = rng.uniform(0, VOX, 3) if c2_phase else np.zeros(3)
    p = voxel_down_sample_external(p, VOX, origin)   # SAME algorithm both branches
    pc = o3d.geometry.PointCloud()
    pc.points = o3d.utility.Vector3dVector(p)
    work = pc
    rad = NORM_RAD[rng.integers(len(NORM_RAD))] if c3_radius else 1.5
    work.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=rad, max_nn=30))
    return work, rad, [float(x) for x in origin]


def pose_delta(T, Tref, sym=None):
    """Symmetry-aware: min over group elements (raw recorded alongside)."""
    best = None
    for S in (sym if sym else [np.eye(4)]):
        D = T @ np.linalg.inv(S @ Tref)
        tr = np.clip((np.trace(D[:3, :3]) - 1) / 2, -1, 1)
        r, t = float(np.arccos(tr) * 180 / np.pi), float(np.linalg.norm(D[:3, 3]))
        if best is None or (r + t / 10) < best[2]:
            best = (r, t, r + t / 10, D)
    return best[0], best[1], best[3]


def run_part(si, n_draws, scenarios, modes, out):
    stem = B.PARTS[si]
    pts0, nrm0, _ = E.load_scan(si)
    ev, tgt, _ = E.cad_clouds(stem)
    tgt_3mm = tgt.voxel_down_sample(3.0)
    part = A.load_parsed_part(os.path.join(E.PACK, f"{stem}_scaled.step"))
    tcad = A.TrimmedCAD(part)
    ext = float(np.linalg.norm(np.ptp(tcad.pts, axis=0)))
    guides = [m["pts"][np.random.default_rng(1).choice(len(m["pts"]), min(200, len(m["pts"])), replace=False)]
              for m in part["supports"]]
    feats_all = list(tcad.feats)              # common-all profile (freeze: full primitives)
    REG = dict(B.GEO_REG, k_huber=ext * 0.012)
    # reference solution: e8e T_ref (deterministic given the scan)
    w0, _ = E.clean_downsample(pts0, nrm0)
    src0 = np.asarray(w0.points)
    s3_0 = w0.voxel_down_sample(3.0)          # computed ONCE (pre-gate fix)
    best = None
    for T0c in B.pca24(np.asarray(s3_0.points), np.asarray(tgt_3mm.points)):
        Tl = B.light_icp(s3_0, tgt_3mm, T0c)
        q = o3d.geometry.PointCloud()
        q.points = o3d.utility.Vector3dVector(np.asarray(s3_0.points) @ Tl[:3, :3].T + Tl[:3, 3])
        med = float(np.median(np.asarray(q.compute_point_cloud_distance(tgt_3mm))))
        if best is None or med < best[1]:
            best = (Tl, med)
    T_ref = E.prog_icp(w0, tgt, best[0], (15.0, 5.0, 2.0, 1.0))
    ref_p2m = E.p2m(src0, T_ref, ev)
    sym = B.empirical_symmetry_group(src0, ev, T_ref, ref_p2m["median"], ref_p2m["p95"])
    work_pts = src0                              # MC chain input = cleaned working cloud
    res = {"protocol": dict(run_id=int(os.environ.get("M1_RUN_EPOCH", int(time.time()) * 10000000 + os.getpid())), role="single-acquisition development profiles",
                            si=si, stem=stem, draws=n_draws,
                            scenarios=scenarios, modes=modes, sigma_mm=SCEN, vox=VOX,
                            norm_rad=NORM_RAD, n_symmetries=len(sym),
                            seed0=M3_SEED0, mode_idx=MODE_IDX, mode_flags={k: list(v) for k, v in MODE_FLAGS.items()},
                            chain="C1 sigma on work cloud; C2 voxel phase; C3 normal re-est; raw ROR hoisted",
                            reg_snapshot=json.dumps(REG, sort_keys=True),
                            ref=dict(p2m_median=ref_p2m["median"])),
           "draws": []}
    print(f"[si{si}] T_ref med={ref_p2m['median']:.3f}mm sym={len(sym)}", flush=True)
    combos = [(m, scen) for m in modes for scen in
              (scenarios if m == "full" else ["mid"])]   # trimmed grid (pre-gate budget fix)
    for mode, scen in combos:
        for k in range(n_draws):
            rng = np.random.default_rng(M3_SEED0 + si * 1000000
                                       + MODE_IDX[mode] * 100000
                                       + {"low": 0, "mid": 1, "high": 2}[scen] * 10000 + k)
            f1, f2, f3 = MODE_FLAGS[mode]
            t0 = time.perf_counter(); tc0 = time.process_time()
            work, rad, origin = mc_prep(work_pts, rng,
                                        c1_sigma=SCEN[scen] if f1 else 0.0,
                                        c2_phase=f2, c3_radius=f3)
            pts = np.asarray(work.points)
            nrm = np.asarray(work.normals)
            nrm = nrm / np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-9)
            try:
                T0 = B.coarse_init(work, tgt, work.voxel_down_sample(3.0), tgt_3mm)
                Tm, _ = register(pts, nrm, feats_all, init_T=T0.copy(), **REG)   # common-all (freeze)
                dRr, dtr, _ = pose_delta(Tm, T_ref)                 # raw
                dR, dt, Dmat = pose_delta(Tm, T_ref, sym=sym)       # symmetry-aware
                m = E.p2m(pts, Tm, ev)
                from scipy.spatial.transform import Rotation as _R
                row = dict(mode=mode, scen=scen, draw=k,
                           sigma=SCEN[scen] if f1 else 0.0, norm_rad=rad,
                           lattice_origin=origin,
                           dR_deg=dR, dt_mm=dt, dR_raw=dRr, dt_raw=dtr,
                           p2m_median=m["median"],
                           rotvec_cad=[float(x) for x in _R.from_matrix(Tm[:3, :3]).as_rotvec()],
                           trans_cad=[float(x) for x in Tm[:3, 3]],
                           T_ref_rotvec=[float(x) for x in _R.from_matrix(T_ref[:3, :3]).as_rotvec()],
                           T_ref_trans=[float(x) for x in T_ref[:3, 3]],
                           dt_axis=[float(x) for x in Dmat[:3, 3]],
                           total_s=time.perf_counter() - t0,
                           cpu_s=time.process_time() - tc0)
            except Exception as ex:
                row = dict(mode=mode, scen=scen, draw=k, error=repr(ex)[:120])
            res["draws"].append(row)
            if (k + 1) % 250 == 0 or k + 1 == n_draws:
                ok = [d for d in res["draws"] if "dR_deg" in d
                      and d["mode"] == mode and d["scen"] == scen]
                if ok:
                    q = np.percentile([d["dt_mm"] for d in ok], [50, 95])
                    print(f"  {mode}/{scen} {k+1} draws: p50 dt={q[0]:.4f} "
                          f"p95={q[1]:.4f}mm", flush=True)
                atomic_dump(res, out)
        atomic_dump(res, out)
    return out


def coverage_check(n_mc=200, n_fresh=100, out=None):
    assert n_mc < 800 and n_fresh < 800, "seed-budget guard (blocks disjoint by construction)"
    _rid = int(os.environ.get("M1_RUN_EPOCH", int(time.time()) * 10000000 + os.getpid()))
    """Known-GT coverage validation (freeze §D) on design 0:
    (1) clean synthetic scan -> reference solution (same pipeline);
    (2) MC propagation chain (mc_prep, full flags, injected sigma) -> dR/dt bands;
    (3) n_fresh INDEPENDENT known-GT scans -> realized pose errors;
    (4) nominal coverage = fraction of fresh |pose error| inside the MC 95% band.
    Guards: all-skip / no-valid-draw -> early JSON with nan + note."""
    from m1_sensitivity import DESIGNS, atomic_dump as _ad, coarse_init_scaled, synth_scan_fixed_keep
    from solver import estimate_normals as _en
    rec = DESIGNS[0]
    part = A.load_parsed_part(rec["path"])
    part["_scan_pts"], part["_scan_nrms"] = A.support_cloud(part)
    part["_scan_nrms"] = _en(part["_scan_pts"], radius=0.02 * part["D"], max_nn=30)
    tcad = A.TrimmedCAD(part)
    D = tcad.D
    sigma = SCEN["mid"]
    ev = o3d.geometry.PointCloud()
    ev.points = o3d.utility.Vector3dVector(tcad.pts)
    tgt = ev.voxel_down_sample(max(0.3, 0.02 * D))
    tgt.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=0.12 * D, max_nn=30))
    feats_all = list(tcad.feats)
    REG = dict(B.GEO_REG, k_huber=0.012 * D, init_radius=0.02 * D)

    def _pipeline(w, rng=None):
        pts, nrm = np.asarray(w.points), np.asarray(w.normals)
        nrm = nrm / np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-9)
        T0 = coarse_init_scaled(w, tgt, w.voxel_down_sample(0.02 * D),
                                tgt.voxel_down_sample(0.02 * D), D)
        return register(pts, nrm, feats_all, init_T=T0.copy(), **REG)[0]

    def _mk_cloud(src):
        w = o3d.geometry.PointCloud()
        w.points = o3d.utility.Vector3dVector(src)
        w.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=0.02 * D, max_nn=30))
        return w

    # (1) reference solution on the noise-free cloud
    rng0 = np.random.default_rng(20261103)
    clean, T_gt0, _, _ = synth_scan_fixed_keep(tcad, rng0, 1.0, 0.0)
    if len(clean) < 200:
        res = dict(protocol=dict(run_id=_rid, error="reference scan degenerate"), realized={})
        if out: _ad(res, out)
        return res
    T_ref = _pipeline(_mk_cloud(clean))
    # (2) MC bands from the chain on the reference cloud's working points
    work_pts = np.asarray(_mk_cloud(clean).points)
    mc_d = []
    for k in range(n_mc):
        rng = np.random.default_rng(20261104 + k)
        try:
            w, _, _ = mc_prep(work_pts, rng, c1_sigma=sigma, c2_phase=True, c3_radius=True)
            Tm = _pipeline(w)
            dR, dt, _ = pose_delta(Tm, T_ref)
            mc_d.append((dR, dt))
        except Exception:
            continue
    if not mc_d:
        res = dict(protocol=dict(run_id=_rid, error="no valid MC draws"), realized={})
        if out: _ad(res, out)
        return res
    mc = np.array(mc_d)
    band = dict(rre_q95=float(np.percentile(mc[:, 0], 95)),
                rre_q50=float(np.percentile(mc[:, 0], 50)),
                dt_q95=float(np.percentile(mc[:, 1], 95)),
                dt_q50=float(np.percentile(mc[:, 1], 50)))
    # (3) FRESH draws: chain-consistent (mc_prep on the reference work cloud,
    # DISJOINT seeds) — coverage here validates the MC band under the SAME
    # uncertainty model + preprocessing; generator-level realism is reported
    # separately as realized quantiles WITHOUT a coverage claim.
    fr = []
    for j in range(n_fresh):
        rng = np.random.default_rng(20262000 + j)     # disjoint from MC (20261104+k)
        try:
            w, _, _ = mc_prep(work_pts, rng, c1_sigma=sigma, c2_phase=True, c3_radius=True)
            Tm = _pipeline(w)
            dR, dt, _ = pose_delta(Tm, T_ref)
            fr.append((dR, dt))
        except Exception:
            continue
    if not fr:
        res = dict(protocol=dict(run_id=_rid, error="no valid fresh draws", band=band), realized={})
        if out: _ad(res, out)
        return res
    f = np.array(fr)
    # (3b) GT-ANCHORED fresh scans (own known GT; pose error vs inv(T_gt)):
    # the honest known-GT validation — band must cover ABSOLUTE pose errors,
    # not only dispersion (guards against a biased reference solution).
    frg = []
    for j in range(n_fresh):
        rng = np.random.default_rng(20263000 + j)
        srcg, T_gtg, _, _ = synth_scan_fixed_keep(tcad, rng, 1.0, sigma / D)
        if len(srcg) < 200:
            continue
        try:
            Tm = _pipeline(_mk_cloud(srcg))
            rre, tte = B.pose_err_sym(Tm, np.linalg.inv(T_gtg), [np.eye(4)])
            frg.append((rre, tte))
        except Exception:
            continue
    g = np.array(frg) if frg else None
    # (4) nominal coverage
    res = dict(protocol=dict(run_id=_rid,
                             design=rec["design"], D=float(D), injected_sigma_mm=float(sigma),
                             n_mc=n_mc, n_mc_ok=int(len(mc)), n_fresh=n_fresh,
                             n_fresh_ok=int(len(f)),
                             nominal_level=0.95,
                             coverage_semantics="fresh = mc_prep chain on reference cloud with "
                                                "disjoint seeds (validates band under the same "
                                                "uncertainty model); generator-level quantiles "
                                                "reported descriptively only"),
               band=band,
               realized=dict(rre_p50=float(np.percentile(f[:, 0], 50)),
                             rre_p95=float(np.percentile(f[:, 0], 95)),
                             tte_p50=float(np.percentile(f[:, 1], 50)),
                             tte_p95=float(np.percentile(f[:, 1], 95))),
               coverage=dict(rre_within_q95=float(np.mean(f[:, 0] <= band["rre_q95"])),
                             tte_within_q95=float(np.mean(f[:, 1] <= band["dt_q95"]))),
               gt_anchored=(dict(
                   n_ok=int(0 if g is None else len(g)),
                   rre_p95=float("nan") if g is None else float(np.percentile(g[:, 0], 95)),
                   tte_p95=float("nan") if g is None else float(np.percentile(g[:, 1], 95)),
                   rre_within_q95=float("nan") if g is None else
                       float(np.mean(g[:, 0] <= band["rre_q95"])),
                   tte_within_q95=float("nan") if g is None else
                       float(np.mean(g[:, 1] <= band["dt_q95"])),
                   note="absolute pose error vs own GT inside the MC band "
                        "(guards reference bias; a biased reference -> low coverage here "
                        "even when dispersion coverage is 100%)") if g is not None else
                   dict(n_ok=0, note="no valid GT-anchored scans")))
    if out:
        _ad(res, out)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="1,2,3,4,5")
    ap.add_argument("--draws", type=int, default=1000)
    ap.add_argument("--scenarios", default="low,mid,high")
    ap.add_argument("--modes", default="full,C1,C2C3",
                    help="explicit components: full=(C1+C2+C3); C1=sigma only; "
                         "C2C3=voxel-phase+normal-radius only. trimmed grid: full x 3 scen, "
                         "C1/C2C3 x mid only")
    ap.add_argument("--shardtag", default="")
    ap.add_argument("--coverage", action="store_true",
                    help="run the known-GT synthetic coverage validation instead of scans")
    a = ap.parse_args()
    if a.coverage:
        out = unique_out(os.path.join(OUTDIR, "m3_coverage.json"))
        r = coverage_check(out=out)
        print("coverage:", r["realized"])
        return
    parts = [int(x) for x in a.parts.split(",") if x.strip()]
    scenarios = [x for x in a.scenarios.split(",") if x.strip()]
    modes = [x for x in a.modes.split(",") if x.strip()]
    assert a.draws < 10000, "seed scheme safe only for draws < 10000"
    os.makedirs(OUTDIR, exist_ok=True)
    for si in parts:
        out = unique_out(os.path.join(OUTDIR, f"m3_mc_si{si}_{a.shardtag or a.draws}.json"))
        run_part(si, a.draws, scenarios, modes, out)
        print("saved", out)


if __name__ == "__main__":
    main()
