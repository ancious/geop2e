"""e8r — independent re-acquisition test of the 5 printed parts (R2 round-2, Results-R1).

Frozen protocol (SCAN_PROTOCOL_20261030.md; GPT-gated before any run):
- 15 NEW independent acquisitions (5 parts x 3, vendor SIMSCAN, re-placed parts,
  fresh scan projects, randomized session order across two days) are TEST data.
  The original 5 scans (e8e) remain DEVELOPMENT data only.
- Per acquisition: same preprocessing (stat-outlier 20/2.0, voxel 0.5 mm work),
  same per-acquisition reference alignment (best-of PCA-24 + prog ICP 15/5/2/1
  vs the cached 1M STEP eval cloud), same empirical symmetry-group rule.
- Per acquisition: (a) unperturbed registration from shared coarse init;
  (b) 10 computational perturbations with THE SAME per-part seeds as e8e
  (default_rng(SEED0 + si*1000); identical draw order) -> dev-vs-test paired
  per trial index.
- Arms identical to e8e (icp_p2p / icp_p2plane / gicp / trimmed_icp /
  geop2e_e8 / geop2e_all / geop2e_cal_oracle with FROZEN CALIB profiles —
  no per-acquisition retuning). Success: RRE<0.5 deg AND TTE<0.5 mm
  (symmetry-aware), pre-declared, unrounded values.
- Statistical unit: part -> acquisition -> computational trial. 15x10 is NOT
  150 independent physical samples; report nested.
- Never overwrites: results/e8r_reacq.json (+ .N suffix if exists).
Usage:
  python e8r_reacq.py                      # all found acquisitions, 10 trials
  python e8r_reacq.py --parts P1,P3 --acqs 1,2 --trials 10
  python e8r_reacq.py --mock-dev --trials 1 --parts P2   # smoke: original scans as acq0
"""
import os, sys, json, time, glob, re, argparse, itertools
import numpy as np
import open3d as o3d
from scipy.spatial.transform import Rotation as Rot

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import e8_print_scans as E
import e6_auto as A
from solver import register
from selection import greedy_select
from baselines import trimmed_icp
import e8e_bench as B   # single source of truth: pca24, light_icp, coarse_init,
                        # pose_err, empirical_symmetry_group, pose_err_sym,
                        # PARTS, CALIB, GEO_REG, SUCCESS, SEED0, N_TRIALS

ROOT = os.path.dirname(os.path.dirname(HERE))
REACQ_DIR = os.path.join(ROOT, "data", "五件_reacq_202611")
# P-tag (vendor communication) -> design stem; protocol section 5 mapping.
P2STEM = {"P1": "21638_0a984848_73", "P2": "21644_aa203dc5_3", "P3": "25365_14519ce1_0",
          "P4": "29726_73b01e1f_0", "P5": "52890_7ae554d9_1"}
STEM2SI = {stem: si for si, stem in B.PARTS.items()}   # si drives CALIB + seeds
EXT_SANITY = (60.0, 400.0)   # mm; parts are the ~148 mm SLA family
OUT = os.path.join(HERE, "results", "e8r_reacq.json")


def load_asc(path):
    """Vendor .asc (same family as archived): optional leading '#'/'blank lines;
    6 columns xyz+nxyz (3-column fallback: normals estimated downstream)."""
    skip = 0
    with open(path) as f:
        for _ in range(40):
            line = f.readline()
            if line.startswith("#") or line.strip() == "":
                skip += 1
            else:
                break
    a = np.loadtxt(path, skiprows=skip)
    if a.ndim != 2 or a.shape[1] < 3:
        raise ValueError(f"unexpected .asc layout {a.shape} in {path}")
    if a.shape[1] >= 6:
        pts, nrm = a[:, :3].copy(), a[:, 3:6].copy()
        ok = np.isfinite(pts).all(1) & np.isfinite(nrm).all(1) & (np.linalg.norm(nrm, axis=1) > 0.5)
        pts, nrm = pts[ok], nrm[ok] / np.linalg.norm(nrm[ok], axis=1, keepdims=True)
    else:
        pts, nrm = a[:, :3].copy(), None
        ok = np.isfinite(pts).all(1)
        pts = pts[ok]
    return pts, nrm, len(a)


def find_acquisitions(dirpath, parts, acqs):
    """Return [(Ptag, acq_idx, date, seq, path)] matching the vendor naming
    P{n}_acq{k}_{YYYYMMDD}[_{seq}].asc; partial delivery allowed."""
    found = []
    pat = re.compile(r"(?i)^p(\d)_acq(\d)_(\d{8})(?:_(\d+))?\.asc$")
    for p in sorted(glob.glob(os.path.join(dirpath, "*.asc"))):
        m = pat.match(os.path.basename(p))
        if not m:
            continue
        Ptag, k, date, seq = f"P{m.group(1)}", int(m.group(2)), m.group(3), m.group(4)
        if parts and Ptag not in parts:
            continue
        if acqs and k not in acqs:
            continue
        found.append((Ptag, k, date, seq, p))
    return found


def stem_pattern_acquisitions(dirpath, parts, acqs):
    """Protocol sec.5: after receipt files may already carry design-stem names.
    Accept {stem}_acq{k}_{date}[_{seq}].asc; stem mapped back to its P tag."""
    inv = {v: k for k, v in P2STEM.items()}
    stem_alt = "|".join(re.escape(v) for v in P2STEM.values())
    pat = re.compile(rf"(?i)^({stem_alt})_acq(\d)_(\d{{8}})(?:_(\d+))?\.asc$")
    out = []
    for p in sorted(glob.glob(os.path.join(dirpath, "*.asc"))):
        m = pat.match(os.path.basename(p))
        if not m:
            continue
        Ptag = inv[m.group(1)]
        if Ptag is None:
            continue
        if parts and Ptag not in parts:
            continue
        k = int(m.group(2))
        if acqs and k not in acqs:
            continue
        out.append((Ptag, k, m.group(3), m.group(4), p))
    return out


def run_arm_set(pts_p, nrm_p, w_p, s3_p, tgt, tgt_3mm, T0_shared, ev, feats8, feats_all,
                feats_cal, cal, REG, sym_group, T_exp):
    """The e8e method block, verbatim semantics (all 7 arms). Returns dict."""
    methods = {}
    t0 = time.perf_counter()
    Tm = o3d.pipelines.registration.registration_icp(
        w_p, tgt, 2.0, T0_shared,
        o3d.pipelines.registration.TransformationEstimationPointToPoint(),
        o3d.pipelines.registration.ICPConvergenceCriteria(relative_fitness=1e-6, relative_rmse=1e-6, max_iteration=100)).transformation
    methods["icp_p2p"] = (Tm, time.perf_counter() - t0)
    t0 = time.perf_counter()
    Tm = o3d.pipelines.registration.registration_icp(
        w_p, tgt, 2.0, T0_shared,
        o3d.pipelines.registration.TransformationEstimationPointToPlane(),
        o3d.pipelines.registration.ICPConvergenceCriteria(relative_fitness=1e-6, relative_rmse=1e-6, max_iteration=100)).transformation
    methods["icp_p2plane"] = (Tm, time.perf_counter() - t0)
    t0 = time.perf_counter()
    Tm = o3d.pipelines.registration.registration_icp(
        w_p, tgt, 2.0, T0_shared,
        o3d.pipelines.registration.TransformationEstimationForGeneralizedICP(),
        o3d.pipelines.registration.ICPConvergenceCriteria(relative_fitness=1e-6, relative_rmse=1e-6, max_iteration=100)).transformation
    methods["gicp"] = (Tm, time.perf_counter() - t0)
    t0 = time.perf_counter()
    Tm, _ = trimmed_icp(pts_p, np.asarray(tgt.points), init=T0_shared, threshold=3.0, trim_frac=0.3, max_iter=50)
    methods["trimmed_icp"] = (Tm, time.perf_counter() - t0)
    for name, feats, rg in (("geop2e_e8", feats8, REG),
                            ("geop2e_all", feats_all, REG),
                            ("geop2e_cal_oracle", feats_cal,
                             dict(REG, lam=cal["lam"], angle_thresh_deg=cal["ang"]))):
        t0 = time.perf_counter()
        try:
            Tm, info = register(pts_p, nrm_p, feats, init_T=T0_shared.copy(), **rg)
            methods[name] = (Tm, time.perf_counter() - t0)
        except Exception as ex:
            methods[name] = (np.eye(4), time.perf_counter() - t0, repr(ex)[:80])
    out = {}
    for name, val in methods.items():
        Tm, rt = val[0], val[1]
        rre_raw, tte_raw = B.pose_err(Tm, T_exp)
        rre, tte = B.pose_err_sym(Tm, T_exp, sym_group)
        m = E.p2m(pts_p, Tm, ev)
        out[name] = dict(runtime_s=rt, rre_deg=rre, tte_mm=tte, rre_raw=rre_raw,
                         tte_raw=tte_raw, T=Tm.tolist(), **m,
                         success=bool(rre < B.SUCCESS["rre_deg"] and tte < B.SUCCESS["tte_mm"]))
        if len(val) > 2:
            out[name]["error"] = val[2]
    return out


def clean_downsample_any(pts, nrm):
    """E.clean_downsample parity, tolerating vendor files WITHOUT a normal
    column (normals estimated after voxel downsampling)."""
    if nrm is not None:
        return E.clean_downsample(pts, nrm)
    pc = o3d.geometry.PointCloud()
    pc.points = o3d.utility.Vector3dVector(pts)
    n0 = len(pts)
    pc, _ = pc.remove_statistical_outlier(nb_neighbors=20, std_ratio=2.0)
    work = pc.voxel_down_sample(E.VOX_WORK)
    work.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=1.5, max_nn=30))
    return work, (n0, len(pc.points), len(work.points))


def process_acquisition(Ptag, acq_idx, path, ctx):
    stem = P2STEM[Ptag]; si = STEM2SI[stem]; cal = B.CALIB[si]
    ev, tgt, _ = ctx["ev"], ctx["tgt"], None
    tgt_3mm, feats8, feats_all, feats_cal, REG, ext = (ctx["tgt_3mm"], ctx["feats8"],
        ctx["feats_all"], ctx["feats8"] if cal["sel"] == "e8" else ctx["feats_all"], ctx["REG"], ctx["ext"])
    t0a = time.perf_counter()
    pts, nrm, n_raw = load_asc(path)
    work, clean_stats = clean_downsample_any(pts, nrm)
    src = np.asarray(work.points); sn = np.asarray(work.normals)
    ext_obs = float(np.linalg.norm(np.ptp(src, axis=0)))
    det_ok = True
    src_3mm = work.voxel_down_sample(3.0)
    s3 = np.asarray(src_3mm.points)
    best = None
    for T0 in B.pca24(s3, np.asarray(tgt_3mm.points)):
        Tl = B.light_icp(src_3mm, tgt_3mm, T0)
        q = o3d.geometry.PointCloud()
        q.points = o3d.utility.Vector3dVector(s3 @ Tl[:3, :3].T + Tl[:3, 3])
        d = np.asarray(q.compute_point_cloud_distance(tgt_3mm))
        med = float(np.median(d))
        if best is None or med < best[1]:
            best = (Tl, med)
    T_ref = E.prog_icp(work, tgt, best[0], (15.0, 5.0, 2.0, 1.0))
    det_ok = bool(np.linalg.det(T_ref[:3, :3]) > 0)
    ref_p2m = E.p2m(src, T_ref, ev)
    sym_group = B.empirical_symmetry_group(src, ev, T_ref, ref_p2m["median"], ref_p2m["p95"])
    prec = dict(ptag=Ptag, acq=acq_idx, file=os.path.basename(path), n_raw=n_raw,
                clean_stats=list(clean_stats), ext_obs_mm=ext_obs,
                ext_sanity_ok=bool(EXT_SANITY[0] <= ext_obs <= EXT_SANITY[1]),
                det_T_ref_plus1=det_ok, T_ref=T_ref.tolist(), ref_p2m=ref_p2m,
                n_symmetries=len(sym_group), prep_s=time.perf_counter() - t0a,
                unperturbed=None, trials=[])
    # (a) unperturbed: G = I, expected pose = T_ref itself
    t0 = time.perf_counter()
    T0_shared = B.coarse_init(work, tgt, src_3mm, tgt_3mm)
    row0 = dict(trial=-1, ang_deg=0.0, t_norm_mm=0.0)
    row0["init"] = dict(runtime_s=time.perf_counter() - t0, **E.p2m(src, T0_shared, ev),
                        **dict(zip(("rre_deg", "tte_mm"),
                                   B.pose_err_sym(T0_shared, T_ref, sym_group))))
    row0.update(run_arm_set(src, sn, work, src_3mm, tgt, tgt_3mm,
                            T0_shared, ev, feats8, feats_all, feats_cal, cal, REG,
                            sym_group, T_ref))
    prec["unperturbed"] = row0
    print(f"[{Ptag} acq{acq_idx}] ref p2m med={ref_p2m['median']:.3f}mm sym={len(sym_group)} "
          f"ext={ext_obs:.0f}mm sanity={'OK' if prec['ext_sanity_ok'] else 'WARN'} "
          f"({time.perf_counter()-t0a:.0f}s)", flush=True)
    return prec, T_ref, sym_group, src, sn, work


def main():
    global OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="")          # e.g. "P1,P3"
    ap.add_argument("--acqs", default="")           # e.g. "1,2"
    ap.add_argument("--trials", type=int, default=B.N_TRIALS)
    ap.add_argument("--mock-dev", action="store_true",
                    help="smoke mode: original 5 development scans as acq0 (pipeline check only; separate output namespace)")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    if a.mock_dev and not a.out:
        a.out = os.path.join(HERE, "results", "e8r_mockdev.json")   # NEVER the test namespace
    if a.mock_dev and a.out and "mock" not in os.path.basename(a.out).lower():
        sys.exit("ERROR: --mock-dev output must contain 'mock' in its filename "
                 "(smoke data may never enter the test namespace)")
    parts = set(x.strip() for x in a.parts.split(",") if x.strip())
    acqs = set(int(x) for x in a.acqs.split(",") if x.strip())
    if a.out:
        OUT = a.out
    else:
        OUT = os.path.join(HERE, "results", f"e8r_reacq.{os.getpid()}.json")  # race-proof
    n = 0
    while os.path.exists(OUT):
        n += 1
        base, ext = os.path.splitext(OUT)
        OUT = f"{base}.{int(time.time())}.{n}{ext or '.json'}"
    os.makedirs(os.path.dirname(OUT), exist_ok=True)

    role = "SMOKE run on DEVELOPMENT scans; NOT test data" if a.mock_dev \
        else "TEST set; e8e original 5 scans are DEVELOPMENT only"
    res = {"protocol": dict(
                role=role,
                mock_dev=bool(a.mock_dev), expected_n_trials=a.trials,
                n_trials=a.trials, success=B.SUCCESS,
                seeds=f"identical to e8e: default_rng({B.SEED0}+si*1000), same draw order -> paired per trial index",
                arms="e8e 7 arms; CALIB profiles FROZEN (no per-acquisition retuning)",
                reference="per-acquisition best-of PCA-24 + prog ICP 15/5/2/1 vs cached 1M STEP cloud",
                stats_unit="part -> acquisition -> computational trial (nested; 15x10 != 150 independent)",
                p2stem=P2STEM), "acquisitions": {}}

    items = []
    if a.mock_dev:
        for Ptag in (parts or P2STEM):
            si = STEM2SI[P2STEM[Ptag]]
            items.append((Ptag, 0, "dev", None, os.path.join(E.DATA, f"{si}.asc")))
    else:
        items = find_acquisitions(REACQ_DIR, parts, acqs)
        seen = {(i[0], i[1], i[2], i[3]) for i in items}
        items += [i for i in stem_pattern_acquisitions(REACQ_DIR, parts, acqs)
                  if (i[0], i[1], i[2], i[3]) not in seen]
        if not items:
            sys.exit(f"no acquisitions found in {REACQ_DIR} "
                     f"(expected P{{1-5}}_acq{{1-3}}_YYYYMMDD.asc)")
        missing = [(p, k) for p in P2STEM for k in (1, 2, 3)
                   if (p, k) not in {(i[0], i[1]) for i in items}]
        if missing:
            print(f"NOTE: partial delivery — missing {missing} (continuing with {len(items)})", flush=True)

    import hashlib, subprocess
    def _sha(p):
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()[:16]
    try:
        git_rev = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                                 text=True, cwd=ROOT).stdout.strip()
    except Exception:
        git_rev = "n/a"
    res["protocol"].update(
        calib_snapshot=json.dumps(B.CALIB, sort_keys=True),
        geo_reg_snapshot=json.dumps(B.GEO_REG, sort_keys=True),
        success_snapshot=json.dumps(B.SUCCESS, sort_keys=True),
        seed0=B.SEED0, rot_range=B.ROT_RANGE, trans_frac=B.TRANS_FRAC,
        versions=dict(numpy=np.__version__, open3d=o3d.__version__),
        git_rev=git_rev)
    for stem in {P2STEM[i[0]] for i in items}:
        npz = os.path.join(HERE, "artifacts", f"e8_eval_{stem}_0p02_eval.npz")
        assert os.path.exists(npz), (
            f"missing deterministic eval cache {npz} — cad_clouds would fall back to "
            "UNSEEDED uniform mesh sampling; build the cache before running (see e8e)")
    ctx_cache = {}
    for Ptag, acq_idx, date, seq, path in items:
        stem = P2STEM[Ptag]; si = STEM2SI[stem]
        if stem not in ctx_cache:
            ev, tgt, _ = E.cad_clouds(stem)
            tgt_3mm = tgt.voxel_down_sample(3.0)
            part = A.load_parsed_part(os.path.join(E.PACK, f"{stem}_scaled.step"))
            tcad = A.TrimmedCAD(part)
            ext = float(np.linalg.norm(np.ptp(tcad.pts, axis=0)))
            guides = [m["pts"][np.random.default_rng(1).choice(len(m["pts"]), min(200, len(m["pts"])), replace=False)]
                      for m in part["supports"]]
            sel = greedy_select(tcad.feats, guides, criterion="e", target_size=8,
                                min_features=5, rng=np.random.default_rng(0))
            feats8 = [tcad.feats[j] for j in sel]
            feats_all = list(tcad.feats)
            REG = dict(B.GEO_REG, k_huber=ext * 0.012)
            ctx_cache[stem] = dict(ev=ev, tgt=tgt, tgt_3mm=tgt_3mm, feats8=feats8,
                                   feats_all=feats_all, REG=REG, ext=ext)
        ctx = ctx_cache[stem]
        prec, T_ref, sym_group, src, sn, work = process_acquisition(Ptag, acq_idx, path, ctx)
        prec["input_sha16"] = _sha(path)
        key = f"{Ptag}_acq{acq_idx}" + (f"_{date}" if date else "") + (f"_{seq}" if seq else "")
        res["acquisitions"][key] = prec      # inserted BEFORE trial loop: crash-safe snapshots
        cal = B.CALIB[si]
        feats_cal = ctx["feats8"] if cal["sel"] == "e8" else ctx["feats_all"]
        ev, tgt, tgt_3mm, feats8, feats_all, REG, ext = (ctx["ev"], ctx["tgt"],
            ctx["tgt_3mm"], ctx["feats8"], ctx["feats_all"], ctx["REG"], ctx["ext"])
        rng = np.random.default_rng(B.SEED0 + si * 1000)   # SAME seeds as e8e dev run
        for tr in range(a.trials):
            ax = rng.normal(size=3); ax /= np.linalg.norm(ax)
            ang = rng.uniform(*B.ROT_RANGE)
            Rg = Rot.from_rotvec(ax * np.deg2rad(ang)).as_matrix()
            tg = rng.uniform(-1, 1, 3) * B.TRANS_FRAC * ext
            G = np.eye(4); G[:3, :3] = Rg; G[:3, 3] = tg
            Ginv = np.linalg.inv(G)
            T_exp = T_ref @ Ginv
            pts_p = src @ Rg.T + tg
            nrm_p = sn @ Rg.T
            w_p = o3d.geometry.PointCloud()
            w_p.points = o3d.utility.Vector3dVector(pts_p)
            w_p.normals = o3d.utility.Vector3dVector(nrm_p)
            s3_p = w_p.voxel_down_sample(3.0)
            if not s3_p.has_normals():
                s3_p.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=8.0, max_nn=30))
            n3 = np.asarray(s3_p.normals); n3 /= np.maximum(np.linalg.norm(n3, axis=1, keepdims=True), 1e-9)
            s3_p.normals = o3d.utility.Vector3dVector(n3)
            nw = np.asarray(w_p.normals); nw /= np.maximum(np.linalg.norm(nw, axis=1, keepdims=True), 1e-9)
            w_p.normals = o3d.utility.Vector3dVector(nw)
            pts_p, nrm_p = np.asarray(w_p.points), np.asarray(w_p.normals)
            row = dict(trial=tr, ang_deg=float(ang), t_norm_mm=float(np.linalg.norm(tg)))
            t0 = time.perf_counter()
            T0_shared = B.coarse_init(w_p, tgt, s3_p, tgt_3mm)
            row["init"] = dict(runtime_s=time.perf_counter() - t0,
                               **E.p2m(pts_p, T0_shared, ev),
                               **dict(zip(("rre_deg", "tte_mm"),
                                          B.pose_err_sym(T0_shared, T_exp, sym_group))))
            row.update(run_arm_set(pts_p, nrm_p, w_p, s3_p, tgt, tgt_3mm, T0_shared, ev,
                                   feats8, feats_all, feats_cal, cal, REG, sym_group, T_exp))
            prec["trials"].append(row)
            res["acquisitions"][key] = prec
            line = " ".join(f"{k}={row[k]['rre_deg']:.2f}deg/{'Y' if row[k]['success'] else 'N'}"
                            for k in ("icp_p2plane", "geop2e_e8", "geop2e_cal_oracle") if k in row)
            print(f"  trial{tr:02d} ang={ang:.0f}deg | {line}", flush=True)
            json.dump(res, open(OUT, "w"), default=float, indent=1)
        json.dump(res, open(OUT, "w"), default=float, indent=1)
    print("saved", OUT)


if __name__ == "__main__":
    main()
