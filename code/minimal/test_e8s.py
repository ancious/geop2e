"""test_e8s — test suite for the yaw-anchor route (P1 pilot).

T1 geometry repair invariants (5 parts, repaired vs legacy parse + FIM invariance)
T2 synthetic anchor suite (accuracy / partial arcs / refusal / phantom / empty)
T3 real-acquisition anchor (3 plate acquisitions, unperturbed; independent
   bore-angle validation; anchor-removal negative control -> must refuse)
T4 end-to-end trials (3 acquisitions x {unperturbed + 10 perturbed G-replay} ->
   yaw_anchor_only must reach the TRUE basin (bore ~0 deg) with status resolved)

Run: python test_e8s.py [--only t1|t2|t3|t4]      exit 0 = all pass
Caches: results/e8s_cache/*.npz|json (coarse inits, parsed parts are re-derived
from STEP each run; clouds cached in-memory per process).
"""
from __future__ import annotations
import os, sys, json, time, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import e8s_yawsolve as S
import e8_print_scans as E
import e8e_bench as B
from solver import register

ROOT = os.path.dirname(os.path.dirname(HERE))
REACQ = os.path.join(ROOT, "data", "五件_reacq_202611")
CACHE = os.path.join(HERE, "results", "e8s_cache")
os.makedirs(CACHE, exist_ok=True)
ACQS = ["21644_aa203dc5_3_acq1_20261105.asc",
        "21644_aa203dc5_3_acq2_20261105.asc",
        "21644_aa203dc5_3_acq3_20261111.asc"]
STEM = S.STEM_PLATE

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))
    return bool(ok)


# ------------------------------------------------------------------ shared prep
_step = None
def step_path():
    return os.path.join(E.PACK, f"{STEM}_scaled.step")

_part_cache = {}
def plate_part():
    if "fixed" not in _part_cache:
        _part_cache["fixed"] = S.load_parsed_part_fixed(step_path())
    return _part_cache["fixed"]


def clouds(asc_name, nmax=400000):
    """Load acquisition, return (work pts, work nrm, raw pts, raw nrm, n_raw)."""
    key = asc_name.replace(".asc", "")
    f = os.path.join(CACHE, key + ".npz")
    if os.path.exists(f):
        z = np.load(f)
        return z["wp"], z["wn"], z["rp"], z["rn"], int(z["n_raw"])
    import e8r_reacq as R
    pts, nrm, n_raw = R.load_asc(os.path.join(REACQ, asc_name))
    rp, rn = (pts.copy(), nrm.copy())
    if len(rp) > nmax:
        idx = np.random.default_rng(7).choice(len(rp), nmax, replace=False)
        rp, rn = rp[idx], rn[idx]
    work, _ = E.clean_downsample(pts, nrm)
    wp = np.asarray(work.points); wn = np.asarray(work.normals)
    wn /= np.maximum(np.linalg.norm(wn, axis=1, keepdims=True), 1e-9)
    np.savez_compressed(f, wp=wp, wn=wn, rp=rp, rn=rn, n_raw=n_raw)
    return wp, wn, rp, rn, n_raw


_tgt_cache = {}
def cad_ctx():
    if "ctx" not in _tgt_cache:
        ev, tgt, area = E.cad_clouds(STEM)
        tgt_3mm = tgt.voxel_down_sample(3.0)
        _tgt_cache["ctx"] = (ev, tgt, tgt_3mm)
    return _tgt_cache["ctx"]


def coarse_init_cached(wp, wn, tag):
    f = os.path.join(CACHE, f"coarse_{tag}.npy")
    if os.path.exists(f):
        return np.load(f)
    import open3d as o3d
    ev, tgt, tgt_3mm = cad_ctx()
    w = o3d.geometry.PointCloud()
    w.points = o3d.utility.Vector3dVector(wp); w.normals = o3d.utility.Vector3dVector(wn)
    s3 = w.voxel_down_sample(3.0)
    if not s3.has_normals():
        s3.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=8.0, max_nn=30))
    T0 = B.coarse_init(w, tgt, s3, tgt_3mm)
    np.save(f, T0)
    return T0


def reg_kw(ext):
    return dict(B.GEO_REG, k_huber=ext * 0.012)


# independent validator: bore angle of a posed cloud (per-cloud PCA axis;
# reference direction = CAD +y projected). NOT used by the estimator.
def bore_angle_of(T, pts, nrm, ax=None, center=None):
    q = pts @ T[:3, :3].T + T[:3, 3]
    nn = nrm @ T[:3, :3].T
    if ax is None:
        ax = np.array([1.0, 0.0, 0.0])   # CAD disk axis (known); per-cloud PCA tilts corrupt angles
    ax = ax / np.linalg.norm(ax)
    # ORIGIN = the CAD disk-axis center (astra A2: subtracting the scan centroid
    # injected a ~1deg convention error into the frozen floors)
    c0 = center if center is not None else np.zeros(3)
    X = q - c0
    e1 = np.array([0.0, 1.0, 0.0]); e1 = e1 - (e1 @ ax) * ax; e1 /= np.linalg.norm(e1)
    e2 = np.cross(ax, e1)
    u, v = X @ e1, X @ e2
    r = np.hypot(u, v); ang = np.degrees(np.arctan2(v, u)) % 360.0
    wall = (np.abs(nn @ ax) < 0.4) & (r > 35) & (r < 49) & (np.abs(X @ ax) < 6.5)
    if wall.sum() < 100:
        return None, int(wall.sum())
    A = np.deg2rad(ang[wall])
    coh = float(np.hypot(np.sin(A).mean(), np.cos(A).mean()))
    if coh < 0.8:
        return None, int(wall.sum())
    # unbiased estimator for PARTIAL arcs: Kasa algebraic circle fit to the wall
    # points (both bore radii share one center). The circular MEAN of an
    # asymmetric arc is biased (measured 1.3-1.6deg on acq1).
    y, z = u[wall], v[wall]
    Amat = np.column_stack([y, z, np.ones_like(y)])
    bb = y ** 2 + z ** 2
    try:
        sol, *_ = np.linalg.lstsq(Amat, bb, rcond=None)
        cy, cz = 0.5 * sol[0], 0.5 * sol[1]
        rad = np.sqrt(sol[2] + cy ** 2 + cz ** 2)
        if not (4.5 < rad < 7.5):
            return None, int(wall.sum())
        m = float(np.degrees(np.arctan2(cz, cy)) % 360.0)
        return (m if m <= 180 else m - 360), int(wall.sum())
    except np.linalg.LinAlgError:
        return None, int(wall.sum())


# ================================================================== T1
def t1():
    print("== T1: geometry repair invariants (5 parts) ==")
    import e6_auto as A
    stems = {"21644_aa203dc5_3", "52890_7ae554d9_1", "29726_73b01e1f_0",
             "21638_0a984848_73", "25365_14519ce1_0"}
    expect = {"21644_aa203dc5_3": dict(supports=13, planes=6,
                levels={"x": {-5.7276, +5.7276}}, nodup="+1.1455 once"),
              "52890_7ae554d9_1": dict(supports=10, levels={"y": {-74.0, +74.0}}),
              "29726_73b01e1f_0": dict(supports=16, nodup="+36.982 once",
                levels={"y": {-34.516, +34.516, -39.446, +39.446}}),
              "21638_0a984848_73": dict(supports=15, levels={"x": {-24.667, +24.667, -10.571, +10.571}}),
              "25365_14519ce1_0": dict(supports=13)}
    for st in sorted(stems):
        sp = os.path.join(E.PACK, f"{st}_scaled.step")
        fixed = S.load_parsed_part_fixed(sp)
        legacy = A.load_parsed_part(sp)
        rep = S.verify_supports(fixed, tol_mm=0.05)
        check(f"T1 {st[:5]} guides-on-equation", rep["ok"],
              f"bad={[r['support'] for r in rep['bad']]}")
        exp = expect[st]
        check(f"T1 {st[:5]} support count {len(fixed['supports'])} (legacy {len(legacy['supports'])})",
              len(fixed["supports"]) == exp["supports"])
        if "levels" in exp:
            for axname, want in exp["levels"].items():
                got = set()
                for m in fixed["supports"]:
                    if m["feat"].kind != "plane":
                        continue
                    n = m["feat"].normal / np.linalg.norm(m["feat"].normal)
                    d = m["feat"].d
                    # resolve plane offset along +/- axis
                    off = -d / (n[{"x": 0, "y": 1, "z": 2}[axname]])
                    if abs(abs(n[{"x": 0, "y": 1, "z": 2}[axname]]) - 1) < 1e-6:
                        got.add(round(off, 2))
                ok = all(any(abs(g - w) < 0.01 for g in got) for w in want)
                check(f"T1 {st[:5]} plane levels {axname}={sorted(want)}", ok, f"got={sorted(got)}")
        if "nodup" in exp:
            vals = []
            ax = {"+1.1455": (0, 1.1455), "+36.982": (0, 36.982)}[exp["nodup"].split()[0]]
            for m in fixed["supports"]:
                if m["feat"].kind != "plane":
                    continue
                n = m["feat"].normal / np.linalg.norm(m["feat"].normal)
                if abs(abs(n[ax[0]]) - 1) < 1e-6:
                    off = -m["feat"].d / n[ax[0]]
                    if abs(abs(off) - ax[1]) < 0.01:
                        vals.append(round(off, 3))
            check(f"T1 {st[:5]} duplicate eliminated ({exp['nodup']})", len(vals) == 1, f"found={vals}")
        # FIM invariance vs legacy (full guide FIM)
        def fim(part):
            H = np.zeros((6, 6))
            for m in part["supports"]:
                J = m["feat"].compute_jacobian(m["pts"])
                H += J.T @ J
            return H
        Hf, Hl = fim(fixed), fim(legacy)
        rel = float(np.linalg.norm(Hf - Hl) / np.linalg.norm(Hl))
        check(f"T1 {st[:5]} full-guide FIM invariant", rel < 1e-10, f"rel={rel:.2e}")
    return all(ok for n, ok, d in RESULTS if n.startswith("T1"))


# ================================================================== T2

def _kang(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)


def _synth_bore(rng, prof, phi0_deg, arc_deg, noise=0.05, n_per_wall=800, phantom=None):
    """Module-level synthetic bore generator (no closures over test locals)."""
    lever = float(prof["lever"])
    pts, nrm = [], []
    off = rng.uniform(0, 2 * np.pi)   # ONE offset per call: a single contiguous visible arc
    for w in prof["walls"]:
        for lo, hi in w["intervals"]:
            n = max(int(n_per_wall * (hi - lo) / 6.0), 60)
            psi = rng.uniform(0, np.deg2rad(arc_deg), n) + off
            x = rng.uniform(lo, hi, n)
            rr = w["r"] + rng.normal(0, noise, n)
            cy, cz = lever * np.cos(np.deg2rad(phi0_deg)), lever * np.sin(np.deg2rad(phi0_deg))
            pts.append(np.stack([x, cy + rr * np.cos(psi), cz + rr * np.sin(psi)], 1))
            nrm.append(np.stack([np.zeros(n), np.cos(psi), np.sin(psi)], 1))
    if phantom is not None:
        pp, pr = phantom
        cy, cz = lever * np.cos(np.deg2rad(pp)), lever * np.sin(np.deg2rad(pp))
        n = 600
        psi = rng.uniform(0, 2 * np.pi, n)
        x = rng.uniform(-4, 4, n)
        rr = pr + rng.normal(0, noise, n)
        pts.append(np.stack([x, cy + rr * np.cos(psi), cz + rr * np.sin(psi)], 1))
        nrm.append(np.stack([np.zeros(n), np.cos(psi), np.sin(psi)], 1))
    nb = 3000
    y = rng.uniform(-70, 70, nb); z = rng.uniform(-70, 70, nb)
    pts.append(np.stack([np.full(nb, 5.7), y, z], 1))
    nrm.append(np.tile([1.0, 0, 0], (nb, 1)))
    return np.vstack(pts), np.vstack(nrm)


def _direct_bore(p, n, prof):
    ax = prof["axis"]; rel = p - prof["center"]; xa = rel @ ax
    perp = rel - np.outer(xa, ax); r = np.linalg.norm(perp, axis=1)
    wall = (r > 35) & (r < 49) & (np.abs(n @ ax) < 0.4)
    if wall.sum() < 30:
        return None
    A = np.deg2rad(np.degrees(np.arctan2(perp[wall, 2], perp[wall, 1])))
    return float(np.degrees(np.arctan2(np.sin(A).mean(), np.cos(A).mean())) % 360.0)


def t2():
    print("== T2: synthetic anchor suite ==")
    part = plate_part()
    prof = S.anchor_profile(part)
    check("T2 profile derived", prof is not None and len(prof["walls"]) >= 1,
          f"lever={prof['lever']:.3f} walls={[(w['r'], w['intervals']) for w in prof['walls']]}")
    rng = np.random.default_rng(11)
    for phi0 in (0.0, 97.0, 241.5):
        p, n = _synth_bore(rng, prof, phi0, arc_deg=360.0)
        d = _direct_bore(p, n, prof)
        res = S.fit_anchor(p, n, prof, n_resample=200)
        ok = (res["status"] == "ok" and _kang(res["angle_deg"], phi0) < 0.15
              and (res["ci95_halfwidth_deg"] == res["ci95_halfwidth_deg"])  # not nan
              and res["ci95_halfwidth_deg"] <= 0.20)
        check(f"T2 full arc phi={phi0}", ok,
              f"direct={d:.2f} fit={res.get('angle_deg', float('nan')):.3f} ci={res.get('ci95_halfwidth_deg', float('nan')):.3f}")
    for arc, name in ((140.0, "partial arc 140deg"), (35.0, "short arc 35deg")):
        p, n = _synth_bore(rng, prof, 41.0, arc_deg=arc)
        d = _direct_bore(p, n, prof)
        res = S.fit_anchor(p, n, prof, n_resample=200)
        if arc >= 120:
            ok = res["status"] == "ok" and _kang(res["angle_deg"], 41.0) < 0.3
        else:
            ok = (res["status"] in ("anchor_ambiguous", "anchor_missing")
                  or res.get("ci95_halfwidth_deg", 9) > 0.20)
        check(f"T2 {name}", ok,
              f"direct={d:.2f} fit={res.get('angle_deg', float('nan'))} status={res['status']} ci={res.get('ci95_halfwidth_deg', float('nan'))}")
    p, n = _synth_bore(rng, prof, 41.0, arc_deg=360.0, phantom=(191.0, 9.3))
    d = _direct_bore(p, n, prof)
    res = S.fit_anchor(p, n, prof, n_resample=200)
    ok = (res["status"] == "anchor_ambiguous"
          or (res["status"] == "ok" and _kang(res["angle_deg"], 41.0) < 0.3))
    check("T2 wrong-radius phantom not chosen", ok,
          f"direct={d} fit={res.get('angle_deg', float('nan'))} status={res['status']}")
    # valid-radius competing cluster (astra call-5 mandatory regression): a
    # runner at +150deg with a CORRECT radius signature and ~37% of the winner's
    # evidence must be DETECTED by the resampling (switches -> refusal or wide
    # spread), not reported as a tiny-spread single-cluster solution.
    # (i) comparable-share valid-radius competitor -> refusal (full-fit gate or
    #     resample switches; both are competing-evidence detections)
    rng3 = np.random.default_rng(21)
    p, n = _synth_bore(rng3, prof, 41.0, arc_deg=360.0)
    p2, n2 = _synth_bore(rng3, prof, 191.0, arc_deg=360.0, n_per_wall=700)
    keep2 = np.abs(np.linalg.norm(p2[:, 1:] - prof["center"][1:], axis=1) - prof["lever"]) < prof["r_max"] + 3
    pc = np.vstack([p, p2[keep2]]); nc = np.vstack([n, n2[keep2]])
    res = S.fit_anchor(pc, nc, prof, n_resample=300)
    detected = (res["status"] == "anchor_ambiguous"
                and (res.get("reason") in ("competing_cluster_fullfit", "competing_cluster_resamples")
                     or res.get("mode_switch_frac", 0) > 0.2))
    check("T2 comparable valid-radius competitor refused", detected,
          f"status={res['status']} reason={res.get('reason')} switch={res.get('mode_switch_frac')}")
    # (ii) sub-gate competitor (~23% share, concentrated) -> correct winner, no
    #      false ambiguity (the competitor is real evidence but loses honestly)
    rng4 = np.random.default_rng(21)
    p, n = _synth_bore(rng4, prof, 41.0, arc_deg=360.0)
    p2, n2 = _synth_bore(rng4, prof, 191.0, arc_deg=90.0, n_per_wall=350)
    keep2 = np.abs(np.linalg.norm(p2[:, 1:] - prof["center"][1:], axis=1) - prof["lever"]) < prof["r_max"] + 3
    pc = np.vstack([p, p2[keep2]]); nc = np.vstack([n, n2[keep2]])
    res = S.fit_anchor(pc, nc, prof, n_resample=300)
    check("T2 sub-gate competitor loses honestly", res["status"] == "ok" and _kang(res.get("angle_deg", 999), 41.0) < 0.15,
          f"status={res['status']} angle={res.get('angle_deg')} spread={res.get('ci95_halfwidth_deg')}")
    # astra call-6 dense-block counterexample (their /tmp/e8s_c6_acceptance_probe.py
    # construction): dense slivers concentrate hundreds of points in ~1 cell so
    # block multiplicity spikes flip the selector in ~12% of draws — BELOW the
    # full-fit gate. The resampling must SEE those switches (regression fails
    # with switch=0 if the population ever reverts to winner-only).
    def dense(phi_deg, count):
        phi = np.deg2rad(phi_deg)
        psi = phi + .3 + rng5.uniform(-.0003, .0003, count)
        x = rng5.uniform(2.2, 2.3, count)
        r = prof["walls"][0]["r"] + rng5.normal(0, .001, count)
        return (np.column_stack([x, prof["lever"] * np.cos(phi) + r * np.cos(psi),
                                 prof["lever"] * np.sin(phi) + r * np.sin(psi)]),
                np.column_stack([np.zeros(count), np.cos(psi), np.sin(psi)]))
    rng5 = np.random.default_rng(21)
    p, n = _synth_bore(rng5, prof, 41.0, arc_deg=360.0)
    p2, n2 = _synth_bore(rng5, prof, 191.0, arc_deg=360.0, n_per_wall=60)
    pw, nw = dense(41.0, 700)
    pr, nr = dense(191.0, 900)
    pc = np.vstack([p, p2, pw, pr]); nc = np.vstack([n, n2, nw, nr])
    res = S.fit_anchor(pc, nc, prof, n_resample=1000)
    sw = res.get("mode_switch_frac") or 0.0
    rf = res.get("draw_refusal_frac") or 0.0
    seen = (res["status"] == "anchor_ambiguous"
            and res.get("reason") in ("competing_cluster_resamples", "draw_refusals")) \
        or sw > 0.05 or rf > 0.02
    check("T2 dense-block runner: resampling sees switches", seen,
          f"status={res['status']} reason={res.get('reason')} switch={sw} refusal={rf}")
    rng2 = np.random.default_rng(3)
    p, n = _synth_bore(rng2, prof, 41.0, arc_deg=360.0)
    nbore = np.linalg.norm(p[:, 1:] - prof["center"][1:], axis=1)
    p2 = p[(np.abs(nbore - prof["lever"]) > prof["r_max"] + 4.0)]
    n2 = n[:len(p2)] if len(p2) < len(p) else n
    res = S.fit_anchor(p2, n2, prof, n_resample=100)
    check("T2 anchor removed -> missing", res["status"] == "anchor_missing", f"status={res['status']}")
    return all(ok for nm, ok, d_ in RESULTS if nm.startswith("T2"))



# ================================================================== T3
# Independent truth-basin references (frozen 2026-11-13):
#  - acq1/acq3: bore-angle readout of the regrade-verified truth-basin ICP poses
#    (attractor trials 0/1/4 and 5; consistent to 0.01deg across trials).
#  - acq2: bore-region data incoherent for angle readout (coherence 0.25);
#    cross-check = astra's independent robust center fit (call 1): 296.878deg.
TRUTH_FLOOR = {"acq1": 0.16, "acq3": 0.048}   # CAD-origin readout (astra A2 fix); acq1 mean of trials 0/1/4
ASTRA_ANGLE = {"acq2": 296.878}


def t3():
    print("== T3: real-acquisition anchor (unperturbed) ==")
    part = plate_part(); prof = S.anchor_profile(part)
    for asc in ACQS:
        tag = "acq" + asc.split("_acq")[1][0]
        wp, wn, rp, rn, n_raw = clouds(asc)
        T0 = coarse_init_cached(wp, wn, f"{STEM}_{tag}_unpert")
        ext = float(np.linalg.norm(np.ptp(wp, axis=0)))
        out = S.solve_yaw_pose(wp, wn, T0, part, prof, reg_kw(ext))
        if out["status"] != "resolved":
            check(f"T3 {tag} resolved", False, f"status={out['status']} anchor={out.get('anchor')}")
            continue
        T = np.array(out["T"])
        ci = out["anchor"]["ci95_halfwidth_deg"]
        if tag in TRUTH_FLOOR:
            ang_post, npost = bore_angle_of(T, rp, rn, prof["axis"], prof["center"])
            ok = ang_post is not None and abs(ang_post - TRUTH_FLOOR[tag]) <= 0.3
            check(f"T3 {tag} lands in truth basin", ok,
                  f"post={ang_post} vs floor={TRUTH_FLOOR[tag]} ci={ci:.3f} t={out['t_total']:.1f}s")
        else:
            ok = abs(out["anchor"]["angle_deg"] - ASTRA_ANGLE[tag]) <= 0.5
            check(f"T3 {tag} angle matches independent fit", ok,
                  f"module={out['anchor']['angle_deg']:.2f} vs astra={ASTRA_ANGLE[tag]} ci={ci:.3f} t={out['t_total']:.1f}s")
        check(f"T3 {tag} runtime<=30s", out["t_total"] <= 30.0, f"{out['t_total']:.1f}s")
    # unified final-pose criterion: inlier fraction of annulus wall candidates
# within 0.6mm of the TRUE CAD bore surface (bore at +y, angle 0). Calibrated:
# truth-basin poses 0.18-0.19, flipped reference 0.00, garbage -> no candidates.
    # negative control: bore points removed under a coarse pose -> must refuse
    asc = ACQS[0]
    wp, wn, rp, rn, n_raw = clouds(asc)
    T0 = coarse_init_cached(wp, wn, f"{STEM}_acq1_unpert")
    q = rp @ T0[:3, :3].T + T0[:3, 3]; nnr = rn @ T0[:3, :3].T
    r_ax = np.linalg.norm(q[:, 1:] - prof["center"][1:], axis=1)
    keep = np.abs(r_ax - prof["lever"]) > prof["r_max"] + 4.0
    res = S.fit_anchor(q[keep], nnr[keep], prof, n_resample=100)
    check("T3 anchor-removal negative control refuses", res["status"] == "anchor_missing",
          f"status={res['status']}")
    return all(ok for nm, ok, d in RESULTS if nm.startswith("T3"))


def bore_inlier_frac(Tx, pts, nrm, prof):
    q = pts @ Tx[:3, :3].T + Tx[:3, 3]; nn = nrm @ Tx[:3, :3].T
    ax = prof["axis"]; rel = q - prof["center"]; xa = rel @ ax
    perp = rel - np.outer(xa, ax)
    r = np.linalg.norm(perp, axis=1)
    wr = S._wall_radius_for(prof, xa)
    m = (np.abs(r - prof["lever"]) < prof["r_max"] + 3) & (np.abs(nn @ ax) < 0.4) & np.isfinite(wr) & (np.abs(xa) < 6.5)
    if m.sum() < 100:
        return None, int(m.sum())
    ang = np.degrees(np.arctan2(perp[m, 2], perp[m, 1]))
    L = prof["lever"]
    d = np.deg2rad(ang)
    r_ax = np.sqrt(r[m] ** 2 + L ** 2 - 2 * r[m] * L * np.cos(d))
    return float(np.mean(np.abs(r_ax - wr[m]) < 0.6)), int(m.sum())





# ================================================================== T4
def t4():
    print("== T4: end-to-end trials (G replay, yaw_anchor_only) ==")
    import open3d as o3d
    from scipy.spatial.transform import Rotation as Rot
    part = plate_part(); prof = S.anchor_profile(part)
    shard = json.load(open(os.path.join(HERE, "results", "e8r_shard_P2_21644.json")))
    n_ok = n_tot = 0
    arch = []
    for asc in ACQS:
        tag = "acq" + asc.split("_acq")[1][0]
        wp, wn, rp, rn, n_raw = clouds(asc)
        # EXACT e8r trial extent (astra A5.4 + call-4): e8r uses the CAD
        # support-cloud extent (e8r_reacq.py:321), NOT the scan ext_obs.
        # Reverse-solved from all 30 stored t_norm values: 209.616287747749,
        # equal to the local legacy-parse extent to 1e-14.
        if "EXT_CAD" not in globals():
            import e6_auto as A
            _p = A.load_parsed_part(os.path.join(E.PACK, f"{STEM}_scaled.step"))
            globals()["EXT_CAD"] = float(np.linalg.norm(
                np.ptp(np.vstack([m_["pts"] for m_ in _p["supports"]]), axis=0)))
        ext = EXT_CAD
        meta = shard["acquisitions"][f"P2_{tag}_20{'261105' if '1105' in asc else '261111'}"]
        kw = reg_kw(ext)
        rows = []
        for mode in ["unpert"] + [f"t{i}" for i in range(10)]:
            if mode == "unpert":
                pts_p, nrm_p = wp.copy(), wn.copy()
                tagc = f"{STEM}_{tag}_unpert"
            else:
                ti = int(mode[1:])
                rng = np.random.default_rng(B.SEED0 + 2 * 1000)
                Rg = np.eye(4)
                for k in range(ti + 1):
                    axv = rng.normal(size=3); axv /= np.linalg.norm(axv)
                    ang = rng.uniform(*B.ROT_RANGE)
                    Rg = Rot.from_rotvec(axv * np.deg2rad(ang)).as_matrix()
                    tg = rng.uniform(-1, 1, 3) * B.TRANS_FRAC * ext
                pts_p = wp @ Rg.T + tg; nrm_p = wn @ Rg.T
                tagc = f"{STEM}_{tag}_{mode}"
            T0 = coarse_init_cached(pts_p, nrm_p, tagc)
            out = S.solve_yaw_pose(pts_p, nrm_p, T0, part, prof, kw)
            row = dict(mode=mode, status=out["status"], t=out.get("t_total"),
                      body=out.get("body"), anchor={k: v for k, v in out.get("anchor", {}).items()
                                                    if not isinstance(v, list)},
                      T=out.get("T"))
            if mode != "unpert":
                st = meta["trials"][int(mode[1:])]
                assert abs(ang - st["ang_deg"]) < 1e-6 and \
                    abs(np.linalg.norm(tg) - st["t_norm_mm"]) < 1e-4, \
                    f"replay mismatch {tag}/{mode}"
            if out["status"] == "resolved":
                if mode == "unpert":
                    pr_p, nr_p = rp, rn
                else:
                    pr_p = rp @ Rg.T + tg; nr_p = rn @ Rg.T
                frac, ncand = bore_inlier_frac(np.array(out["T"]), pr_p, nr_p, prof)
                row["bore_inlier"] = frac
                row["pass"] = frac is not None and frac >= 0.10
            else:
                # honest abstention (astra's own status framework): ambiguity /
                # missing-anchor refusals are correct behavior, NOT failures;
                # the kill criterion is a FALSE resolved, which pass=False here
                # would misreport as a wrong answer.
                row["pass"] = out["status"] in ("anchor_ambiguous", "anchor_missing",
                                                "body_unresolved")
            rows.append(row)
            arch.append(dict(acq=tag, **{k: v for k, v in row.items() if k != "T"},
                             T=row.get("T")))
            n_tot += 1; n_ok += bool(row.get("pass"))
        print(f"  {tag}: " + " ".join(
            f"{r['mode']}:{'Y' if r.get('pass') else 'N'}" +
            (f"({r['bore_inlier']:.2f})" if r.get("bore_inlier") is not None else
             (f"[{r['status']}]" if r["status"] != "resolved" else "")) for r in rows))
    n_res = sum(1 for r in arch if r["status"] == "resolved" and r.get("bore_inlier") is not None and r["bore_inlier"] >= 0.10)
    n_abs = sum(1 for r in arch if r.get("pass") and r["status"] != "resolved")
    check("T4 33/33 correct-or-honest-abstention + resolution floor (astra cond.1)",
          n_ok == n_tot and n_res + n_abs == n_tot and n_res >= 32,
          f"resolved+verified={n_res} (floor 32) abstentions={n_abs} (of {n_tot})")
    json.dump(dict(n_ok=n_ok, n_tot=n_tot, trials=arch),
              open(os.path.join(CACHE, "t4_archive.json"), "w"), default=float)
    return n_ok == n_tot



# ================================================================== T5
def _body_asserts_ok(out, prof, rp, rn):
    """Resolved results must carry a body that ACTUALLY verifies (astra call-4 C3:
    polarity was merely printed before)."""
    b = out.get("body", {})
    if not (b.get("explained_frac", 0) >= 0.8 and b.get("tilt_deg", 90) < 1.0
            and b.get("polarity_ratio", 0) >= 1.5 and b.get("resid_med_mm", 99) < 0.5):
        return False, b
    frac, _ = bore_inlier_frac(np.array(out["T"]), rp, rn, prof)
    return (frac is not None and frac >= 0.10), b


def t5():
    print("== T5: adversarial tests (astra rejection cases, hardened) ==")
    part = plate_part(); prof = S.anchor_profile(part)
    wp, wn, rp, rn, _ = clouds(ACQS[0])
    T0 = coarse_init_cached(wp, wn, f"{STEM}_acq1_unpert")
    ext = float(np.linalg.norm(np.ptp(wp, axis=0)))

    def run(label, Tmod=None, expect="recovered-or-refused"):
        out = S.solve_yaw_pose(wp, wn, (Tmod @ T0) if Tmod is not None else T0,
                               part, prof, reg_kw(ext))
        if out["status"] == "resolved":
            ok, b = _body_asserts_ok(out, prof, rp, rn)
            check(f"T5 {label}", ok,
                  f"status=resolved body={{explained:{b.get('explained_frac')}, tilt:{b.get('tilt_deg')}, pol:{b.get('polarity_ratio')} fwd/rev}}")
        else:
            check(f"T5 {label}", True, f"status={out['status']} (refused)")
        return out

    F = S._rot_about(np.array([0.0, 1.0, 0.0]), 180.0, prof["center"])
    for i, asc in enumerate(ACQS):
        pass
    # flipped / axially-shifted inits on all three acquisitions
    for asc in ACQS:
        tag = "acq" + asc.split("_acq")[1][0]
        wp, wn, rp, rn, _ = clouds(asc)
        T0 = coarse_init_cached(wp, wn, f"{STEM}_{tag}_unpert")
        ext = float(np.linalg.norm(np.ptp(wp, axis=0)))
        for label, Tmod in (("flipped-init", F),):
            out = S.solve_yaw_pose(wp, wn, Tmod @ T0, part, prof, reg_kw(ext))
            if out["status"] == "resolved":
                ok, b = _body_asserts_ok(out, prof, rp, rn)
                check(f"T5 {tag} {label}", ok,
                      f"resolved; body explained={b.get('explained_frac')} tilt={b.get('tilt_deg')} pol={b.get('polarity_ratio')}")
            else:
                check(f"T5 {tag} {label}", True, f"status={out['status']} (refused)")
        for dx in (11.455, 3.896):
            M = np.eye(4); M[0, 3] = dx
            out = S.solve_yaw_pose(wp, wn, M @ T0, part, prof, reg_kw(ext))
            if out["status"] == "resolved":
                ok, b = _body_asserts_ok(out, prof, rp, rn)
                check(f"T5 {tag} axial+{dx}mm", ok,
                      f"resolved; body explained={b.get('explained_frac')} resid={b.get('resid_med_mm')}")
            else:
                check(f"T5 {tag} axial+{dx}mm", True, f"status={out['status']} (refused)")

    # 2-deg tilt applied to a resolved solution: GATE-ONLY counterexample
    out = S.solve_yaw_pose(wp, wn, T0, part, prof, reg_kw(ext))
    Tf = np.array(out["T"])
    Rt = S._rot_about(np.array([0.0, 1.0, 0.0]), 2.0, prof["center"])
    q = (rp @ Tf[:3, :3].T + Tf[:3, 3]) @ Rt[:3, :3].T + Rt[:3, 3]
    nn = (rn @ Tf[:3, :3].T) @ Rt[:3, :3].T
    cen_atk, _ = S.fit_axis_center(q, nn, prof, 74.0)
    ok_t, b_t = S.verify_body(q, nn, part, prof, cen_atk if cen_atk is not None else prof["center"])
    check("T5 2deg tilt gate-only rejected", not ok_t,
          f"tilt={b_t.get('tilt_deg')} explained={b_t.get('explained_frac')}")

    # bore-centered yaw rotation attack
    bore_c = prof["center"] + np.array([0.0, prof["lever"], 0.0])
    Rb = S._rot_about(prof["axis"], 180.0, bore_c)
    T_attack = Rb @ Tf
    q = rp @ T_attack[:3, :3].T + T_attack[:3, 3]
    nn = rn @ T_attack[:3, :3].T
    frac, _ = bore_inlier_frac(T_attack, rp, rn, prof)
    cen_atk, _ = S.fit_axis_center(q, nn, prof, 74.0)
    ok_b, b_b = S.verify_body(q, nn, part, prof, cen_atk if cen_atk is not None else prof["center"] + np.array([0, 83.0, 0]))
    check("T5 bore-rotation attack rejected by combined criterion",
          (frac is None or frac >= 0.10) and not ok_b,
          f"bore_inlier={frac if frac is None else round(frac, 3)} body_ok={ok_b} center_err={b_b.get('center_err_mm')}")
    return all(ok for nm, ok, d in RESULTS if nm.startswith("T5"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    todo = a.only.split(",") if a.only else ["t1", "t2", "t3", "t4", "t5"]
    fns = dict(t1=t1, t2=t2, t3=t3, t4=t4, t5=t5)
    ok_all = True
    for t in todo:
        ok_all &= bool(fns[t]())
    n_fail = sum(1 for _, ok, _ in RESULTS if not ok)
    print(f"\n==== {len(RESULTS) - n_fail}/{len(RESULTS)} checks passed ====")
    sys.exit(0 if (ok_all and n_fail == 0) else 1)
