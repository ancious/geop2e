"""e8s — yaw-anchor route for quasi-degenerate-axis parts (pilot: 21644 thin plate).

P1 minimum architecture (astra-converged 2026-11-13; see yawpatch_20261113/PLAN.md):
  repaired geometry (sign-consistent support merge) ->
  body-only 5-DOF fit (anchor supports excluded from the objective) ->
  robust anchor fit (known wall radii + axial intervals, cluster competition) ->
  anchored terminal pose + explicit statuses + resampling uncertainty.

Truth discipline: solve_yaw_pose never receives T_ref or G. All inputs are the
trial scan, the CAD model (repaired parse), and a coarse initialization.
Legacy e8e/e8r behavior is untouched (separate namespace, no shared mutable state).
"""
from __future__ import annotations
import os, sys
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))

PACK = os.path.join(os.path.dirname(HERE), "print_pack_20_v2")
STEM_PLATE = "21644_aa203dc5_3"

# ---------------------------------------------------------------- repaired parse
def _same_prim_fixed(a, b, tol):
    """Sign-consistent coincidence test. Plane residual convention r = p.n + d
    (features.py): antiparallel normals with equal d are DISTINCT planes 2|d|
    apart; the same physical plane appears as d_a = s*d_b with s = sign(n_a.n_b).
    Legacy bug (e6_auto._same_prim) compared unsigned |d_a - d_b|, wrongly
    merging antiparallel pairs and missing same-plane duplicates."""
    if a.kind != b.kind:
        return False
    if a.kind == "plane":
        dot = float(a.normal @ b.normal)
        if abs(abs(dot) - 1) > 1e-6:
            return False
        s = 1.0 if dot > 0 else -1.0
        return abs(a.d - s * b.d) < tol
    if a.kind == "cylinder":
        va = a.center - (a.center - a.center @ a.axis[:, None] @ a.axis[None, :])
        # perpendicular offsets of the two axis lines must coincide
        def perp(c, ax):
            ax = ax / np.linalg.norm(ax)
            return c - (c @ ax) * ax
        return (abs(abs(float(a.axis @ b.axis)) - 1) < 1e-6
                and np.linalg.norm(perp(a.center, a.axis) - perp(b.center, b.axis)) < tol
                and abs(a.radius - b.radius) < tol)
    return np.linalg.norm(a.center - b.center) < tol and abs(a.radius - b.radius) < tol


def load_parsed_part_fixed(step_path, merge_tol_frac=1e-3):
    """e6_auto.load_parsed_part with the sign-consistent merge. One canonical
    equation per merged support, areas summed, samples concatenated."""
    sys.path.insert(0, os.path.join(os.path.expanduser("~/projects/new/3dphy"), "src"))
    if "torch" not in sys.modules:
        try:
            import torch  # noqa
        except ImportError:
            import types
            _t = types.ModuleType("torch"); _t.__getattr__ = lambda name: None
            sys.modules["torch"] = _t
    from pathlib import Path as _P
    from tdphy.io.realpart_brep import load_brep_part, sample_exact_surface
    part = load_brep_part(_P(step_path))
    OK = ("Plane", "Pln", "Cylinder", "Cyl", "Sphere", "Sph")
    keep = [f for f in part.faces if f.typ_name in OK]
    if len(keep) < 3:
        return None
    from features import PlaneFeature, CylinderFeature, SphereFeature
    D = part.L
    tol = merge_tol_frac * D
    feats = []
    for f in keep:
        p = f.params
        t = f.typ_name.lower()
        if t.startswith("pl"):
            n = p["axis"] / np.linalg.norm(p["axis"])
            feats.append(PlaneFeature(n, -float(n @ p["origin"])))
        elif t.startswith("cy"):
            feats.append(CylinderFeature(p["origin"], p["axis"], float(p["radius"])))
        elif t.startswith("sp"):
            feats.append(SphereFeature(p["origin"], float(p["radius"])))
        else:
            feats.append(None)
    pairs = [(f, ft) for f, ft in zip(keep, feats) if ft is not None]
    keep = [x[0] for x in pairs]; feats = [x[1] for x in pairs]
    P, N, prim_id, _ = sample_exact_surface(part, 20000, seed=0)
    g2l = {li: keep.index(f) for li, f in enumerate(part.faces) if f in keep}
    sup_pts = {i: [] for i in range(len(keep))}
    for i, fi in enumerate(prim_id):
        if fi in g2l:
            sup_pts[g2l[fi]].append(P[i])
    sup = []
    for i, f in enumerate(keep):
        pts = np.asarray(sup_pts[i]) if sup_pts[i] else np.zeros((0, 3))
        if len(pts) >= 8:
            sup.append(dict(face=f, feat=feats[i], pts=pts, area=f.area))
    if len(sup) < 3:
        return None
    merged = []
    for s in sup:
        target = None
        for m in merged:
            if _same_prim_fixed(m["feats"][0], s["feat"], tol):
                target = m; break
        if target is None:
            merged.append(dict(feats=[s["feat"]], pts=[s["pts"]], area=s["area"]))
        else:
            target["pts"].append(s["pts"]); target["area"] += s["area"]; target["feats"].append(s["feat"])
    for m in merged:
        m["pts"] = np.vstack(m["pts"])
        m["feat"] = m["feats"][0]
        m["tree"] = cKDTree(m["pts"])
    total_area = sum(m["area"] for m in merged)
    all_area = sum(f.area for f in part.faces)
    return dict(name=os.path.basename(str(step_path)), D=D, supports=merged,
                analytic_coverage=total_area / all_area if all_area else 0.0,
                n_faces_total=len(part.faces), merge="sign-consistent-v1")


def verify_supports(part, tol_mm=0.05):
    """Every guide point must satisfy its own support equation to tol_mm."""
    rows = []
    for i, m in enumerate(part["supports"]):
        r = np.abs(m["feat"].compute_residual(m["pts"]))
        rows.append(dict(support=i, kind=m["feat"].kind, n=len(m["pts"]),
                         max_abs_resid=float(r.max()), frac_within=float(np.mean(r < tol_mm))))
    bad = [r for r in rows if r["frac_within"] < 0.999]
    return dict(ok=len(bad) == 0, rows=rows, bad=bad)


# ---------------------------------------------------------------- anchor profile
def anchor_profile(part, stem=STEM_PLATE):
    """Derive the anchor spec from the repaired parse: cylinders whose axis is
    parallel to the dominant part axis but offset from it (off-axis bores)."""
    planes = [m for m in part["supports"] if m["feat"].kind == "plane"]
    cyls = [m for m in part["supports"] if m["feat"].kind == "cylinder"]
    # dominant axis: plane-normal consensus
    ax = np.zeros(3);
    for m in planes:
        n = m["feat"].normal / np.linalg.norm(m["feat"].normal)
        ax += n * np.sign(n[0]) * len(m["pts"])   # align to +x-ish
    ax /= np.linalg.norm(ax)
    # concentric axis center: median of concentric-cylinder axis points (perp part)
    conc = []
    for m in cyls:
        c = m["feat"].center
        k = m["feat"].axis / np.linalg.norm(m["feat"].axis)
        conc.append(c - (c @ k) * k)
    center_perp = np.median(np.array(conc), axis=0)
    walls = []
    for m in cyls:
        c = m["feat"].center
        k = m["feat"].axis / np.linalg.norm(m["feat"].axis)
        if abs(abs(float(k @ ax)) - 1) > 1e-6:
            continue
        offset = (c - (c @ k) * k) - center_perp
        lever = float(np.linalg.norm(offset))
        if lever < 10.0:          # concentric: no yaw information
            continue
        xa = m["pts"] @ ax
        xs = np.sort(xa)
        gaps = np.where(np.diff(xs) > 1.0)[0]     # split axial intervals at >1mm gaps
        cuts = [0, *(gaps + 1).tolist(), len(xs)]
        intervals = [(float(xs[a]), float(xs[b - 1])) for a, b in zip(cuts[:-1], cuts[1:])
                     if b - 1 >= a]
        walls.append(dict(r=float(m["feat"].radius), lever=lever, sign=1.0,
                          intervals=intervals, support_id=id(m)))
    if not walls:
        return None
    lever = float(np.median([w["lever"] for w in walls]))
    return dict(axis=ax, center=center_perp, lever=lever, walls=walls,
                r_max=max(w["r"] for w in walls), reference_dir="y")


# ---------------------------------------------------------------- anchor fit
def _wall_radius_for(prof, x):
    """Nearest wall radius for axial coordinate(s) x (uses wall axial intervals)."""
    x = np.atleast_1d(np.asarray(x, float))
    best = np.full(len(x), np.nan)
    bestd = np.full(len(x), np.inf)
    for w in prof["walls"]:
        for lo, hi in w["intervals"]:
            d = np.maximum(np.maximum(lo - x, x - hi), 0.0)   # distance outside interval
            m = d < bestd
            best[m] = w["r"]; bestd[m] = d[m]
    return best


def find_anchor_candidates(q, nn, prof, band_margin=3.0, normal_gate=0.4):
    """Wall-point candidates in the anchor annulus + angular mode clusters.
    q, nn: cloud + normals in CAD frame. Returns list of cluster dicts."""
    ax, c = prof["axis"], prof["center"]
    rel = q - c
    xa = rel @ ax
    perp = rel - np.outer(xa, ax)
    r_ax = np.linalg.norm(perp, axis=1)
    band = (np.abs(r_ax - prof["lever"]) < prof["r_max"] + band_margin)
    wallish = band & (np.abs(nn @ ax) < normal_gate)
    # restrict axial coordinate to the union of wall intervals (+0.5mm)
    wr = _wall_radius_for(prof, xa)
    wallish &= np.isfinite(wr) & (np.abs(xa) <= (prof["walls"][0]["intervals"][-1][1] + 1.0))
    # keep only near-axis candidates (radial distance to some bore axis <= r_max+band)
    if wallish.sum() < 30:
        return [], np.array([], int)
    cand_idx = np.where(wallish)[0]
    ang = np.degrees(np.arctan2(perp[cand_idx, 2], perp[cand_idx, 1])) % 360.0
    P = perp[cand_idx]; X = xa[cand_idx]; R = r_ax[cand_idx]; WR = wr[cand_idx]
    # angular modes (grid smoothing, 15deg kernel)
    grid = np.arange(0, 360, 1.0)
    dens = np.array([np.exp(-0.5 * (np.abs((ang - g + 180) % 360 - 180) / 8.0) ** 2).sum()
                     for g in grid])
    order = np.argsort(dens)[::-1]
    used = np.zeros(len(ang), bool); out = []
    def _kdist(a, b):
        return np.abs((a - b + 180.0) % 360.0 - 180.0)
    for gi in order:
        if dens[gi] < 0.2 * dens.max():
            break
        g = grid[gi]
        sel = (~used) & (_kdist(ang, g) < 20.0)
        if sel.sum() < 30:
            continue
        used |= sel
        # The radius signature is sharp: a 1-deg angle error displaces the bore
        # center 0.73 mm at the lever, exceeding the 0.6 mm inlier window. The
        # raw density mode (1-deg grid) is NOT precise enough for the inlier
        # test — refine the angle on the cluster first (robust cost), then
        # evaluate inliers/coverage/cells at the REFINED angle.
        g, _ = _refine_angle(R[sel], WR[sel], ang[sel], g, prof["lever"],
                             span=8.0, step=0.05)
        # radius-signature inliers: TRUE 2-D distance from the bore axis POINT
        # at angle g (law of cosines); |R sin d| is a line distance and biases.
        L = prof["lever"]
        d_ang = np.deg2rad(ang[sel] - g)
        r_axis = np.sqrt(R[sel] ** 2 + L ** 2 - 2 * R[sel] * L * np.cos(d_ang))
        inl = np.abs(r_axis - WR[sel]) < 0.6
        # bore-local angle psi (position of point around the bore center at g)
        yy = R[sel] * np.cos(d_ang) - L          # radial component (toward bore)
        zz = R[sel] * np.sin(d_ang)              # tangential component
        psi = np.degrees(np.arctan2(zz, yy)) % 360.0
        ps = np.sort(psi[inl]) if inl.sum() > 10 else np.sort(psi)
        if len(ps) >= 10:
            gaps = np.diff(np.concatenate([ps, [ps[0] + 360.0]]))
            max_gap = float(gaps.max())
        else:
            max_gap = 360.0
        cover = 360.0 - max_gap
        cells = len(np.unique(np.concatenate([np.floor(P[sel][inl] / 1.0),
                                              np.floor(X[sel][inl][:, None] / 1.0)], axis=1), axis=0)) if inl.sum() > 0 else 0
        out.append(dict(angle=float(g),
                        idx=cand_idx[sel], n=int(sel.sum()), n_inl=int(inl.sum()),
                        inl_frac=float(inl.mean()), coverage=float(cover),
                        cells=int(cells)))
    return out, cand_idx


def _refine_angle(R, WR, ang, mode, lever, span=16.0, step=0.02):
    L = lever
    g = np.arange(mode - span, mode + span + step / 2, step)
    best, cost = None, np.inf
    for gg in g:
        d = np.deg2rad(ang - gg)
        r_axis = np.sqrt(R ** 2 + L ** 2 - 2 * R * L * np.cos(d))
        e = np.abs(r_axis - WR)
        c = float(np.mean(np.where(e > 0.6, 0.6 * (e - 0.3), 0.5 * e ** 2)))
        if c < cost:
            cost, best = c, gg
    return float(best % 360.0), float(cost)


def fit_anchor(q, nn, prof, n_resample=1000, resample_seed=0):
    """Full anchor fit with spatial-block resampling uncertainty.
    Returns dict(status, angle_deg, ci95_halfwidth_deg, diagnostics...)."""
    cands, cand_idx = find_anchor_candidates(q, nn, prof)
    if not cands:
        return dict(status="anchor_missing")
    cands = [c for c in cands if c["n_inl"] >= 30]
    if not cands:
        return dict(status="anchor_missing")
    cands.sort(key=lambda c: -c["n_inl"])
    best, runner = cands[0], (cands[1] if len(cands) > 1 else None)
    # eligibility gates (acceptance budget, PLAN.md QG): coverage >=120deg around
    # the bore's own circumference and >=60 occupied 1mm cells are NECESSARY
    # conditions — short-arc center bias is systematic and invisible to
    # resampling CIs, so insufficient evidence must refuse, not narrow-CI.
    if best["coverage"] < 120.0 or best["cells"] < 60:
        return dict(status="anchor_ambiguous", reason="insufficient_anchor_evidence",
                    coverage=best["coverage"], cells=best["cells"],
                    n_inl=best["n_inl"])
    if runner is not None:
        gap = _kdeg(best["angle"], runner["angle"])
        if runner["n_inl"] > 0.5 * best["n_inl"] and gap > 20.0:
            return dict(status="anchor_ambiguous", reason="competing_cluster_fullfit",
                        runner_n_inl=runner["n_inl"], best_n_inl=best["n_inl"],
                        clusters=[{k: v for k, v in c.items() if k != "idx"} for c in cands[:3]])
    ax, c = prof["axis"], prof["center"]
    rel = q - c
    xa = rel @ ax
    perp = rel - np.outer(xa, ax)
    r_ax = np.linalg.norm(perp, axis=1)
    ang_all = np.degrees(np.arctan2(perp[:, 2], perp[:, 1])) % 360.0
    wr_all = _wall_radius_for(prof, xa)
    idx = best["idx"]
    R, WR0, A = r_ax[idx], wr_all[idx], ang_all[idx]
    L = prof["lever"]
    d0 = np.deg2rad(A - best["angle"])
    r_axis0 = np.sqrt(R ** 2 + L ** 2 - 2 * R * L * np.cos(d0))
    inl = np.abs(r_axis0 - WR0) < 0.6
    R, WR0, A = R[inl], WR0[inl], A[inl]
    # ORIGINAL wall identity carried as a label array through every selection
    # (astra call-4 C2: matching adjusted radii against nominals made the
    # second nuisance iteration and all bootstrap refits select zero points).
    uniq_r = np.unique(WR0)
    wall_lab = np.argmin(np.abs(WR0[:, None] - uniq_r[None, :]), axis=1)
    rad_offsets = np.zeros(len(uniq_r))

    def _cost(angle, Rs, Ws, As_):
        d = np.deg2rad(As_ - angle)
        ra = np.sqrt(Rs ** 2 + L ** 2 - 2 * Rs * L * np.cos(d))
        e = np.abs(ra - Ws)
        return float(np.mean(np.where(e > 0.6, 0.6 * (e - 0.3), 0.5 * e ** 2)))

    def _refine(seed, Rs, Ws, As_, span=4.0):
        from scipy.optimize import minimize_scalar
        res = minimize_scalar(lambda g: _cost(g, Rs, Ws, As_),
                              bounds=(seed - span, seed + span), method="bounded",
                              options=dict(xatol=1e-4))
        return float(res.x % 360.0), float(res.fun)

    def _nuisance(angle, Rs, Ws, labs, angles, n_labels):
        d = np.deg2rad(angles - angle)
        ra = np.sqrt(Rs ** 2 + L ** 2 - 2 * Rs * L * np.cos(d))
        e = ra - Ws
        W2 = Ws.copy()
        offs = []
        for j in range(n_labels):
            mm_ = labs == j
            if mm_.sum() >= 20:
                o = float(np.median(e[mm_]))
                W2[mm_] = Ws[mm_] + o
                offs.append(o)
            else:
                offs.append(0.0)
        return W2, offs

    ang_fit = float(best["angle"])
    for _ in range(2):
        WR = WR0 + rad_offsets[wall_lab]
        ang_fit, cost = _refine(ang_fit, R, WR, A, span=8.0)
        WR, offs = _nuisance(ang_fit, R, WR, wall_lab, A, len(uniq_r))
        rad_offsets += np.array(offs)
    cost = _cost(ang_fit, R, WR0 + rad_offsets[wall_lab], A)
    # GENUINE competing-evidence bootstrap (astra call-5 C1): the resampling
    # population is EVERY wall candidate (all clusters), blocks span the union,
    # and each draw repeats cluster SELECTION (density peaks of the drawn
    # angles), eligibility (inlier count + runner-up competition), label-based
    # nuisance refit, and Brent refinement. Mode switches and refusals are
    # preserved in the uncertainty decision.
    relsel_all = np.column_stack([perp[cand_idx], xa[cand_idx]])   # ALL candidates (astra c6: the
    # winner-only idx was the bug — runner points entered zero draws)
    _, blk_all = np.unique(np.floor(relsel_all).astype(int), axis=0, return_inverse=True)
    members = [np.where(blk_all == b)[0] for b in range(blk_all.max() + 1)]
    Rc, W0c, Ac = r_ax[cand_idx], wr_all[cand_idx], ang_all[cand_idx]
    uniq_all = np.unique(W0c)                                    # vocabulary from the COMPLETE profile
    Lc = np.argmin(np.abs(W0c[:, None] - uniq_all[None, :]), axis=1)
    seed_list = [float(best["angle"])] + [float(c["angle"]) for c in cands[:3] if c is not best]
    rng = np.random.default_rng(resample_seed)
    draws = []
    n_refused = 0
    for _ in range(n_resample):
        pick = rng.integers(0, len(members), size=len(members))
        sp = np.concatenate([members[b] for b in pick])
        if len(sp) < 30:
            continue
        Rs, Ws, As_, ls_ = Rc[sp], W0c[sp], Ac[sp], Lc[sp]
        # per-draw cluster selection: density peaks of the drawn angles, with the
        # SAME 8deg kernel as the full fit — a narrow kernel resolves the bore's
        # own disk-angle edges (+/-3deg shoulders) into two spurious modes.
        hb, eb = np.histogram(As_, bins=np.arange(0, 362.0, 2.0))
        taps = np.exp(-0.5 * (np.arange(-8, 9) / 4.0) ** 2)   # sigma = 4 bins = 8 deg
        hs = np.convolve(np.pad(hb.astype(float), 8, mode="wrap"), taps / taps.sum(), "valid")
        peaks = []
        usedp = np.zeros(len(hs), bool)
        for _k in range(3):
            order = np.argsort(hs)[::-1]
            for gi in order:
                if not usedp[gi]:
                    break
            lo, hi = max(0, gi - 6), min(len(hs), gi + 7)
            usedp[lo:hi] = True
            peaks.append(float(eb[gi]))
            if usedp.all():
                break
        # eligibility per draw: at each peak, REFINE first (Brent) then count
        # inliers at the refined angle — raw density peaks sit on the bore's own
        # disk-angle EDGES (the +/-3deg shoulders seen on acq2/acq3), and only
        # the refined-angle radius test separates a coherent signature from them.
        best_d = None
        for pk in peaks + seed_list:
            a_pk, _ = _refine(pk, Rs, Ws, As_, span=4.0)
            d_pk = np.deg2rad(As_ - a_pk)
            ra = np.sqrt(Rs ** 2 + L ** 2 - 2 * Rs * L * np.cos(d_pk))
            e_pk = np.abs(ra - Ws)
            n_inl_pk = int((e_pk < 0.6).sum())
            if best_d is None or n_inl_pk > best_d[1]:
                best_d = (a_pk, n_inl_pk)
        pk, n_inl_pk = best_d
        if n_inl_pk < 30:
            n_refused += 1                 # refusals RETAINED in the statistics
            continue
        # per-draw eligibility incl. coverage/cells on the SELECTED cluster
        d_pk = np.deg2rad(As_ - pk)
        ra = np.sqrt(Rs ** 2 + L ** 2 - 2 * Rs * L * np.cos(d_pk))
        m_pk = np.abs(ra - Ws) < 0.6
        psi = np.sort(np.degrees(np.arctan2(Rs[m_pk] * np.sin(d_pk[m_pk]),
                                            Rs[m_pk] * np.cos(d_pk[m_pk]) - L)) % 360.0)
        if len(psi) >= 10:
            cover_pk = 360.0 - float(np.diff(np.r_[psi, psi[0] + 360.0]).max())
        else:
            cover_pk = 0.0
        cells_pk = len(np.unique(blk_all[sp[m_pk]])) if m_pk.sum() else 0   # drawn BLOCKS occupied
        # blk_all is defined in the enclosing scope after block assignment
        # relative eligibility (astra c7/c8): judge the draw's selected cluster
        # against the FULL-FIT evidence level, not absolute acceptance floors —
        # a 140deg arc bootstraps to ~100deg coverage. NOTE (acceptance cond. 2):
        # in the dense-block counterexample the runner selections PASS angular
        # coverage and fail this CELL gate (41-106 blocks vs the relative
        # requirement); spread/mode_switch are CONDITIONAL on non-refused draws,
        # draw_refusal_frac is over all draws. All are uncalibrated stability
        # diagnostics under this eligibility policy.
        if cover_pk < min(120.0, 0.8 * best["coverage"]) or cells_pk < max(40, 0.5 * best["cells"]):
            n_refused += 1
            continue
        # match the FULL-FIT estimator (whose uncertainty we characterize):
        # refine on radius-INLIERS only — refitting on the full drawn set lets
        # arc-asymmetric block samples drag the minimum to the +/-3deg shoulders.
        d_pk = np.deg2rad(As_ - pk)
        ra = np.sqrt(Rs ** 2 + L ** 2 - 2 * Rs * L * np.cos(d_pk))
        m_inl = np.abs(ra - Ws) < 0.6
        if m_inl.sum() < 30:
            n_refused += 1
            continue
        a_d, _ = _refine(pk, Rs[m_inl], Ws[m_inl], As_[m_inl], span=6.0)
        Ws2, _ = _nuisance(a_d, Rs[m_inl], Ws[m_inl], ls_[m_inl], As_[m_inl],
                            len(uniq_all))   # POPULATION vocabulary (astra c7 trace:
                                             # winner-only vocab silently skipped labels)
        a_d, _ = _refine(a_d, Rs[m_inl], Ws2, As_[m_inl], span=3.0)
        draws.append(a_d)
    draws = np.array(draws)
    n_total_draws = n_resample
    if len(draws) < 100:
        return dict(status="anchor_ambiguous", reason="resample_degenerate",
                    draw_refusal_frac=n_refused / max(n_total_draws, 1))
    dev = np.array([_kdeg(d, ang_fit) for d in draws])
    # resampling spread (NOT a calibrated 95% CI — coverage validation pending;
    # kept under the historical key for gate compatibility, semantics documented)
    ci95 = float(np.percentile(np.abs(dev), 95))
    mode_switch = float(np.mean(dev > 20.0))
    draw_refusal_frac = n_refused / max(n_total_draws, 1)
    # refusal (evidence sparsity under resampling) and switching (true
    # competing hypotheses) are DIFFERENT signals: sparse-but-consistent bores
    # (acq1) refuse ~36% of draws without any ambiguity; only a MAJORITY of
    # unsupported draws questions the anchor itself.
    if mode_switch > 0.10 or draw_refusal_frac > 0.50:
        # persistent competing cluster /eligibility failure across resamples -> refusal
        return dict(status="anchor_ambiguous",
                    reason="competing_cluster_resamples" if mode_switch > 0.10 else "draw_refusals",
                    angle_deg=ang_fit, ci95_halfwidth_deg=ci95,
                    mode_switch_frac=mode_switch, draw_refusal_frac=draw_refusal_frac,
                    coverage=best["coverage"], cells=best["cells"])
    return dict(status="ok", angle_deg=ang_fit, cost=cost,
                ci95_halfwidth_deg=ci95, spread_semantics="p95 |dev| over non-refused draws (uncalibrated stability diag.)",
                n_inl=int(len(A)), n_blocks=len(members),
                mode_switch_frac=mode_switch,
                coverage=best["coverage"], cells=best["cells"],
                radius_offsets={f"r{r:.4f}": round(float(o), 4)
                                for r, o in zip(uniq_r, rad_offsets)},
                runner_up_gap=(float(_kdeg(best["angle"], runner["angle"])) if runner else None),
                draw_refusal_frac=draw_refusal_frac,
                                resample_draws_deg=[round(float(x), 3) for x in draws[::max(1, len(draws) // 50)]])


# ---------------------------------------------------------------- poses
def _rot_about(axis, deg, center):
    axis = np.asarray(axis, float); axis = axis / np.linalg.norm(axis)
    th = np.deg2rad(deg)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    R = np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * (K @ K)
    T = np.eye(4); T[:3, :3] = R; T[:3, 3] = center - R @ center
    return T


def anchor_correction(prof, angle_deg, center_pt):
    """Rotation mapping the bore from angle_deg to 0 (+y reference direction)."""
    return _rot_about(prof["axis"], -angle_deg, center_pt)


def body_features(part, prof):
    """All repaired supports EXCEPT the anchor wall cylinders (by support identity)."""
    wall_ids = {w["support_id"] for w in prof["walls"]}
    return [m["feat"] for m in part["supports"] if id(m) not in wall_ids]


def fit_axis_center(q, nn, prof, rim_radius, band=4.0):
    """Rotation-center quality matters: rotating 180deg about a center offset by
    e displaces the bore by ~2e. The scan centroid carries coverage asymmetry
    (~0.5mm). Instead, fit the disk-axis point from the outer rim cylinder
    (thousands of wall points): least squares over (cy, cz) minimizing
    sum (|perp - c_perp| - rim_radius)^2. Returns the CAD-frame axis point."""
    ax = prof["axis"]
    c0 = prof["center"]
    rel = q - c0
    xa = rel @ ax
    perp = rel - np.outer(xa, ax)
    r_ax = np.linalg.norm(perp, axis=1)
    m = (np.abs(r_ax - rim_radius) < band) & (np.abs(nn @ ax) < 0.4)
    if m.sum() < 200:
        # EXPLICIT validity decision (astra A4): no silent CAD-center fallback.
        return None, int(m.sum())
    u, v = perp[m, 1], perp[m, 2]      # axis is +x in CAD frame for this part family
    if abs(ax[0]) < 0.9:
        # generic basis for non-x axes
        e1 = np.array([0.0, 1.0, 0.0]); e1 = e1 - (e1 @ ax) * ax; e1 /= np.linalg.norm(e1)
        e2 = np.cross(ax, e1)
        u, v = perp[m] @ e1, perp[m] @ e2
    cy, cz = u.mean(), v.mean()        # init
    for _ in range(20):
        r = np.hypot(u - cy, v - cz)
        wgt = np.ones_like(r)
        wgt[np.abs(r - rim_radius) > band] = 1e-3
        # Gauss-Newton on 2 params
        du, dv = (u - cy), (v - cz)
        J = np.stack([-du / np.maximum(r, 1e-9), -dv / np.maximum(r, 1e-9)], 1)
        e = (r - rim_radius)
        H = J.T @ (J * wgt[:, None]); b = -(J * wgt[:, None]).T @ e
        try:
            step = np.linalg.solve(H + 1e-9 * np.eye(2), b)
        except np.linalg.LinAlgError:
            break
        cy, cz = cy + step[0], v.mean() * 0 + cz + step[1]
        if np.linalg.norm(step) < 1e-6:
            break
    cen = c0 + ax * 0.0
    if abs(ax[0]) > 0.9:
        cen = np.array([0.0, cy, cz]) + ax * float(c0 @ ax)
    else:
        cen = c0 + (cy) * e1 + (cz) * e2
    r_fit = np.hypot(u - cy, v - cz)
    ok = (np.median(np.abs(r_fit - rim_radius)) < 0.4
          and np.linalg.norm(cen - c0) < 3.0)
    return (cen if ok else None), int(m.sum())


def verify_body(q, nn, part, prof, axis_center,
                resid_max_mm=0.5, explained_min=0.8, tilt_max_deg=1.0, center_max_mm=2.0):
    """Body verification with REAL axial/tilt measurements (astra call-4 C1).

    The call-3 version was self-blind: the rim fit pins the center's axial
    coordinate by construction (invisible axial displacement), and the level
    histogram counted only points already near a level (displaced evidence
    vanished). Now measured directly:
      - axial residual: median |x.ax - nearest CAD level| over ALL face points;
      - explained fraction: fraction of face points within 0.4mm of any level
        (penalizes discarded evidence — the +11.4mm attack scores 0.177 here);
      - tilt: dominant axis of the face-normal scatter (n n^T) vs CAD axis;
      - polarity: FULL face-x distribution correlated against the CAD density
        profile and its physical mirror about the part mid-plane (bins centered
        on the mid-plane so bin reversal == mirror);
      - in-plane center: rim-fitted axis center vs CAD center.
    """
    ax = prof["axis"]; c0 = prof["center"]
    xa = (q - c0) @ ax
    face = np.abs(nn @ ax) > 0.7
    levels, dens = [], []
    for mm_ in part["supports"]:
        f = mm_["feat"]
        if f.kind != "plane":
            continue
        nvec = np.asarray(f.normal) / np.linalg.norm(f.normal)
        if abs(abs(float(nvec @ ax)) - 1) > 1e-6:
            continue
        off = -f.d / float(nvec @ ax)
        hit = [i for i, l in enumerate(levels) if abs(off - l) < 0.05]
        if hit:
            dens[hit[0]] += len(mm_["pts"])
        else:
            levels.append(off); dens.append(len(mm_["pts"]))
    levels = np.array(levels); dens = np.array(dens, float); dens /= dens.sum()
    d_lev = np.abs(xa[face][:, None] - levels[None, :]).min(axis=1)
    resid_med = float(np.median(d_lev)) if len(d_lev) else 1e9
    explained = float(np.mean(d_lev < 0.4)) if len(d_lev) else 0.0
    Nf = nn[face]
    if len(Nf) >= 50:
        M = Nf.T @ Nf
        ax_fit = np.linalg.eigh(M)[1][:, -1]
        tilt = float(np.degrees(np.arccos(min(1.0, abs(float(ax_fit @ ax))))))
    else:
        tilt = 90.0
    mid = 0.5 * (levels.min() + levels.max())
    K = int(np.ceil((0.5 * (levels.max() - levels.min()) + 1.2) / 0.2))
    bins = mid + 0.2 * np.arange(-K, K + 1)      # EXACTLY symmetric (astra call-5 C2):
    assert abs((bins[0] + bins[-1]) / 2 - mid) < 1e-12   # reversal == physical mirror
    h_obs, _ = np.histogram(xa[face], bins=bins)
    h_obs = h_obs / max(h_obs.sum(), 1)
    h_cad = np.zeros(len(bins) - 1)
    for l, d in zip(levels, dens):
        i = int(np.clip(np.searchsorted(bins, l) - 1, 0, len(h_cad) - 1))
        h_cad[i] += d
    h_cad = h_cad / max(h_cad.sum(), 1e-9)
    k = np.array([1, 2, 3, 2, 1], float); k /= k.sum()
    def _sm(h):
        return np.convolve(np.pad(h, 2, mode="edge"), k, "valid")
    hs, hc = _sm(h_obs), _sm(h_cad)
    fwd = float(np.dot(hs, hc))
    rev = float(np.dot(hs, hc[::-1]))       # bins centered on mid -> reversal == mirror
    center_err = float(np.linalg.norm(np.asarray(axis_center) - c0))
    ok = (resid_med < resid_max_mm and explained >= explained_min
          and tilt < tilt_max_deg and fwd > 1.5 * rev and center_err < center_max_mm)
    return ok, dict(resid_med_mm=round(resid_med, 4), explained_frac=round(explained, 4),
                    tilt_deg=round(tilt, 4), fwd=round(fwd, 4), rev=round(rev, 4),
                    polarity_ratio=round(fwd / max(rev, 1e-6), 3),
                    center_err_mm=round(center_err, 4))


# ---------------------------------------------------------------- statuses
def solve_yaw_pose(work_pts, work_nrm, T0, part_fixed, prof, reg_kw, rim_radius=74.0):
    """The P1 estimator. Inputs: trial scan, repaired CAD, coarse init. No T_ref, no G."""
    from solver import register
    import time
    t0 = time.perf_counter()
    feats = body_features(part_fixed, prof)
    T_body, info = register(work_pts, work_nrm, feats, init_T=T0.copy(), **reg_kw)
    t1 = time.perf_counter()
    q = work_pts @ T_body[:3, :3].T + T_body[:3, 3]
    nn = work_nrm @ T_body[:3, :3].T
    # rotation center: rim-fitted disk-axis point (NOT the scan centroid —
    # coverage asymmetry biases it and a 180deg anchor rotation doubles the error).
    # Insufficient/degenerate rim support -> body_unresolved (no silent fallback).
    cen, n_rim = fit_axis_center(q, nn, prof, rim_radius)
    body_ok, body_diag = verify_body(q, nn, part_fixed, prof, cen) if cen is not None else (False, {"reason": "rim_unresolved"})
    if cen is None:
        return dict(status="body_unresolved", T_body=T_body.tolist(),
                    body=body_diag, n_rim=n_rim,
                    t_body=t1 - t0, t_anchor=0.0)
    prof_c = dict(prof, center=cen)
    anch = fit_anchor(q, nn, prof_c)
    t2 = time.perf_counter()
    if anch["status"] != "ok":
        return dict(status=anch["status"], T_body=T_body.tolist(), anchor=anch,
                    body=body_diag, axis_center=cen.tolist(), n_rim=n_rim,
                    t_body=t1 - t0, t_anchor=t2 - t1)
    if anch["ci95_halfwidth_deg"] > 0.25:   # half the 0.5deg requirement; astra QG budget
        return dict(status="anchor_ambiguous", T_body=T_body.tolist(), anchor=anch,
                    body=body_diag, axis_center=cen.tolist(), n_rim=n_rim,
                    t_body=t1 - t0, t_anchor=t2 - t1)
    if not body_ok:
        # bore evidence alone admits flipped/displaced bodies (astra's attacks);
        # refusing is mandatory — a wrong body makes the anchored pose wrong.
        return dict(status="body_unresolved", T_body=T_body.tolist(), anchor=anch,
                    body=body_diag, axis_center=cen.tolist(), n_rim=n_rim,
                    t_body=t1 - t0, t_anchor=t2 - t1)
    A = anchor_correction(prof_c, anch["angle_deg"], cen)
    T_final = A @ T_body
    return dict(status="resolved", T=T_final.tolist(), T_body=T_body.tolist(),
                anchor=anch, body=body_diag, axis_center=cen.tolist(), n_rim=n_rim,
                t_body=t1 - t0, t_anchor=t2 - t1, t_total=t2 - t0)


def _kdeg(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)
