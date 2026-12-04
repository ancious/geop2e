#!/usr/bin/env python3
"""R5-C micro-scale fidelity re-run (protocol-frozen; see PROTOCOL_FREEZE.md)."""
from __future__ import annotations
import hashlib, json, sys, time
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation as Rot

CODE = Path("/home/ubclr/projects/new/geop2e/code")
PRE = Path("/mnt/c/Users/34830/Desktop/deepGeoP2E/preprocessed")
OUT = Path(__file__).resolve().parent / "results"
sys.path.insert(0, str(CODE))
from features import PlaneFeature, CylinderFeature, SphereFeature  # noqa: E402
from solver import register  # noqa: E402
from baselines import icp_point_to_point, icp_point_to_plane  # noqa: E402

RNG_SEED = 1234
N_OBJECTS = 12
LEVELS = [(0.1, 0.001), (0.5, 0.005), (2.0, 0.02)]   # (rot deg, trans frac of diag)
REPS = 5
TARGET_PER_PRIM = 400
SOURCE_PER_PRIM = 400   # v2 amendment: dense scan source (was 64-pt support points in v1 pilot;
                        # denser scans only help the ICP baselines — conservative robustness move)
METHODS = ("geop2e", "icpp2p", "icpp2l")


def stable_seed(*parts) -> int:
    h = hashlib.sha256("|".join(map(str, parts)).encode()).digest()
    return int.from_bytes(h[:4], "little") % (2**31)


def rot_err_deg(T_rel: np.ndarray) -> float:
    rv = Rot.from_matrix(T_rel[:3, :3]).as_rotvec()
    return float(np.degrees(np.linalg.norm(rv)))


def rand_unit(rng):
    v = rng.normal(size=3)
    return v / np.linalg.norm(v)


def load_objects():
    out = []
    for gfile in sorted(PRE.glob("graphs/*.npz")):
        g = np.load(gfile, allow_pickle=True)
        m = int(g["n_prims"][0])
        if not (8 <= m <= 40):
            continue
        nf, ty = g["node_features"].astype(np.float64), g["node_types"]
        sp = g["support_points"].astype(np.float64)          # (M, K, 3)
        allpts = sp.reshape(-1, 3)
        ctr = (allpts.max(0) + allpts.min(0)) / 2
        s = float(np.linalg.norm(allpts.max(0) - allpts.min(0)))
        feats, per_norm, per_pts = [], [], []
        ok = True
        for j in range(m):
            p, t = nf[j], int(ty[j])
            pts = (sp[j] - ctr) / s
            if t == 0:
                n = p[:3] / np.linalg.norm(p[:3])
                d = float((p[3] - n @ ctr) / s)              # n.x=d in old coords -> normalized
                feats.append(PlaneFeature(n, d))
                per_norm.append(np.tile(n, (len(pts), 1)))
            elif t == 1:
                ax = p[:3] / np.linalg.norm(p[:3])
                c, r = (p[3:6] - ctr) / s, float(p[6]) / s
                feats.append(CylinderFeature(c, ax, r))
                v = pts - c
                v -= np.outer(v @ ax, ax)
                per_norm.append(v / (np.linalg.norm(v, axis=1, keepdims=True) + 1e-12))
            elif t == 2:
                c, r = (p[:3] - ctr) / s, float(p[3]) / s
                feats.append(SphereFeature(c, r))
                v = pts - c
                per_norm.append(v / (np.linalg.norm(v, axis=1, keepdims=True) + 1e-12))
            else:
                ok = False
                break
            per_pts.append(pts)
        if not ok:
            continue
        pts = np.concatenate(per_pts, 0)
        nrm = np.concatenate(per_norm, 0)
        # pose observability: full-rank summed information over per-primitive blocks
        H = np.zeros((6, 6))
        for j, f in enumerate(feats):
            J = f.compute_jacobian(per_pts[j])
            H += J.T @ J
        if np.linalg.eigvalsh(H)[0] < 1e-9:
            continue
        out.append(dict(oid=gfile.stem, feats=feats, pts=pts, normals=nrm, n_prims=m,
                        types=ty.tolist()))
        if len(out) == N_OBJECTS:
            break
    return out


def dense_target(o, seed, per_prim=None):
    rng = np.random.default_rng(seed)
    clouds, norms = [], []
    for f in o["feats"]:
        pts = f.generate_points(per_prim or TARGET_PER_PRIM, extent=1.0, rng=rng)
        clouds.append(pts)
        if hasattr(f, "normal"):                              # plane
            n = np.asarray(f.normal, float)
            norms.append(np.tile(n, (len(pts), 1)))
        elif hasattr(f, "axis"):                              # cylinder
            v = pts - np.asarray(f.center, float)
            v -= np.outer(v @ np.asarray(f.axis, float), np.asarray(f.axis, float))
            norms.append(v / (np.linalg.norm(v, axis=1, keepdims=True) + 1e-12))
        else:                                                 # sphere
            v = pts - np.asarray(f.center, float)
            norms.append(v / (np.linalg.norm(v, axis=1, keepdims=True) + 1e-12))
    return np.concatenate(clouds, 0), np.concatenate(norms, 0)


def run():
    OUT.mkdir(exist_ok=True)
    objs = load_objects()
    print("objects:", [(o["oid"], o["n_prims"], o["types"].count(0),
                        o["types"].count(1), o["types"].count(2)) for o in objs], flush=True)
    trials = []
    for o in objs:
        tgt, tgt_n = dense_target(o, stable_seed(o["oid"], "target"))
        src0, src0_n = dense_target(o, stable_seed(o["oid"], "source"))
        for li, (rdeg, tfrac) in enumerate(LEVELS):
            for rep in range(REPS):
                rng = np.random.default_rng(stable_seed(RNG_SEED, o["oid"], li, rep))
                ax, dx = rand_unit(rng), rand_unit(rng)
                T = np.eye(4)
                T[:3, :3] = Rot.from_rotvec(ax * np.radians(rdeg)).as_matrix()
                T[:3, 3] = dx * tfrac
                src = src0 @ T[:3, :3].T + T[:3, 3]
                src_n = src0_n @ T[:3, :3].T
                init_re = rot_err_deg(T)
                init_te = float(np.linalg.norm(T[:3, 3]))
                assert init_re > 1e-3, "zero-iteration check failed"
                rec = dict(oid=o["oid"], level=li, rep=rep, init_rre=init_re, init_rte=init_te)
                t0 = time.time()
                Te, _ = register(src, src_n, o["feats"], init_radius=0.02, anneal=0.92,
                                 max_iter=80, k_huber=0.5, angle_thresh_deg=30.0)
                rec.update(geop2e_rre=rot_err_deg(Te @ T),
                           geop2e_rte=float(np.linalg.norm((Te @ T)[:3, 3])), geop2e_t=time.time() - t0)
                t0 = time.time()
                Ti, _ = icp_point_to_point(src, tgt, init=None, threshold=0.02, max_iter=100, tol=1e-10)
                rec.update(icpp2p_rre=rot_err_deg(Ti @ T),
                           icpp2p_rte=float(np.linalg.norm((Ti @ T)[:3, 3])), icpp2p_t=time.time() - t0)
                t0 = time.time()
                Tp, _ = icp_point_to_plane(src, tgt, tgt_n, init=None, threshold=0.02, max_iter=100, tol=1e-10)
                rec.update(icpp2l_rre=rot_err_deg(Tp @ T),
                           icpp2l_rte=float(np.linalg.norm((Tp @ T)[:3, 3])), icpp2l_t=time.time() - t0)
                trials.append(rec)
                print(f"{o['oid']} L{li} r{rep}: init {init_re:.3f}d geop2e {rec['geop2e_rre']:.2e} "
                      f"p2p {rec['icpp2p_rre']:.2e} p2l {rec['icpp2l_rre']:.2e}", flush=True)
    with open(OUT / "pilot_trials.jsonl", "w") as f:
        for t in trials:
            f.write(json.dumps(t) + "\n")

    def ok(t, m):
        return t[f"{m}_rre"] < 1.0 and t[f"{m}_rte"] < 0.01
    common = [t for t in trials if all(ok(t, m) for m in METHODS)]
    summ = dict(n_trials=len(trials), n_common=len(common),
                success={m: int(sum(ok(t, m) for t in trials)) for m in METHODS})
    for m in METHODS:
        r = np.array([t[f"{m}_rre"] for t in common])
        te = np.array([t[f"{m}_rte"] for t in common])
        summ[m] = dict(rre_median=float(np.median(r)), rre_q25=float(np.percentile(r, 25)),
                       rre_q75=float(np.percentile(r, 75)), rte_median=float(np.median(te)),
                       frac_below_1e4deg=float(np.mean(r < 1e-4)) if len(r) else None,
                       frac_below_1e3deg=float(np.mean(r < 1e-3)) if len(r) else None)
    (OUT / "pilot_summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    run()
