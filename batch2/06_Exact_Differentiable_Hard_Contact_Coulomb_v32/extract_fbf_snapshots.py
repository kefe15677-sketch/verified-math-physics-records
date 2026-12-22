#!/usr/bin/env python3
"""Extract exact float64 Delassus snapshots from all 6 official FBF scenes (v32, UNTESTED IDEA)."""
from __future__ import annotations

import importlib.util
import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

BASE = os.path.dirname(os.path.abspath(__file__))
FBF_REPO = os.path.join(BASE, "fbf-sca-2026")
SNAP_DIR = os.path.join(BASE, "snapshots")
os.makedirs(SNAP_DIR, exist_ok=True)

sys.path.insert(0, BASE)
sys.path.insert(0, FBF_REPO)

import warp as wp
wp.init()
import newton
from fbf_solver import SolverFBFExactCoulomb, FBFConfig
from coulomb_residual_oracle import evaluate_coulomb_residual, solve_anitescu_ccp_clarabel, compute_fbf_scales


def load_module(path: str, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def quat_to_rotmat64(q_xyzw: np.ndarray) -> np.ndarray:
    """Warp quat is (x, y, z, w)."""
    x, y, z, w = [float(v) for v in q_xyzw]
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - z*w),     2*(x*z + y*w)],
        [2*(x*y + z*w),     1 - 2*(x*x + z*z), 2*(y*z - x*w)],
        [2*(x*z - y*w),     2*(y*z + x*w),     1 - 2*(x*x + y*y)],
    ], dtype=np.float64)


def assemble_float64_snapshot(solver: SolverFBFExactCoulomb, state_in) -> dict:
    """Assemble exact float64 J, Minv, W = J Minv J^T, q, mu, r_fbf32 from FBF workspace after a step."""
    ws = solver.ws
    nc = int(ws.nc)
    nb = int(ws.num_bodies)
    body_a = ws.body_a.numpy()[:nc]
    body_b = ws.body_b.numpy()[:nc]
    J_a_flat = ws.J_a.numpy()[:nc * 18].reshape(nc, 6, 3).astype(np.float64)
    J_b_flat = ws.J_b.numpy()[:nc * 18].reshape(nc, 6, 3).astype(np.float64)
    inv_m = ws.inv_mass.numpy()[:nb].astype(np.float64)
    inv_I_body = ws.inv_inertia.numpy()[:nb].astype(np.float64)
    body_q = state_in.body_q.numpy()[:nb].astype(np.float64)

    # Note: in operators.py:
    # _apply_JT: jt_r[bid*6 + i] += sum_j J_flat[k, i, j] * r[k, j]  => J_T has shape (6*nb, 3*nc)
    # _apply_J:  contact_vel[k, j] = sum_i J_flat[k, i, j] * vel[bid*6 + i] => J has shape (3*nc, 6*nb)
    J = np.zeros((3 * nc, 6 * nb), dtype=np.float64)
    for k in range(nc):
        bid_b = int(body_b[k])
        J[3*k:3*k+3, 6*bid_b:6*bid_b+6] += J_b_flat[k].T
        bid_a = int(body_a[k])
        if bid_a >= 0:
            J[3*k:3*k+3, 6*bid_a:6*bid_a+6] += J_a_flat[k].T

    Minv = np.zeros((6 * nb, 6 * nb), dtype=np.float64)
    for b in range(nb):
        im = inv_m[b]
        Minv[6*b:6*b+3, 6*b:6*b+3] = im * np.eye(3, dtype=np.float64)
        R = quat_to_rotmat64(body_q[b, 3:7])
        iI_w = R @ inv_I_body[b] @ R.T
        Minv[6*b+3:6*b+6, 6*b+3:6*b+6] = 0.5 * (iI_w + iI_w.T)

    W = J @ Minv @ J.T
    W = 0.5 * (W + W.T)
    q = ws.q.numpy()[:3 * nc].astype(np.float64)
    mu = ws.mu.numpy()[:nc].astype(np.float64)
    r_fbf32 = ws.r.numpy()[:3 * nc].astype(np.float64)
    v_free = ws.u_free.numpy()[:6 * nb].astype(np.float64)
    return {
        "W": W, "q": q, "mu": mu, "J": J, "Minv": Minv,
        "v_free": v_free, "r_fbf32": r_fbf32,
        "s_r": float(solver._s_r), "s_u": float(solver._s_u),
        "nc": nc, "nb": nb,
    }


def capture_scene(name: str, model, dt: float, substeps: int, target_frame: int,
                  init_fn=None, per_step_fn=None, max_outer: int = 200):
    cfg = FBFConfig(
        max_outer=max_outer,
        outer_tol=1.0e-6,
        inner_solver="block_gs",
        inner_gs_sweeps=80,
        inner_tol=1.0e-6,
        max_contacts=2000,
    )
    solver = SolverFBFExactCoulomb(model, config=cfg)
    state_0 = model.state()
    state_1 = model.state()
    if init_fn is not None:
        init_fn(model, state_0)
    control = model.control()
    contacts = model.contacts()
    sub_dt = dt / substeps

    best_snap = None
    best_nc = -1
    t_last = 0.0
    for frame in range(target_frame + 1):
        for sub in range(substeps):
            if per_step_fn is not None:
                per_step_fn(model, state_0, frame, sub, sub_dt)
            t0 = time.perf_counter()
            solver.step(state_0, state_1, control, contacts, sub_dt)
            t_last = (time.perf_counter() - t0) * 1000.0
            nc = int(solver.ws.nc)
            if frame == target_frame and sub == substeps - 1 and nc > 0:
                best_snap = assemble_float64_snapshot(solver, state_0)
                best_snap["fbf_time_ms"] = t_last
                best_snap["frame"] = frame
                best_snap["substep"] = sub
            elif nc > best_nc and frame >= max(1, target_frame // 2):
                best_nc = nc
                if best_snap is None:
                    best_snap = assemble_float64_snapshot(solver, state_0)
                    best_snap["fbf_time_ms"] = t_last
                    best_snap["frame"] = frame
                    best_snap["substep"] = sub
            state_0, state_1 = state_1, state_0

    assert best_snap is not None, f"No contacts captured for {name}!"
    return best_snap


def main():
    results = {}

    # 1. Cube on Incline (mu=0.5, stick-slip boundary)
    mod_cube = load_module(os.path.join(FBF_REPO, "paper_examples/cube-on-incline/run.py"), "cube_mod")
    b_cube, _ = mod_cube.build_incline_world(0.5)
    model_cube = b_cube.finalize(device="cpu")
    snap_cube = capture_scene("cube-on-incline", model_cube, dt=1.0/60.0, substeps=1, target_frame=20)

    # 2. Backspin Ball (mu=0.5, active sliding with backspin)
    mod_ball = load_module(os.path.join(FBF_REPO, "paper_examples/backspin-ball/run.py"), "ball_mod")
    b_ball, ball_idx = mod_ball.build_backspin_scene(0.5)
    model_ball = b_ball.finalize(device="cpu")
    snap_ball = capture_scene(
        "backspin-ball", model_ball, dt=1.0/60.0, substeps=1, target_frame=15,
        init_fn=lambda m, s: mod_ball._set_initial_velocity(m, s, ball_idx, 4.0, -200.0, "fbf"),
    )

    # 3. Painleve Box (mu=0.55, super-critical Painleve tumbling)
    mod_pain = load_module(os.path.join(FBF_REPO, "paper_examples/painleve/run.py"), "pain_mod")
    b_pain, pain_idx = mod_pain.build_painleve_scene(0.55)
    model_pain = b_pain.finalize(device="cpu")
    snap_pain = capture_scene(
        "painleve", model_pain, dt=1.0/60.0, substeps=1, target_frame=12,
        init_fn=lambda m, s: mod_pain._set_initial_velocity(m, s, pain_idx, 4.0, "fbf"),
    )

    # 4. Turntable (omega=5.0, mu=0.5, centrifugal sliding)
    mod_turn = load_module(os.path.join(FBF_REPO, "paper_examples/turntable/run.py"), "turn_mod")
    b_turn, disc_idx, cube_idx, _ = mod_turn.build_turntable_scene(0.5, drop_height=0.05)
    model_turn = b_turn.finalize(device="cpu")
    def turn_step(m, s, frame, sub, sub_dt):
        qd = s.body_qd.numpy()
        qd[disc_idx] = mod_turn._make_turntable_qd(5.0, "fbf")
        s.body_qd = wp.array(qd, dtype=wp.spatial_vectorf, device="cpu")
    snap_turn = capture_scene(
        "turntable", model_turn, dt=1.0/60.0, substeps=1, target_frame=45,
        per_step_fn=turn_step,
    )

    # 5. Masonry Arch (25 stones, mu=0.8, settled)
    mod_arch = load_module(os.path.join(FBF_REPO, "paper_examples/masonry-arch/run.py"), "arch_mod")
    b_arch, _, _, _, _ = mod_arch.build_arch_scene(
        mu=0.8, num_stones=25, num_cubes=0, cube_half_size=1.5, cube_density=2000.0,
        drop_height=10.0, scale=1.0,
    )
    model_arch = b_arch.finalize(device="cpu")
    snap_arch = capture_scene("masonry-arch", model_arch, dt=1.0/60.0, substeps=4, target_frame=25)

    # 6. House of Cards (4 levels = 26 plates, mu=0.8, settled)
    mod_card = load_module(os.path.join(FBF_REPO, "paper_examples/card-house/run.py"), "card_mod")
    b_card, _, _ = mod_card.build_card_house_scene(
        mu=0.8, num_levels=4, num_cubes=0, cube_half_size=0.4, cube_density=500.0, drop_height=1.0,
    )
    model_card = b_card.finalize(device="cpu")
    snap_card = capture_scene("card-house", model_card, dt=1.0/60.0, substeps=4, target_frame=25)

    all_snaps = {
        "cube-on-incline": snap_cube,
        "backspin-ball": snap_ball,
        "painleve": snap_pain,
        "turntable": snap_turn,
        "masonry-arch": snap_arch,
        "card-house": snap_card,
    }

    print(f"{'Scene':16s} {'nc':>4s} {'nb':>3s} {'rank(W)':>7s} {'FBF32 rc':>11s} {'CCP64 rc':>11s} {'CCP liftoff':>11s} {'modes(S/T/L)':>13s}")
    for name, snap in all_snaps.items():
        W, q, mu, r_fbf32 = snap["W"], snap["q"], snap["mu"], snap["r_fbf32"]
        s_r, s_u = compute_fbf_scales(W, q, None)
        res_fbf = evaluate_coulomb_residual(W, q, mu, r_fbf32, s_r=s_r, s_u=s_u)
        r_ccp = solve_anitescu_ccp_clarabel(W, q, mu)
        res_ccp = evaluate_coulomb_residual(W, q, mu, r_ccp, s_r=s_r, s_u=s_u)
        eigs = np.linalg.eigvalsh(W)
        rank_w = int(np.sum(eigs > 1.0e-10 * max(1.0, float(eigs[-1]))))

        npz_path = os.path.join(SNAP_DIR, f"{name}.npz")
        np.savez(
            npz_path,
            W=W, q=q, mu=mu, J=snap["J"], Minv=snap["Minv"],
            v_free=snap["v_free"], r_fbf32=r_fbf32, r_ccp=r_ccp,
            s_r=np.array(s_r), s_u=np.array(s_u),
            fbf_time_ms=np.array(snap["fbf_time_ms"]),
            frame=np.array(snap["frame"]),
            substep=np.array(snap["substep"]),
        )
        m = res_fbf["modes"]
        print(
            f"{name:16s} {snap['nc']:4d} {snap['nb']:3d} {rank_w:4d}/{3*snap['nc']:<3d}"
            f" {res_fbf['rc']:11.3e} {res_ccp['rc']:11.3e} {res_ccp['max_liftoff']:11.3e}"
            f" {m['separated']:3d}/{m['sticking']:3d}/{m['sliding']:3d}"
        )
        results[name] = {
            "nc": snap["nc"], "nb": snap["nb"], "rank_W": rank_w, "dim_W": 3 * snap["nc"],
            "fbf_time_ms": snap["fbf_time_ms"],
            "fbf32": res_fbf,
            "ccp64": res_ccp,
        }

    with open(os.path.join(SNAP_DIR, "stage1_baselines.json"), "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved all 6 snapshots + stage1_baselines.json cleanly.")


if __name__ == "__main__":
    main()
