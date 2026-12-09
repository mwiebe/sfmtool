# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""Phase-1/2/3a gate for the fisheye seed (``scripts/notes-fisheye-seed.md``).

Drives the seed scripts' geometric primitives — ``triangulate`` and
``quaternions_wxyz`` (defined in ``seed_camera`` and re-exported by
``exp_fast_seed``), ``exp_fast_seed``'s ``resect_verified``, and core's
``pose_inlier_fraction`` at the poses ``quaternions_wxyz`` converts —
over a synthetic equidistant scene with planted poses and points, under the fisheye camera
context (``SFMTOOL_FISHEYE`` at zero knots, which is the equidistant map bit for
bit -- see :func:`check_zero_knot_identity`).  The scene is deliberately built
so a large share of its observations sit at theta >= 90 degrees, i.e. behind
the image plane: the failure class this gate exists for is a hidden z = 1
normalization or a z > 0 cheirality test that silently discards the periphery
of a >180-degree capture.

Phase 3a replaced the hand-carried ``SIMPLE_RADIAL_FISHEYE`` with ``k1 = 0``
convention with the native ``EQUIDISTANT_FISHEYE`` model.  One cross-check
below asserts the two representations still project identically in both
directions, so the switch is a change of representation and not of geometry.

The same scene generator is re-run under the DEFAULT pinhole context on a
narrow-FOV scene, so a regression that breaks the pinhole path cannot hide
behind the fisheye one.

Phase 2 adds a second suite over the same planted scene: the ray-space seed
path end to end — epipolar estimation on unit rays, four-way decomposition
with RAY-NATIVE chirality, ray-midpoint triangulation, growth by ray-P3P
(``fisheye_window_seed``) — plus the ray parallax measure and the ray-rotation
far-field core.  Those checks run under the fisheye context only; the pinhole
path never reaches the code they cover.

A final suite covers rung 2's SALVAGE frame trim
(``specs/core/geometry/seed-drive.md``) on synthetic members rather than a
workspace: the loudness cliff, the iterative walk over a member whose readings
collapse once its catastrophic frames go, the walk into the cap on a member
whose defects are genuinely spread, and the routing truth table that decides
which refusals are offered a salvage at all.

Run:  pixi run -e dev python scripts/check_fisheye_seed_primitives.py

Exits 0 when every check passes; prints the first failure and exits 1
otherwise.  Kernel-level facts (the ray maps, the native pose stack, the
native BA under fixed fisheye intrinsics) are pinned by Rust tests in
``crates/sfmtool-core`` — this script covers only the script-level layer those
kernels sit under.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from sfmtool.geometry import pose_inlier_fraction

sys.path.insert(0, str(Path(__file__).resolve().parent))

import exp_fast_seed as F  # noqa: E402
import seed_camera as B  # noqa: E402

WH = (480, 480)
F_EQUI = 130.0  # equidistant focal: theta = r / f, image circle at ~105 deg
F_PIN = 500.0

_FAILURES = []


def check(ok, label, detail=""):
    mark = "ok  " if ok else "FAIL"
    print(f"  [{mark}] {label}{'' if not detail else '  — ' + detail}")
    if not ok:
        _FAILURES.append(label)


def check_model_equivalence():
    """The Phase-3a cross-check: EQUIDISTANT_FISHEYE and the pre-3a convention
    (SIMPLE_RADIAL_FISHEYE with k1 = 0) parameterize the SAME map.

    Both directions, over a theta sweep that straddles 90 degrees.  They agree
    bit-for-bit outside the polynomial family's 90-100 degree wide-angle blend
    band, where the k1 = 0 arm lerps two identical rays and renormalizes;
    1e-12 covers that round-off.  What the native model buys — an analytic
    pixel Jacobian where the polynomial carrier has none — is a Rust-side
    fact, pinned in ``camera/distortion/tests.rs``; there is no binding for
    ``ray_to_pixel_with_jacobian`` to assert it from here."""
    from sfmtool.geometry import CameraIntrinsics

    print("\nPhase 3a — representation cross-check")
    w, h = WH
    base = {
        "focal_length": F_EQUI,
        "principal_point_x": w / 2.0,
        "principal_point_y": h / 2.0,
    }
    native = CameraIntrinsics.from_dict(
        {"model": "EQUIDISTANT_FISHEYE", "width": w, "height": h, "parameters": base}
    )
    legacy = CameraIntrinsics.from_dict(
        {
            "model": "SIMPLE_RADIAL_FISHEYE",
            "width": w,
            "height": h,
            "parameters": dict(base, radial_distortion_k1=0.0),
        }
    )
    rays = []
    for deg in (0.0, 30.0, 60.0, 89.0, 90.0, 91.0, 95.0, 105.0, 130.0):
        for phi_deg in (0.0, 71.0, 200.0):
            t, p = np.radians(deg), np.radians(phi_deg)
            rays.append([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), -np.cos(t)])
    rays = np.ascontiguousarray(np.asarray(rays, float))

    px_n = np.asarray(native.ray_to_pixel_batch(rays))
    px_l = np.asarray(legacy.ray_to_pixel_batch(rays))
    d_fwd = np.abs(px_n - px_l).max()
    check(
        d_fwd < 1e-12,
        "ray_to_pixel agrees with the k1 = 0 convention",
        f"max {d_fwd:.2e} px",
    )

    back_n = np.asarray(native.pixel_to_ray_batch(np.ascontiguousarray(px_n)))
    back_l = np.asarray(legacy.pixel_to_ray_batch(np.ascontiguousarray(px_l)))
    d_inv = np.abs(back_n - back_l).max()
    check(
        d_inv < 1e-12,
        "pixel_to_ray agrees with the k1 = 0 convention",
        f"max {d_inv:.2e}",
    )

    cx, cy = native.principal_point
    r = np.hypot(px_n[:, 0] - cx, px_n[:, 1] - cy)
    theta = np.arccos(np.clip(-rays[:, 2], -1.0, 1.0))
    d_exact = np.abs(r - F_EQUI * theta).max()
    check(
        d_exact < 1e-9,
        "the native map is exactly r = f * theta",
        f"max {d_exact:.2e} px",
    )

    d_rt = np.abs(back_n - rays).max()
    check(d_rt < 1e-12, "pixel -> ray inverts ray -> pixel exactly", f"max {d_rt:.2e}")


def check_zero_knot_identity():
    """The seed's resting camera IS its chart's base model, at the SCRIPT level.

    The context carries a radial-spline model from the first camera of the run,
    so every camera the seed builds is SFMTOOL_PINHOLE or SFMTOOL_FISHEYE even
    before a lens rung has fitted anything.  That is only free if a zero-knot
    spline is the base map EXACTLY, so this takes ``make_cam``'s own output --
    the corner-field domain end and all -- against the base model built straight
    from the bindings, and asks for bit equality in both directions.  The
    model's own zero-spline identity is pinned in Rust; what is pinned here is
    that the seed's camera BUILDER inherits it, domain-end policy included."""
    from sfmtool.geometry import CameraIntrinsics

    print("\nZero-knot identity — the resting context is its chart's base map")
    w, h = WH
    B._CAM_WH = WH
    thetas = np.linspace(0.0, np.radians(140.0), 401)
    rays = np.ascontiguousarray(
        np.stack([np.sin(thetas), np.zeros_like(thetas), -np.cos(thetas)], axis=1)
    )
    for chart, spline, base, focal in (
        ("perspective", "SFMTOOL_PINHOLE", "SIMPLE_PINHOLE", F_PIN),
        ("fisheye", "SFMTOOL_FISHEYE", "EQUIDISTANT_FISHEYE", F_EQUI),
    ):
        B.set_camera_context(spline, focal)
        got = B.make_cam(focal)
        want = CameraIntrinsics.from_dict(
            {
                "model": base,
                "width": w,
                "height": h,
                "parameters": {
                    "focal_length": focal,
                    "principal_point_x": w / 2.0,
                    "principal_point_y": h / 2.0,
                },
            }
        )
        check(
            got.model == spline and float(got.parameters["bspline_coeff_count"]) == 0.0,
            f"{chart}: make_cam builds {spline} at zero knots with no lens fitted",
            f"model {got.model}, params {sorted(got.parameters)}",
        )
        a = np.asarray(got.ray_to_pixel_batch(rays), float)
        b = np.asarray(want.ray_to_pixel_batch(rays), float)
        same_valid = bool((np.isfinite(a) == np.isfinite(b)).all())
        ok = np.isfinite(a).all(axis=1)
        d_fwd = float(np.abs(a[ok] - b[ok]).max()) if ok.any() else np.inf
        check(
            same_valid and ok.any() and d_fwd == 0.0,
            f"{chart}: its rays project bit-identically to {base}",
            f"max {d_fwd:.2e} px over {int(ok.sum())}/{len(ok)} rays, "
            f"same validity {same_valid}",
        )
        px = np.ascontiguousarray(a[ok])
        ba = np.asarray(got.pixel_to_ray_batch(px), float)
        bb = np.asarray(want.pixel_to_ray_batch(px), float)
        d_inv = float(np.abs(ba - bb).max())
        check(
            d_inv == 0.0,
            f"{chart}: its pixels unproject bit-identically to {base}",
            f"max {d_inv:.2e}",
        )
    B.set_camera_context("SFMTOOL_PINHOLE", None)


def look_at(center):
    """Canonical world->camera pose of a camera at ``center`` looking at the
    origin (the camera looks along -Z, so its local +Z points along
    ``center``)."""
    z = np.asarray(center, float)
    z = z / np.linalg.norm(z)
    up = np.array([0.0, 1.0, 0.0])
    x = np.cross(up, z)
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    rot = np.stack([x, y, z])  # world -> camera
    return rot, -rot @ np.asarray(center, float)


def rotation_rig(n_img):
    """Pure-rotation poses: every camera centre at the world origin, only the
    orientation changing — the far-field regime the rotation core models."""
    rot = np.zeros((n_img, 3, 3))
    for i in range(n_img):
        rot[i] = Rotation.from_rotvec(
            np.array([0.04, 0.21, -0.03]) * (i - (n_img - 1) / 2.0)
        ).as_matrix()
    return rot, np.zeros((n_img, 3))


def make_scene(cam, n_img, n_pt, shell_radius, rig_radius, theta_max_deg, poses=None):
    """Planted poses/points plus their exact observations under ``cam``.

    Cameras sit on a small arc of radius ``rig_radius`` looking at the origin
    (or take the supplied ``poses``); points sit on a shell of radius
    ``shell_radius`` AROUND the rig, so each camera images far more than a
    hemisphere when ``cam`` is equidistant.  Observations are kept out to
    ``theta_max_deg`` off-axis.  Returns the flat-observation arrays the
    scripts consume."""
    rot = np.zeros((n_img, 3, 3))
    trans = np.zeros((n_img, 3))
    if poses is not None:
        rot, trans = poses
    else:
        for i in range(n_img):
            ang = 0.25 * (i - (n_img - 1) / 2.0)
            center = np.array(
                [
                    rig_radius * np.sin(ang),
                    0.12 * ((i % 3) - 1),
                    rig_radius * np.cos(ang),
                ]
            )
            rot[i], trans[i] = look_at(center)

    pts = np.zeros((n_pt, 3))
    for p in range(n_pt):
        theta = np.pi * (0.12 + 0.76 * p / (n_pt - 1.0))
        phi = 2.399963 * p
        rad = shell_radius * (1.0 + 0.15 * np.sin(3.1 * p))
        pts[p] = [
            rad * np.sin(theta) * np.cos(phi),
            rad * np.cos(theta),
            rad * np.sin(theta) * np.sin(phi),
        ]

    r_max = float(cam.focal_lengths[0]) * np.radians(theta_max_deg)
    cx, cy = WH[0] / 2.0, WH[1] / 2.0
    obs_c, obs_i, uv, behind = [], [], [], 0
    for i in range(n_img):
        x_cam = pts @ rot[i].T + trans[i]
        proj = np.asarray(cam.ray_to_pixel_batch(np.ascontiguousarray(x_cam)))
        finite = np.isfinite(proj).all(axis=1)
        rad_px = np.hypot(proj[:, 0] - cx, proj[:, 1] - cy)
        keep = finite & (rad_px <= r_max)
        for p in np.nonzero(keep)[0]:
            obs_c.append(p)
            obs_i.append(i)
            uv.append(proj[p])
            behind += int(x_cam[p, 2] > 0.0)
    order = np.lexsort((np.asarray(obs_i), np.asarray(obs_c)))
    return {
        "rot": rot,
        "trans": trans,
        "pts": pts,
        "obs_c": np.asarray(obs_c, np.uint32)[order],
        "obs_i": np.asarray(obs_i, np.uint32)[order],
        "u": np.ascontiguousarray(np.asarray(uv, float)[order]),
        "n_img": n_img,
        "n_cl": n_pt,
        "behind": behind,
    }


def run_suite(label, model, focal, shell, rig, theta_max, min_behind, n_pt=160):
    print(f"\n{label}  [{model} @ f = {focal:g} px]")
    # ONE camera context, in ``seed_camera``; ``exp_fast_seed`` re-exports its
    # accessors, so installing it through either module installs it for both.
    B._CAM_WH = WH
    F.set_camera_context(model, focal)
    cam = F.make_cam(focal)
    check(
        cam.model == model,
        "make_cam honours the camera context",
        f"model = {cam.model}",
    )
    check(
        np.allclose(F.make_cam().focal_lengths, (focal, focal)),
        "make_cam() with no focal falls back to the context focal",
    )

    s = make_scene(cam, 6, n_pt, shell, rig, theta_max)
    n_obs = len(s["obs_c"])
    check(
        s["behind"] >= min_behind,
        f"scene reaches past 90 deg ({s['behind']}/{n_obs} observations)",
    )

    # ── triangulate ────────────────────────────────────────────────────────
    used = np.ones(s["n_img"], bool)
    check(
        F.triangulate is B.triangulate,
        "exp_fast_seed and seed_camera share one triangulate",
    )
    rvec = Rotation.from_matrix(s["rot"]).as_rotvec()
    tri = F.triangulate(
        s["obs_c"], s["obs_i"], s["u"], rvec, s["trans"], used, s["n_cl"], focal
    )
    seen = np.bincount(s["obs_c"], minlength=s["n_cl"]) >= 2
    err = np.linalg.norm(tri[seen] - s["pts"][seen], axis=1)
    check(
        np.isfinite(err).all() and err.max() < 1e-8,
        "triangulate recovers the planted points",
        f"worst {np.nanmax(err):.3e} (n = {int(seen.sum())})",
    )
    check(
        np.isnan(tri[~seen]).all(),
        "triangulate leaves a cluster with fewer than two observations NaN",
        f"n = {int((~seen).sum())}",
    )
    # The fill form: only the missing rows are solved, in a new array.
    part = tri.copy()
    gone = np.zeros(s["n_cl"], bool)
    gone[::3] = True
    part[gone] = np.nan
    part[~gone] += 1.0
    filled = F.triangulate(
        s["obs_c"],
        s["obs_i"],
        s["u"],
        rvec,
        s["trans"],
        used,
        s["n_cl"],
        focal,
        fill=part,
    )
    check(
        filled is not part
        and np.isnan(part[gone]).all()
        and np.array_equal(filled[gone], tri[gone], equal_nan=True)
        and np.array_equal(filled[~gone], tri[~gone] + 1.0, equal_nan=True),
        "triangulate(fill=) solves the missing rows and leaves the others",
        f"{int(gone.sum())} of {s['n_cl']} rows refilled",
    )
    # One posed image only: no cluster has two posed views.
    one = np.zeros(s["n_img"], bool)
    one[0] = True
    lone = F.triangulate(
        s["obs_c"], s["obs_i"], s["u"], rvec, s["trans"], one, s["n_cl"], focal
    )
    none = F.triangulate(
        s["obs_c"], s["obs_i"], s["u"], rvec, s["trans"], ~used, s["n_cl"], focal
    )
    check(
        np.isnan(lone).all() and np.isnan(none).all(),
        "triangulate reads posed images only: one or none places nothing",
    )
    from_matrices = F.triangulate(
        s["obs_c"], s["obs_i"], s["u"], s["rot"], s["trans"], used, s["n_cl"], focal
    )
    check(
        np.allclose(from_matrices, tri, rtol=0.0, atol=1e-9, equal_nan=True),
        "triangulate takes rotation matrices as well as rotation vectors",
    )

    # ── resect_verified / pose_inlier_fraction on one image ────────────────
    # The image with the most observations: the resection needs a consensus
    # of 12 among the rows left alone below.
    img = int(np.argmax(np.bincount(s["obs_i"], minlength=s["n_img"])))
    sel = s["obs_i"] == img
    uv_i = np.ascontiguousarray(s["u"][sel])
    x_i = np.ascontiguousarray(s["pts"][s["obs_c"][sel]])
    rv_true = Rotation.from_matrix(s["rot"][img]).as_rotvec()
    tv_true = s["trans"][img]

    def pose_error(rv, tv):
        d_rot = np.degrees(
            (Rotation.from_rotvec(rv).inv() * Rotation.from_rotvec(rv_true)).magnitude()
        )
        return d_rot, float(np.linalg.norm(tv - tv_true))

    ans = F.resect_verified(cam, uv_i, x_i)
    if ans is None:
        check(False, "resect_verified finds a consensus")
    else:
        rv, tv, frac = ans
        d_rot, d_t = pose_error(rv, tv)
        check(
            d_rot < 1e-4 and d_t < 1e-4,
            "resect_verified recovers the planted pose",
            f"{d_rot:.2e} deg, |dt| {d_t:.2e}",
        )
        check(
            frac == 1.0,
            "resect_verified scores every exact observation inside 3 px",
            f"inlier fraction {frac:.4f}",
        )

    # Every fourth observation moved 80 px: the pose is still the planted one
    # and the score is the share of rows left alone, since it counts all rows
    # and not the consensus the pose was refined on.
    moved = np.arange(len(uv_i)) % 4 == 0
    uv_bad = uv_i.copy()
    uv_bad[moved] += np.array([80.0, -80.0])
    ans = F.resect_verified(cam, uv_bad, x_i)
    if ans is None:
        check(False, "resect_verified finds the consensus among moved observations")
    else:
        rv, tv, frac = ans
        d_rot, d_t = pose_error(rv, tv)
        check(
            d_rot < 1e-4 and d_t < 1e-4,
            "resect_verified recovers the planted pose with a quarter of the rows moved",
            f"{d_rot:.2e} deg, |dt| {d_t:.2e}",
        )
        check(
            frac == float((~moved).mean()),
            "resect_verified scores the share of all rows inside 3 px",
            f"inlier fraction {frac:.4f}, unmoved share {(~moved).mean():.4f}",
        )
    check(
        F.resect_verified(cam, uv_i[:11], x_i[:11]) is None,
        "resect_verified gives no pose below a consensus of 12",
    )

    # The growth loops score a pose with core's ``pose_inlier_fraction`` at the
    # quaternion ``quaternions_wxyz`` makes of their rotation vector.  At the
    # planted pose every exact observation is inside 1e-8 px and
    # the moved quarter is not; a conversion with its components in another
    # order would give another rotation and score no row.
    check(
        F.quaternions_wxyz is B.quaternions_wxyz,
        "exp_fast_seed and seed_camera share one quaternions_wxyz",
    )
    q_true = F.quaternions_wxyz(rv_true)
    exact = pose_inlier_fraction(cam, q_true, tv_true, uv_i, x_i, 1e-8)
    check(
        exact == 1.0,
        "pose_inlier_fraction scores every row at the planted pose's quaternion",
        f"inlier fraction {exact:.4f} at 1e-8 px over {len(uv_i)} obs",
    )
    partial = pose_inlier_fraction(cam, q_true, tv_true, uv_bad, x_i, 3.0)
    check(
        partial == float((~moved).mean()),
        "pose_inlier_fraction scores the share of rows left alone",
        f"inlier fraction {partial:.4f}, unmoved share {(~moved).mean():.4f}",
    )
    batch = F.quaternions_wxyz(rvec)
    from_matrices = F.quaternions_wxyz(s["rot"])
    check(
        batch.shape == from_matrices.shape == (s["n_img"], 4)
        and np.array_equal(batch[img], F.quaternions_wxyz(rvec[img]))
        and np.abs((batch * from_matrices).sum(axis=1)).min() > 1 - 1e-12,
        "quaternions_wxyz converts a pose alone, in a batch and from a matrix",
    )


def run_ray_suite():
    """Phase-2 suite: the ray-space seed path on a planted equidistant scene.

    Uses a wider rig than the primitive suite so the seed pair carries real
    translation parallax — a ray-space pair init is exactly what the affine
    factorization could not do here."""
    print(f"\nexp_fast_seed — ray-space seed (Phase 2)  [equidistant @ {F_EQUI:g} px]")
    B._CAM_WH = WH
    F.set_camera_context("SFMTOOL_FISHEYE", F_EQUI)
    cam = F.make_cam(F_EQUI)
    check(F.fisheye_stage1(), "fisheye_stage1() is armed by the camera context")
    check(
        abs(F.fisheye_ray_tol(F_EQUI) - F.FISHEYE_TOL_PX / F_EQUI) < 1e-15,
        "the angular bound is the pixel tolerance through dr/dtheta",
        f"{np.degrees(F.fisheye_ray_tol(F_EQUI)):.3f} deg",
    )

    s = make_scene(cam, 6, 200, shell_radius=6.0, rig_radius=2.4, theta_max_deg=105.0)
    n_obs = len(s["obs_c"])
    check(
        s["behind"] >= 60,
        f"ray-suite scene reaches past 90 deg ({s['behind']}/{n_obs} observations)",
    )

    # ── ray_pair_pose: E on rays -> pose -> ray-native chirality ────────────
    a, b = 0, 5
    ma, mb = s["obs_i"] == a, s["obs_i"] == b
    common, ia, ib = np.intersect1d(s["obs_c"][ma], s["obs_c"][mb], return_indices=True)
    x1 = np.ascontiguousarray(s["u"][ma][ia])
    x2 = np.ascontiguousarray(s["u"][mb][ib])
    pose = F.ray_pair_pose(x1, x2, F_EQUI)
    if pose is None:
        check(False, "ray_pair_pose finds a two-view consensus")
        return
    check(
        pose["essentialness"] < 1e-6,
        "the ray-space epipolar matrix is essential at the true camera",
        f"{pose['essentialness']:.2e}",
    )
    r_true = s["rot"][b] @ s["rot"][a].T
    t_true = s["trans"][b] - r_true @ s["trans"][a]
    d_rot = np.degrees(
        (
            Rotation.from_matrix(pose["rot"]).inv() * Rotation.from_matrix(r_true)
        ).magnitude()
    )
    cos_t = float(
        np.dot(pose["tvec"], t_true)
        / (np.linalg.norm(t_true) * np.linalg.norm(pose["tvec"]))
    )
    check(
        d_rot < 1e-6 and cos_t > 1 - 1e-9,
        "the decomposition recovers the planted relative pose",
        f"{d_rot:.2e} deg, baseline cos {cos_t:.12f}",
    )
    # The chirality-winning hypothesis must keep the WHOLE consensus, periphery
    # included — a z > 0 test would drop every beyond-90-degree observation.
    n_inl = int(np.asarray(pose["inliers"]).sum())
    check(
        pose["n_cheiral"] == n_inl,
        "ray-native chirality keeps every epipolar inlier",
        f"{pose['n_cheiral']}/{n_inl}",
    )
    d_a = np.asarray(cam.pixel_to_ray_batch(x1))
    check(
        int((d_a[np.asarray(pose["inliers"])][:, 2] <= 0).sum()) > 10,
        "the kept consensus includes beyond-hemisphere rays",
        f"{int((d_a[np.asarray(pose['inliers'])][:, 2] <= 0).sum())} rays with z <= 0",
    )
    par, _n = F.ray_pair_parallax(x1, x2, F_EQUI)
    check(
        np.isfinite(par) and par > 1.0,
        "ray_pair_parallax measures the pair's translation parallax",
        f"{par:.2f} deg",
    )

    # ── fisheye_window_seed: the whole window init, end to end ─────────────
    out = F.fisheye_window_seed(
        s["obs_c"].astype(np.int64),
        s["obs_i"].astype(np.int64),
        s["u"],
        np.arange(s["n_img"]),
        F_EQUI,
    )
    if out is None:
        check(False, "fisheye_window_seed produces a window solve")
        return
    inl, imgs, used, cl_ids, rvw, tvw, p_w = out
    check(
        int(used.sum()) == s["n_img"],
        "every window image joins by ray-P3P",
        f"{int(used.sum())}/{s['n_img']}",
    )
    check(inl > 0.99, "the window mini-BA fits the planted scene", f"inlier {inl:.4f}")
    # The solve is gauge-free (similarity), so compare after aligning the
    # planted cameras onto it: centres to a similarity, rotations to their own
    # best gauge rotation.
    r_est = Rotation.from_rotvec(rvw).as_matrix()
    r_ref = s["rot"]
    u_svd, _s, vt = np.linalg.svd(np.einsum("nji,njk->ik", r_est, r_ref))
    if np.linalg.det(u_svd @ vt) < 0:
        u_svd[:, 2] *= -1.0
    g = u_svd @ vt
    rot_err = Rotation.from_matrix(
        np.einsum("nij,nkj->nik", r_ref, np.einsum("nij,jk->nik", r_est, g))
    ).magnitude() * (180 / np.pi)
    check(
        rot_err.max() < 1e-3,
        "window camera rotations match the planted rig",
        f"worst {rot_err.max():.2e} deg",
    )

    # ── rotation_core_rays: the far-field ray-rotation core ────────────────
    # A pure-rotation rig (all centres at the origin) is the far-field regime
    # the core models; every pair is then explained by a rotation of rays.
    rig = make_scene(
        cam,
        6,
        200,
        shell_radius=6.0,
        rig_radius=0.0,
        theta_max_deg=105.0,
        poses=rotation_rig(6),
    )
    from sfmtool.geometry import fit_ray_rotation

    ra = np.ascontiguousarray(
        cam.pixel_to_ray_batch(np.ascontiguousarray(rig["u"][rig["obs_i"] == 0]))
    )
    ids_a = rig["obs_c"][rig["obs_i"] == 0]
    ids_b = rig["obs_c"][rig["obs_i"] == 3]
    common, ja, jb = np.intersect1d(ids_a, ids_b, return_indices=True)
    rb = np.ascontiguousarray(
        cam.pixel_to_ray_batch(np.ascontiguousarray(rig["u"][rig["obs_i"] == 3][jb]))
    )
    fit = fit_ray_rotation(
        np.ascontiguousarray(ra[ja]), rb, max_angle_rad=F.fisheye_ray_tol(F_EQUI)
    )
    if fit is None:
        check(False, "fit_ray_rotation explains a parallax-free fisheye pair")
    else:
        r_true = rig["rot"][3] @ rig["rot"][0].T
        d = np.degrees(
            (
                Rotation.from_matrix(np.asarray(fit["rotation"])).inv()
                * Rotation.from_matrix(r_true)
            ).magnitude()
        )
        check(
            d < 1e-6 and np.asarray(fit["inliers"]).all(),
            "fit_ray_rotation recovers a parallax-free pair's rotation",
            f"{d:.2e} deg, {int(np.asarray(fit['inliers']).sum())}/{len(ra[ja])} inliers",
        )
    core = F.rotation_core_rays(
        rig["obs_c"].astype(np.int64),
        rig["obs_i"].astype(np.int64),
        rig["u"],
        rig["n_img"],
        rig["n_cl"],
        F_EQUI,
    )
    check(
        core is not None,
        "rotation_core_rays builds a far-field skeleton on a rotating rig",
    )
    if core is not None:
        _inl, _par, _rv, _tv, _pts, pm, _med = core
        check(
            int(pm.sum()) >= 3,
            "the core poses a skeleton from the ray-rotation edges",
            f"{int(pm.sum())}/{rig['n_img']} posed",
        )


def run_release_suite():
    """Phase 3b — the equidistant focal scan and the free-focal release.

    Three things, on the same planted equidistant scene: the FOV-derived scan
    grid is the band the focal vote itself scans; the scripts' free-focal BA
    recovers a PERTURBED focal (the kernel's ``opt_f`` now admits
    EQUIDISTANT_FISHEYE, and its analytic focal column is exact for the map);
    and the same solve with ``opt_f = False`` returns the input focal
    untouched, so the release is what moves it and not the trim schedule."""
    print("\nPhase 3b — equidistant focal scan and release")
    B._CAM_WH = WH
    F.set_camera_context("SFMTOOL_FISHEYE", F_EQUI)
    check(F.fisheye_stage1(), "the fisheye stage-1 gate is armed")

    lo, hi = F.fisheye_focal_band()
    grid = F.lattice_window(F_EQUI)
    k_mid = F.lattice_index(F_EQUI)
    check(
        len(grid) == 5
        and grid.min() >= lo
        and grid.max() <= hi
        and abs(grid[2] - F.lattice_focal(k_mid)) < 1e-9
        and abs(np.log(grid[2] / F_EQUI)) <= 0.5 * np.log(F.SCAN_RATIO) + 1e-12,
        "the scan window is the five lattice rungs nearest the verdict, in band",
        f"[{', '.join(f'{v:.1f}' for v in grid)}] in [{lo:.1f}, {hi:.1f}]",
    )
    # The rungs are the capture's, not the verdict's: a verdict moved by less
    # than half a step from its nearest rung scans the same window.
    shifted = F.lattice_window(F.lattice_focal(k_mid) * F.SCAN_RATIO**0.4)
    check(
        np.array_equal(grid, shifted)
        and np.allclose(np.diff(np.log(grid)), np.log(F.SCAN_RATIO)),
        "the scan window sits on the capture's fixed log lattice",
    )
    # The floor a release must clear sits BELOW the capture's own focal — the
    # pinhole 0.3 x max(w, h) would reject it (kerry: 138 px against 144).
    check(
        F.focal_floor() < F_EQUI < 0.3 * max(WH),
        "the release floor is FOV-derived, not the pinhole plausibility bound",
        f"floor {F.focal_floor():.1f} px, pinhole floor {0.3 * max(WH):.1f} px",
    )

    cam = F.make_cam(F_EQUI)
    s = make_scene(cam, 8, 220, shell_radius=6.0, rig_radius=1.2, theta_max_deg=105.0)
    n_obs = len(s["obs_c"])
    check(
        s["behind"] >= 60,
        f"release scene reaches past 90 deg ({s['behind']}/{n_obs} observations)",
    )

    # Focal and depth trade, so a perturbed start scales the whole scene with
    # the focal — exactly what the scan's per-candidate rescale does.
    f_start = 0.91 * F_EQUI
    scale = f_start / F_EQUI
    rvec = Rotation.from_matrix(s["rot"]).as_rotvec()
    tvec = s["trans"] * scale
    pts0 = s["pts"] * scale
    # Every image is posed, and `all_rows` sets no row budget, so each solve
    # below is over every observation of the scene.
    posed = np.ones(s["n_img"], bool)
    args = (s["obs_c"], s["obs_i"], s["u"], rvec, tvec, pts0)
    every = F.all_rows(posed)
    fixed = F.adjust_point_subset(F.make_cam(f_start), *args, every, opt_f=False)
    check(
        fixed["focal"] == f_start,
        "opt_f = False leaves the equidistant focal bit-identical",
        f"{fixed['focal']!r}",
    )
    free = F.adjust_point_subset(F.make_cam(f_start), *args, every, opt_f=True)
    f_free, rv_r, inl = free["focal"], free["rvec"], free["inlier_count"] / n_obs
    res = np.asarray(free["residual_norms"])
    err = abs(f_free - F_EQUI) / F_EQUI
    check(
        err < 0.01,
        "free-focal BA recovers the planted equidistant focal",
        f"{f_start:.1f} -> {f_free:.2f} px (planted {F_EQUI:g}), err {100 * err:.2f}%",
    )
    check(
        bool(np.all(free["observation_in_adjustment"]))
        and float(np.median(res[np.isfinite(res)])) < 0.05
        and inl > 0.99,
        "the released solve fits the observations",
        f"median {np.median(res[np.isfinite(res)]):.3e} px, inlier<2px "
        f"{100 * inl:.1f}%",
    )
    d_rot = np.degrees(
        (Rotation.from_rotvec(rv_r).inv() * Rotation.from_matrix(s["rot"])).magnitude()
    ).max()
    check(d_rot < 0.05, "the release did not bend the rotations", f"{d_rot:.2e} deg")

    # The step against the kernel it runs.  Under the row budget, with no cap
    # binding, the step is given every row of a cluster with two observations.
    # It has to return what the kernel returns for those rows, bit for bit, as
    # rotation vectors, and score them over every observation of the scene.
    rank_o = -np.bincount(s["obs_c"], minlength=s["n_cl"])[s["obs_c"]].astype(float)
    rank_c = F.cluster_rank(s["obs_c"], rank_o, s["n_cl"])
    rows = np.bincount(s["obs_c"], minlength=s["n_cl"])[s["obs_c"]] >= 2
    ref = B.bundle_adjust_one_camera(
        F.make_cam(f_start),
        B.quaternions_wxyz(rvec),
        np.ascontiguousarray(tvec),
        np.ascontiguousarray(pts0),
        np.ascontiguousarray(s["u"][rows]),
        s["obs_i"][rows].astype(np.uint32),
        s["obs_c"][rows].astype(np.uint32),
        opt_f=True,
        schedule=[(50.0, 5.0), (12.0, 2.0), (4.0, 1.0)],
        max_iters=60,
    )
    res_ref = np.asarray(ref["residual_norms"])
    budget = F.row_budget(posed, rank_c)
    out = F.adjust_point_subset(F.make_cam(f_start), *args, budget, opt_f=True)
    res_step = np.asarray(out["residual_norms"])
    check(
        np.array_equal(np.asarray(out["observation_in_adjustment"]), rows)
        and out["focal"] == ref["focal"]
        and np.array_equal(
            out["rvec"],
            Rotation.from_quat(
                np.asarray(ref["quaternions_wxyz"])[:, [1, 2, 3, 0]]
            ).as_rotvec(),
        )
        and np.array_equal(out["translations"], ref["translations"])
        and np.array_equal(out["points"], ref["points"], equal_nan=True)
        and np.array_equal(res_step[rows], res_ref)
        and bool(np.all(np.isposinf(res_step[~rows]))),
        "the adjustment step returns the kernel's solve of the rows it selects",
        f"{int(rows.sum())}/{n_obs} rows, f {out['focal']:.2f} px",
    )
    check(
        out["inlier_denominator"] == n_obs
        and out["inlier_fraction"] == float((res_ref < 2.0).sum() / n_obs)
        and out["inlier_fraction"] > 0.9,
        "its inlier fraction is over every observation of the posed images",
        f"{100 * out['inlier_fraction']:.1f}% of {n_obs}",
    )
    # The per-image cap binds on the rows and on the denominator alike, and
    # the rows it keeps are those of the clusters ranked first.
    cap = 40
    per_img = np.bincount(s["obs_i"], minlength=s["n_img"])
    saved = F.OBS_PER_IMG
    F.OBS_PER_IMG = cap
    try:
        capped = F.adjust_point_subset(
            F.make_cam(f_start), *args, F.row_budget(posed, rank_c), opt_f=False
        )
    finally:
        F.OBS_PER_IMG = saved
    in_adj = np.asarray(capped["observation_in_adjustment"])
    kept_img = np.bincount(s["obs_i"][in_adj], minlength=s["n_img"])
    worst_kept = np.full(s["n_img"], -np.inf)
    np.maximum.at(worst_kept, s["obs_i"][in_adj], rank_o[in_adj])
    best_left = np.full(s["n_img"], np.inf)
    np.minimum.at(best_left, s["obs_i"][~in_adj], rank_o[~in_adj])
    check(
        per_img.max() > cap
        and kept_img.max() <= cap
        and capped["inlier_denominator"] == int(np.minimum(per_img, cap).sum())
        and capped["focal"] == f_start,
        "the per-image row cap bounds the adjustment's rows and its denominator",
        f"{int(in_adj.sum())} rows, at most {int(kept_img.max())} per image, "
        f"denominator {capped['inlier_denominator']}",
    )
    check(
        bool(np.all(worst_kept <= best_left)),
        "the capped rows are those of the clusters ranked first in each image",
    )


def run_embed_suite():
    """Phase 4 — the photometric layer's model-generic pieces.

    Three things the finalization's embed and its culls rest on, checked on
    planted equidistant geometry rather than inferred:

    1. ``_colmap_proj_jacobian`` — the camera's own 2x3 pixel Jacobian, which
       replaces the writer's hardcoded pinhole one when a surfel frame is
       solved.  Checked against the projection's exact degree-0 homogeneity
       identities (``J.x = 0``, ``J(s.x) = J(x)/s``) at theta straddling 90
       degrees, where no image-plane form exists at all.
    2. ``_in_field`` / ``_cam_depth`` — the model-aware replacements for the
       ``-z > 0`` cheirality test and the ``-z`` depth measure that the culls,
       the collapse, the eviction gate and the infinity gate all took.
    3. The extent law.  A detection of ``r_px`` reference pixels subtends
       ``r_px / f`` radians everywhere under ``theta = r / f``, so at range
       ``d`` it spans ``r_px * d / f`` world units; the pinhole ``z / f`` form
       is that times ``cos(theta)``.  The projected patch is anisotropic by
       exactly ``theta / sin(theta)`` — the analytic periphery figure the real
       captures are measured against."""
    print("\nPhase 4 — embed / photometric layer under fisheye")
    B._CAM_WH = WH
    B.set_camera_context("SFMTOOL_FISHEYE", F_EQUI)
    check(B.fisheye_stage1(), "the bootstrap's fisheye gate is armed")
    cam = B.make_cam(F_EQUI)
    s_flip = np.array([1.0, -1.0, -1.0])

    # Camera-frame points (COLMAP +Z forward) over a theta sweep past 90 deg.
    degs = np.array([5.0, 40.0, 80.0, 89.0, 91.0, 100.0, 120.0])
    phis = np.array([0.0, 1.24, 2.71])
    xc_col, thetas = [], []
    for d in degs:
        for ph in phis:
            t = np.radians(d)
            rad = 1.0 + 0.7 * np.sin(3.0 * d)
            xc_col.append(
                rad
                * np.array([np.sin(t) * np.cos(ph), np.sin(t) * np.sin(ph), np.cos(t)])
            )
            thetas.append(d)
    xc_col = np.ascontiguousarray(np.asarray(xc_col))
    thetas = np.asarray(thetas)
    n_past = int((thetas > 90).sum())
    check(
        n_past >= 6, f"the Jacobian sweep reaches past 90 deg ({n_past}/{len(thetas)})"
    )

    jac = B._colmap_proj_jacobian(cam, xc_col, s_flip)
    check(np.isfinite(jac).all(), "the Jacobian is finite at every theta")
    # Degree-0 homogeneity: the projection depends on the ray's DIRECTION only.
    jx = np.einsum("nij,nj->ni", jac, xc_col)
    scale = np.linalg.norm(jac, axis=(1, 2)) * np.linalg.norm(xc_col, axis=1)
    rel = np.abs(jx).max(axis=1) / np.maximum(scale, 1e-300)
    check(
        rel.max() < 1e-6,
        "J . x = 0 (the projection is scale-free)",
        f"max {rel.max():.2e}",
    )
    jac2 = B._colmap_proj_jacobian(cam, np.ascontiguousarray(2.0 * xc_col), s_flip)
    d_hom = np.abs(jac2 - 0.5 * jac).max() / np.abs(jac).max()
    check(d_hom < 1e-6, "J(2x) = J(x)/2", f"max rel {d_hom:.2e}")
    # The minimum-norm right inverse exists and inverts, at every theta — this
    # is what replaces the pinhole `(z/f)[I; 0]` in the surfel-frame solve.
    err_inv = max(
        float(np.abs(jac[k] @ np.linalg.pinv(jac[k]) - np.eye(2)).max())
        for k in range(len(jac))
    )
    check(err_inv < 1e-8, "J . pinv(J) = I at every theta", f"max {err_inv:.2e}")
    # ...and its null direction is the viewing ray itself.
    null_err = 0.0
    for k in range(len(jac)):
        b0 = np.linalg.pinv(jac[k])
        n = xc_col[k] / np.linalg.norm(xc_col[k])
        null_err = max(null_err, float(np.abs(b0.T @ n).max()))
    check(
        null_err < 1e-8,
        "the right inverse is orthogonal to the viewing ray",
        f"max {null_err:.2e}",
    )

    # `_in_field` / `_cam_depth`: canonical frame (-Z forward).
    xc_can = np.ascontiguousarray(xc_col * s_flip)
    fld = B._in_field(cam, xc_can)
    theta_max = np.degrees(0.5 * min(WH) / F_EQUI)
    want = thetas <= theta_max + 1e-9
    check(
        theta_max > 100.0 and np.array_equal(fld, want),
        "_in_field is the model's imaged cone, not the 90 deg half-space",
        f"cone {theta_max:.1f} deg, {int(fld.sum())}/{len(fld)} in field",
    )
    d_rng = B._cam_depth(xc_can)
    check(
        (d_rng > 0).all(),
        "_cam_depth is the ray range under fisheye (positive past 90 deg)",
        f"min {d_rng.min():.3f}",
    )
    B.set_camera_context("SFMTOOL_PINHOLE", F_PIN)
    check(
        np.array_equal(B._in_field(cam, xc_can), -xc_can[:, 2] > 0)
        and np.allclose(B._cam_depth(xc_can), -xc_can[:, 2]),
        "both fall back to the pinhole half-space / -z reading with no context",
    )
    B.set_camera_context("SFMTOOL_FISHEYE", F_EQUI)

    # The extent law, measured through the model rather than asserted.
    r_px = 6.0
    bad_ratio, aniso_err = [], []
    for k in range(len(xc_col)):
        p = xc_can[k]
        d = float(np.linalg.norm(p))
        n_hat = p / d
        # Fronto square patch of the RANGE-rule half-size, in the tangent plane.
        u = np.cross(n_hat, [0.0, 0.0, 1.0] if abs(n_hat[2]) < 0.9 else [1.0, 0.0, 0.0])
        u /= np.linalg.norm(u)
        v = np.cross(n_hat, u)
        ext = r_px * d / F_EQUI
        j = B._colmap_proj_jacobian(
            cam, np.ascontiguousarray((p * s_flip)[None, :]), s_flip
        )[0]
        # d(u,v)/d(s,t) of the patch, in canonical world-frame offsets.
        m = np.stack([j @ (u * ext * s_flip), j @ (v * ext * s_flip)], axis=1)
        sv = np.linalg.svd(m, compute_uv=False)
        t = np.radians(thetas[k])
        ideal = t / max(np.sin(t), 1e-12)
        # The RADIAL half-size is r_px at every theta under the range rule.
        bad_ratio.append(abs(sv.min() / r_px - 1.0))
        aniso_err.append(abs(sv.max() / sv.min() / ideal - 1.0))
    check(
        max(bad_ratio) < 1e-3,
        "the range extent rule projects to r_px at EVERY theta",
        f"max deviation {100 * max(bad_ratio):.3f}% over {len(bad_ratio)} samples",
    )
    check(
        max(aniso_err) < 1e-3,
        "the projected patch anisotropy is exactly theta / sin(theta)",
        f"max deviation {100 * max(aniso_err):.3f}%; at 120 deg the ratio is "
        f"{np.radians(120) / np.sin(np.radians(120)):.3f}",
    )
    # And the pinhole form the writer used shrinks by cos(theta) — the defect
    # in one number, at the theta band the real captures actually populate.
    shrink = np.cos(np.radians(75.0))
    check(
        abs(shrink - 0.2588) < 1e-3,
        "the pinhole z/f extent rule would shrink a 75 deg patch to cos(theta)",
        f"{100 * shrink:.1f}% of its true size",
    )


def run_finalization_suite():
    """Phase 5 — the finalization chain's model-dependent pieces.

    Two facts the cull chain rests on, on planted equidistant geometry.  A
    third — that ``recompute_point_errors`` keeps its past-90-degree
    observations, where the hardcoded perspective cheirality test plus the
    gnomonic ``(x/-z, y/-z)`` projection used to drop them and leave a fisheye
    point observed only past 90 degrees with the "no valid observation" error
    of 0.0 — needs an ``embedded_patches`` reconstruction and is pinned in Rust
    (``reconstruction::data::tests``); it matters because that array is what
    the points-at-infinity classifier calibrates its angular noise from.

    1. Rotation-locked resection scores its peripheral observations.  Its rows
       are ray-space and model-agnostic but SIGN-BLIND, and its trim gate used
       to be the perspective half-space — which scores every past-90-degree
       observation invalid and leaves the rotation core's translation on the
       on-axis subset.  The gate is now positive RANGE along the observed ray,
       which must still reject the antipodal reflection.
    2. ``PatchCloud.from_tracks`` under ``extent="pixel_radius"`` sizes a
       peripheral patch by the ray RANGE, not by ``|z|``."""
    from sfmtool.geometry import resect_translation
    from sfmtool.patches import CameraViews, PatchCloud

    print("\nPhase 5 — finalization chain under fisheye")
    B._CAM_WH = WH
    B.set_camera_context("SFMTOOL_FISHEYE", F_EQUI)
    cam = B.make_cam(F_EQUI)

    # -- 1: a wide scene whose observations straddle 90 degrees -------------
    rot = Rotation.from_rotvec([0.15, -0.1, 0.05])
    t_true = np.array([0.4, -0.25, 0.3])
    rng = np.random.default_rng(20260809)
    pts_w, uv, thetas = [], [], []
    while len(pts_w) < 120:
        th = rng.uniform(0.15, 1.9)
        ph = rng.uniform(-np.pi, np.pi)
        d = 3.0 + 2.0 * rng.random()
        c = d * np.array(
            [np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), -np.cos(th)]
        )
        p = cam.ray_to_pixel_batch(np.ascontiguousarray(c[None, :]))[0]
        if not np.isfinite(p).all() or not (0 <= p[0] < WH[0] and 0 <= p[1] < WH[1]):
            continue
        pts_w.append(rot.inv().apply(c - t_true))
        uv.append(p)
        thetas.append(np.degrees(th))
    pts_w = np.ascontiguousarray(np.asarray(pts_w))
    uv = np.ascontiguousarray(np.asarray(uv))
    thetas = np.asarray(thetas)
    n_past = int((thetas > 90).sum())
    check(
        n_past >= 12,
        f"the wide scene reaches past 90 deg ({n_past}/{len(thetas)} observations)",
    )
    q = np.ascontiguousarray(rot.as_quat()[[3, 0, 1, 2]])
    out = resect_translation(
        camera=cam,
        rotation_wxyz=q,
        points=pts_w,
        uv=uv,
        max_error_px=2.0,
        min_inliers=10,
    )
    check(out is not None, "rotation-locked resection succeeds on the wide scene")
    if out is not None:
        inl = np.asarray(out["inliers"])
        check(
            bool(inl.all()),
            "resection keeps EVERY peripheral observation",
            f"{int(inl.sum())}/{len(inl)} kept, "
            f"{int(inl[thetas > 90].sum())}/{n_past} of the past-90-degree ones "
            "(the half-space gate kept 0 of them)",
        )
        err = float(np.linalg.norm(np.asarray(out["translation"]) - t_true))
        check(err < 1e-8, "resection recovers the planted translation", f"{err:.2e}")
    # The antipodal reflection is still refused: same observed ray, opposite
    # side of the camera — the one thing the sign-blind rows need the gate for.
    c0 = rot.apply(pts_w[0]) + t_true
    mirror_w = rot.inv().apply(-c0 - t_true)
    out2 = resect_translation(
        camera=cam,
        rotation_wxyz=q,
        points=np.ascontiguousarray(np.vstack([pts_w, mirror_w[None, :]])),
        uv=np.ascontiguousarray(np.vstack([uv, uv[0][None, :]])),
        max_error_px=2.0,
        min_inliers=10,
    )
    check(
        out2 is not None and not bool(np.asarray(out2["inliers"])[-1]),
        "resection still refuses the antipodal reflection of an observation",
    )

    # -- 2: from_tracks reads the camera model, not just the focal ----------
    th = np.radians(100.0)
    d = 4.0
    positions = np.array(
        [[d * np.sin(th), 0.0, -d * np.cos(th), 1.0]], dtype=np.float64
    )
    views = CameraViews(
        [cam],
        np.array([[1.0, 0.0, 0.0, 0.0]], np.float64),
        np.zeros((1, 3), np.float64),
    )
    cloud = PatchCloud.from_tracks(
        views,
        positions,
        np.array([0], np.uint32),
        np.array([0], np.uint32),
        normal="mean_viewing",
        extent="pixel_radius",
        extent_value=6.0,
        pixel_reduce="min",
    )
    got = float(cloud[0].half_extent[0])
    want = 6.0 * d / F_EQUI
    check(
        abs(got / want - 1.0) < 1e-9,
        "from_tracks sizes a 100 deg pixel_radius patch by the ray RANGE",
        f"{got:.6f} vs {want:.6f}; the |z| reading would give "
        f"{6.0 * d * abs(np.cos(th)) / F_EQUI:.6f}",
    )


def run_phase6_suite():
    """Phase 6: fleet integration.

    1. ``PatchExtent::FeatureSize`` is the UNIFORM Jacobian rule — the keypoint
       scale back-projected through the view's own camera, so a pinhole sizes by
       ``|z|`` and an equidistant fisheye by the ray range.  Before Phase 6 the
       finite branch applied the range reading to every model, which oversizes a
       perspective patch by ``sec(theta)``.
    2. The routing override is tri-state: only ``"0"`` refuses a confirmed
       verdict."""
    from sfmtool.patches import CameraViews, PatchCloud

    print("\nPhase 6 — fleet integration")
    B._CAM_WH = WH

    # -- 1: FeatureSize reads the view camera, not just its focal -----------
    # One point at 55 deg off axis, in domain for both models, one observation
    # with a 3 px keypoint scale.
    th, d, sigma, factor = np.radians(55.0), 4.0, 3.0, 2.5
    positions = np.array([[d * np.sin(th), 0.0, -d * np.cos(th), 1.0]], np.float64)
    tpi, tii = np.array([0], np.uint32), np.array([0], np.uint32)
    quat = np.array([[1.0, 0.0, 0.0, 0.0]], np.float64)
    trans = np.zeros((1, 3), np.float64)

    def feature_half(model):
        B.set_camera_context(model, F_EQUI)
        views = CameraViews([B.make_cam(F_EQUI)], quat, trans)
        cloud = PatchCloud.from_tracks(
            views,
            positions,
            tpi,
            tii,
            keypoint_scales=np.array([sigma], np.float64),
            normal="mean_viewing",
            extent="feature_size",
            extent_value=factor,
            feature_reduce="median",
        )
        return float(cloud[0].half_extent[0])

    try:
        got_eq = feature_half("SFMTOOL_FISHEYE")
        got_pin = feature_half("SFMTOOL_PINHOLE")
    finally:
        B.set_camera_context("SFMTOOL_PINHOLE", None)
    want_eq = factor * sigma * d / F_EQUI
    want_pin = factor * sigma * d * np.cos(th) / F_EQUI
    check(
        abs(got_eq / want_eq - 1.0) < 1e-9,
        "FeatureSize sizes an equidistant patch by the ray RANGE",
        f"{got_eq:.6f} vs {want_eq:.6f}",
    )
    check(
        abs(got_pin / want_pin - 1.0) < 1e-9,
        "FeatureSize sizes a pinhole patch by |z| (the uniform Jacobian rule)",
        f"{got_pin:.6f} vs {want_pin:.6f}; the pre-Phase-6 range reading would "
        f"give {want_eq:.6f}",
    )

    # -- 2: the routing override is tri-state -------------------------------
    check(
        F.fisheye_routing_override(None) is True
        and F.fisheye_routing_override("1") is True
        and F.fisheye_routing_override("0") is False,
        "a confirmed verdict routes unless SFMTOOL_FISHEYE_SEED=0 refuses it",
    )
    check(
        F.VOTE_BAND_FLOOR_LOG > 0 and F.VOTE_BAND_FLOOR_LOG < np.log(1.05),
        "the vote's precision band has a floor inside the measured accuracy",
        f"{F.VOTE_BAND_FLOOR_LOG:.5f}",
    )


def run_bspline_context_suite():
    """A COEFFICIENT-BEARING SFMTOOL_FISHEYE context — what a lens rung installs.

    Mirrors the Phase-3a representation cross-check for a context carrying
    explicit coefficient slots: eight ZERO coefficients parameterize the SAME
    map as EQUIDISTANT_FISHEYE (allocating slots moves nothing), a bent spline
    still inverts past 90 degrees, and the context plumbing (``make_cam``,
    ``fisheye_stage1``, ``focal_floor``, ``_field_theta_max``) reads the
    installed lens rather than falling through a default arm.  The model's own
    maps are pinned in Rust (``camera/distortion/tests.rs``); this covers only
    the script layer the lens flows through."""
    from sfmtool.geometry import CameraIntrinsics

    print("\nSFMTOOL_FISHEYE — a context carrying coefficients")
    w, h = WH
    B._CAM_WH = WH
    theta_max = 0.5 * min(WH) / F_EQUI  # the zero-spline rim angle
    B.set_camera_context(
        "SFMTOOL_FISHEYE", F_EQUI, bspline=np.zeros(8), d_max=theta_max
    )
    check(B.fisheye_stage1(), "a lens-bearing context still arms the fisheye gate")
    cam = B.make_cam(F_EQUI)
    check(
        cam.model == "SFMTOOL_FISHEYE"
        and float(cam.parameters["bspline_coeff_count"]) == 8.0
        and abs(float(cam.parameters["bspline_theta_max"]) - theta_max) < 1e-12,
        "make_cam builds the installed lens: model, slots and domain",
        f"model = {cam.model}, {int(cam.parameters['bspline_coeff_count'])} slots",
    )
    check(
        abs(F.focal_floor() - 0.075 * max(WH)) < 1e-12,
        "focal_floor keeps the FOV-derived fisheye floor whatever the lens",
        f"{F.focal_floor():.1f} px",
    )

    equi = CameraIntrinsics.from_dict(
        {
            "model": "EQUIDISTANT_FISHEYE",
            "width": w,
            "height": h,
            "parameters": {
                "focal_length": F_EQUI,
                "principal_point_x": w / 2.0,
                "principal_point_y": h / 2.0,
            },
        }
    )
    rays = []
    for deg in (0.0, 30.0, 60.0, 89.0, 90.0, 91.0, 95.0, 105.0):
        for phi_deg in (0.0, 71.0, 200.0):
            t, p = np.radians(deg), np.radians(phi_deg)
            rays.append([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), -np.cos(t)])
    rays = np.ascontiguousarray(np.asarray(rays, float))
    px_p = np.asarray(cam.ray_to_pixel_batch(rays))
    px_e = np.asarray(equi.ray_to_pixel_batch(rays))
    d_fwd = np.abs(px_p - px_e).max()
    check(
        d_fwd == 0.0,
        "a zero spline is the exact equidistant map (bit for bit)",
        f"max {d_fwd:.2e} px",
    )
    check(
        abs(B._field_theta_max(cam) - theta_max) < 1e-9,
        "_field_theta_max reads the rim through the model's own inverse",
        f"{np.degrees(B._field_theta_max(cam)):.1f} deg",
    )

    # A bent spline: make_cam_bspline builds it and the monotone spline still
    # inverts its own projection past 90 degrees.
    coeffs = np.array([-0.001, -0.004, -0.01, -0.02, -0.03, -0.05, -0.07, -0.09])
    camp = B.make_cam_bspline(F_EQUI, coeffs, 2.0)
    px_b = np.asarray(camp.ray_to_pixel_batch(rays))
    back = np.asarray(camp.pixel_to_ray_batch(np.ascontiguousarray(px_b)))
    d_rt = np.abs(back - rays).max()
    check(
        d_rt < 1e-9,
        "a bent spline round-trips pixel <-> ray past 90 deg",
        f"max {d_rt:.2e}",
    )
    d_bend = np.abs(px_b - px_e).max()
    check(
        d_bend > 1.0,
        "the bent spline actually moves the periphery",
        f"max {d_bend:.1f} px",
    )


SALVAGE_MODEL = "finite"
SALVAGE_FRAMES = tuple(f"f{i:02d}" for i in range(14))


def _warp_block(raws):
    """One evaluation block carrying a warp reading per frame.

    ``frame_warp_nf`` is a MEMBER-RELATIVE channel: rung 2 gates each frame on
    its reading over its own member's median frame, so a block states raw
    readings and the pass forms the ratios itself -- which is what makes a
    trimmed core's bars move when the loud frames leave."""
    return {
        "warp_epipolar": {
            "frames": [{"name": n, "nf_med": float(v)} for n, v in sorted(raws.items())]
        }
    }


def _warp_gates(bar):
    """Fleet frame gates carrying one bar on the warp channel."""
    return {
        "frame_gates": {
            SALVAGE_MODEL: {
                "frame_warp_nf": {
                    "value": float(bar),
                    "quantile": 0.95,
                    "by_family": {},
                }
            }
        }
    }


def _salvage_stub(R2, reading, gates):
    """A `take_trim` that measures a synthetic core instead of a `.sfmr`.

    ``reading`` maps the surviving frame set to that set's raw readings, which
    is where CONTAMINATION lives: a specimen whose good frames only read badly
    while a catastrophic frame is still in the member states exactly that.  The
    core passes when no surviving frame is past the fleet frame bar, which
    stands in for the member gates a real core is judged on."""

    def take_trim(cut, ctx, hyp, row, **kw):
        keep = [n for n in SALVAGE_FRAMES if n not in set(cut)]
        block = _warp_block(reading(keep))
        left, _ = R2.defect_frames({"evaluation": block}, gates, SALVAGE_MODEL, "other")
        trim = {
            "ok": not left,
            "frames_dropped": sorted(cut),
            "frames_after": len(keep),
            "frames_kept": list(keep),
            "core_evidence": [{"channel": "frame_warp_nf"} for _ in sorted(left)],
        }
        if left:
            trim["reason"] = "the trimmed core still fails frame_warp_nf"
        return trim, block

    return take_trim


def _reseat_stub(accept, seated, calls):
    """A `resect_group` that states a verdict per target without a `.sfmr`.

    ``accept`` names the frames the primitive would accept; every other target
    comes back refused for NO SUPPORT, which is what a stranger to the
    structure reads as.  Accepted names land in ``seated``, which is what lets
    a specimen's readings say whether a re-seat repaired the frame, and every
    call is recorded in ``calls``, which is what says a frame was never tried
    twice.

    The walk state it hands back carries no reconstruction and no arrays: the
    artifact I/O stays stubbed at `take_trim` exactly as it is for a plain
    trim, so what runs here is the walk's own routing and nothing else."""

    def resect_group(state, group, cut, ctx, hyp, row):
        calls.append(sorted(group))
        images = []
        for name in sorted(group):
            ok = name in accept
            images.append(
                {
                    "image_name": name,
                    "correspondences": 40 if ok else 0,
                    "inlier_fraction": 0.62 if ok else 0.0,
                    "accepted": ok,
                    "refusal": (
                        None
                        if ok
                        else "no support: 0 held-out finite points and 0 bearings"
                    ),
                    "rotation_deg": 0.39 if ok else 0.0,
                    "translation_scene": 0.011 if ok else None,
                }
            )
            if ok:
                seated.add(name)
        report = {
            "images": images,
            "targets": len(images),
            "accepted": sum(1 for i in images if i["accepted"]),
            "refused": sum(1 for i in images if not i["accepted"]),
            "retriangulated": 120,
        }
        return report, state["recon"], state["arrays"]

    return resect_group


def _run_walk(R2, reading, bar, resect=None, reseat=None):
    """Walk one synthetic member and hand back `(cut, iterations, trim)`.

    Without ``resect`` the context ships no member arrays, which is the walk of
    a member whose release cannot state a re-seated core: drop-only, as it has
    always been.  With one, the arrays are there and the resection is stubbed;
    ``reseat`` sets the kill switch for the run."""
    import os

    gates = _warp_gates(bar)
    hyp = {"idx": 0, "evaluation": _warp_block(reading(list(SALVAGE_FRAMES)))}
    row = {
        "idx": 0,
        "model": SALVAGE_MODEL,
        "family": "other",
        "release_file": "member.sfmr",
    }
    named, _ = R2.defect_frames(hyp, gates, SALVAGE_MODEL, "other")
    ctx = {"gates": gates}
    saved, saved_resect = R2.take_trim, R2.resect_group
    saved_env = os.environ.get("SFMTOOL_RUNG2_RESEAT")
    R2.take_trim = _salvage_stub(R2, reading, gates)
    if resect is not None:
        # A member with arrays is a member whose re-seated core can be
        # measured, which is what arms the re-seat at all.
        ctx["arrays"] = {0: {"idx": 0}}
        R2.resect_group = resect
    if reseat is not None:
        os.environ["SFMTOOL_RUNG2_RESEAT"] = reseat
    try:
        trim, iters, cut, _ev = R2.salvage_frame_walk(
            ctx, hyp, row, named, len(SALVAGE_FRAMES)
        )
    finally:
        R2.take_trim, R2.resect_group = saved, saved_resect
        if reseat is not None:
            if saved_env is None:
                os.environ.pop("SFMTOOL_RUNG2_RESEAT", None)
            else:
                os.environ["SFMTOOL_RUNG2_RESEAT"] = saved_env
    return cut, iters, trim


def _densify_graph(R2, members, n_img):
    """A capture match graph as `exp_seed_rung2` joins on it, without a file.

    ``members`` is one image list per cluster, in cluster order, which is how a
    match file stores its rows.  The feature index is synthetic and unique per
    row, because the join reads it as an identity and as nothing else.  The
    rank is the one a selection of these rows states: member count descending,
    the cluster id to break a tie."""
    obs_c, obs_i, obs_f = [], [], []
    for c, images in enumerate(members):
        for i in sorted(images):
            obs_c.append(c)
            obs_i.append(i)
            obs_f.append(100 * c + i)
    by_count = sorted(range(len(members)), key=lambda c: (-len(members[c]), c))
    rank = np.empty(len(members), np.int64)
    rank[by_count] = np.arange(len(members))
    return R2.match_graph(
        [f"f{i:02d}" for i in range(n_img)],
        obs_c,
        obs_i,
        obs_f,
        np.zeros((len(obs_c), 2)),
        rank,
    )


class _StripRecon:
    """The track arrays `strip_scaffold` reads, and the mask it hands back."""

    def __init__(self, images, features, points, n_points):
        self.track_image_indexes = np.asarray(images, np.int64)
        self.track_feature_indexes = np.asarray(features, np.int64)
        self.track_point_indexes = np.asarray(points, np.int64)
        self.point_count = n_points
        self.mask = None

    def filter_points_by_mask(self, mask):
        self.mask = np.asarray(mask, bool)
        return self


def run_salvage_suite():
    """Rung 2's SALVAGE frame trim: the cliff, the walk, and the routing.

    Workspace-free.  Every reading is synthetic and the only thing stubbed is
    the artifact I/O -- the naming, the loudness ordering, the cliff, the
    capping and the re-derivation of the member's own bars on the fresh
    readings are the pass's own code.

    1. The cliff criterion picks the obvious cliff, and finds none where the
       population decays smoothly.
    2. A member whose readings COLLAPSE once two catastrophic frames go stops
       at exactly those two, in one step.  A one-shot cut names seven.
    3. A member with genuinely spread defects walks one frame at a time into
       the cap and its refusal stands.
    4. THE RE-SEAT: a step hands its group to the resection primitive first, a
       stranger the held-out structure gives no support is dropped while an
       accepted frame is re-seated and kept, a re-seated frame named again is
       dropped rather than tried twice, ``SFMTOOL_RUNG2_RESEAT=0`` reproduces
       the drop-only walk record for record, and the collapse specimen still
       stops at its two catastrophic frames with the re-seat armed.
    5. The salvage truth table: a refusal stands outright where a
       pose-instability channel fired and did not fire alone, or where
       ``SFMTOOL_RUNG2_SALVAGE=0``; every other refusal is offered the salvage
       first.
    6. THE DENSIFICATION: the member's own sufficiency bar is the support of
       its least supported core frame, a target under it is densified and one
       at it is not, admission takes the prefix of the match file's own rank
       order that reaches sufficiency, a target whose ceiling cannot reach the
       bar is densified with everything obtainable anyway, the strip drops
       exactly the points built only from scaffold rows, and
       ``SFMTOOL_RUNG2_DENSIFY=0`` leaves the walk with no bar to densify
       against."""
    import json
    import os

    import exp_seed_rung2 as R2

    print("\nRung 2 salvage -- the iterative minimal frame trim")

    # -- 1: the cliff criterion --------------------------------------------
    k, ratio = R2.loudness_cliff([146.9, 130.2, 4.22, 3.05, 2.25, 1.60, 1.09])
    check(
        k == 2 and ratio > 25.0,
        "the cliff is the widest successive loudness ratio",
        f"cut {k}, ratio {ratio:.1f}x",
    )
    k_smooth, r_smooth = R2.loudness_cliff([2.12, 1.77, 1.52, 1.34, 1.20, 1.10, 1.02])
    check(
        k_smooth == 1 and r_smooth < 1.3,
        "a smoothly decaying population cuts one frame, the loudest",
        f"cut {k_smooth}, ratio {r_smooth:.3f}x",
    )
    check(
        R2.loudness_cliff([3.0]) == (1, None) and R2.loudness_cliff([]) == (1, None),
        "a population with no separation to find still cuts the loudest frame",
    )

    # -- 2: contamination collapses after the two catastrophic frames go ----
    catastrophic = {"f00": 202.0, "f01": 179.0}
    tail = dict(zip(SALVAGE_FRAMES[2:7], (5.8, 4.2, 3.1, 2.2, 1.5)))

    def collapse(keep):
        contaminated = any(n in keep for n in catastrophic)
        out = {}
        for n in keep:
            if n in catastrophic:
                out[n] = catastrophic[n]
            else:
                out[n] = tail[n] if (contaminated and n in tail) else 1.0
        return out

    named, _ = R2.defect_frames(
        {"evaluation": _warp_block(collapse(list(SALVAGE_FRAMES)))},
        _warp_gates(1.1),
        SALVAGE_MODEL,
        "other",
    )
    cut, iters, trim = _run_walk(R2, collapse, 1.1)
    check(
        len(named) == 7,
        "a one-shot cut on this specimen names seven of fourteen frames",
        f"{len(named)} named",
    )
    check(
        trim is not None and trim["ok"] and sorted(cut) == ["f00", "f01"],
        "the walk stops at the two catastrophic frames",
        f"cut {sorted(cut)}",
    )
    check(
        len(iters) == 1 and iters[0]["cliff_at"] == 2 and iters[0]["named"] == 7,
        "it takes one step, cutting two of the seven the readings named",
        f"{len(iters)} step(s), cliff at {iters[0]['cliff_at'] if iters else '-'}",
    )
    check(
        bool(iters) and iters[0]["core_ok"] and iters[0]["core_frames"] == 12,
        "the re-measurement shows the surviving twelve frames clean",
    )

    # -- 3: a genuinely spread member walks into the cap --------------------
    spread_raw = dict(
        zip(
            SALVAGE_FRAMES,
            (
                3.0,
                2.5,
                2.15,
                1.9,
                1.7,
                1.55,
                1.45,
                1.38,
                1.33,
                1.30,
                1.28,
                1.27,
                1.265,
                1.26,
            ),
        )
    )

    def spread(keep):
        return {n: spread_raw[n] for n in keep}

    cap = max(1, int(R2.MAX_TRIM_FRACTION * len(SALVAGE_FRAMES)))
    cut, iters, trim = _run_walk(R2, spread, 1.0)
    check(
        trim is not None and not trim["ok"] and len(cut) == cap,
        "a spread of defects walks the total cut into the cap and is refused",
        f"cut {len(cut)} of {len(SALVAGE_FRAMES)}, cap {cap}",
    )
    check(
        len(iters) == cap and all(r["cliff_at"] == 1 for r in iters),
        "with no cliff to find every step drops one frame",
        f"{len(iters)} steps",
    )
    check(
        all(len(r["dropped"]) == 1 for r in iters)
        and [r["dropped"][0] for r in iters] == list(SALVAGE_FRAMES[:cap]),
        "the steps take the frames in loudness order, loudest first",
    )

    # -- 4: the re-seat -----------------------------------------------------
    # One stranger and two frames that are only SEATED WRONG, with two quiet
    # neighbours the group contaminates: exactly the shape the walk has to tell
    # apart, and a shape no subtractive move can.
    def reseat_case(seated, still_bad=()):
        def reading(keep):
            loud = [
                n
                for n in ("f00", "f01", "f02")
                if n in keep and (n not in seated or n in still_bad)
            ]
            out = {}
            for n in keep:
                if n in loud:
                    out[n] = 200.0
                elif n in ("f03", "f04") and loud:
                    out[n] = 1.2
                else:
                    out[n] = 1.0
            return out

        return reading

    seated, calls = set(), []
    cut, iters, trim = _run_walk(
        R2,
        reseat_case(seated),
        1.1,
        resect=_reseat_stub({"f01", "f02"}, seated, calls),
    )
    check(
        trim is not None and trim["ok"] and cut == ["f00"],
        "the stranger the held-out structure cannot support is the only frame cut",
        f"cut {cut}",
    )
    check(
        trim is not None and trim.get("frames_reseated") == ["f01", "f02"],
        "the two frames the primitive accepted are re-seated and KEPT",
        f"re-seated {None if trim is None else trim.get('frames_reseated')}",
    )
    step = (iters or [{}])[0]
    rec = step.get("reseat") or {}
    check(
        step.get("named") == 5
        and step.get("cliff_at") == 3
        and rec.get("reseated") == ["f01", "f02"]
        and rec.get("dropped") == ["f00"]
        and len(rec.get("frames") or []) == 3,
        "the step records what the primitive said about every frame it named",
        f"{len(rec.get('frames') or [])} frames reported",
    )
    stranger = next((f for f in (rec.get("frames") or []) if f["name"] == "f00"), {})
    check(
        not stranger.get("accepted")
        and str(stranger.get("refusal") or "").startswith("no support"),
        "a no-support refusal is what names a frame a stranger",
        f"{stranger.get('refusal')}",
    )

    # Named again after a re-seat: dropped, never re-seated twice.
    seated, calls = set(), []
    cut, iters, trim = _run_walk(
        R2,
        reseat_case(seated, still_bad=("f01",)),
        1.1,
        resect=_reseat_stub({"f01", "f02"}, seated, calls),
    )
    check(
        trim is not None and trim["ok"] and cut == ["f00", "f01"] and len(calls) == 1,
        "a re-seated frame named again is dropped, not re-seated twice",
        f"cut {cut}, {len(calls)} resection(s)",
    )
    check(
        len(iters) == 2
        and (iters[1].get("reseat") or {}).get("already_tried") == ["f01"],
        "the second step records the frame as already tried",
    )
    check(
        trim is not None and trim.get("frames_reseated") == ["f02"],
        "a frame re-seated and then dropped is no longer a re-seated frame",
        f"re-seated {None if trim is None else trim.get('frames_reseated')}",
    )

    # THE KILL SWITCH, on the same specimen: the walk of a member whose release
    # ships no arrays and the walk with the re-seat switched off are the same
    # walk, record for record, and the primitive is never asked.
    plain_cut, plain_iters, _plain = _run_walk(R2, reseat_case(set()), 1.1)
    seated, calls = set(), []
    off_cut, off_iters, off_trim = _run_walk(
        R2,
        reseat_case(seated),
        1.1,
        resect=_reseat_stub({"f01", "f02"}, seated, calls),
        reseat="0",
    )
    check(
        off_cut == plain_cut == ["f00", "f01", "f02"]
        and json.dumps(off_iters) == json.dumps(plain_iters)
        and not calls
        and (off_trim or {}).get("frames_reseated") is None,
        "SFMTOOL_RUNG2_RESEAT=0 reproduces the drop-only walk record for record",
        f"cut {off_cut}, {len(calls)} resection(s)",
    )

    # The contamination specimen, with the re-seat armed and every target
    # refused: a group the structure cannot support is cut exactly as before.
    seated, calls = set(), []
    cut, iters, trim = _run_walk(
        R2, collapse, 1.1, resect=_reseat_stub(set(), seated, calls)
    )
    check(
        trim is not None and trim["ok"] and sorted(cut) == ["f00", "f01"],
        "the collapse specimen still stops at the two catastrophic frames",
        f"cut {sorted(cut)}, {len(calls)} resection(s)",
    )

    # -- 5: the salvage truth table -----------------------------------------
    def routing(channels, salvage="1"):
        rec, hyp = {}, {"idx": 0, "evaluation": {}}
        row = {
            "idx": 0,
            "model": SALVAGE_MODEL,
            "family": "other",
            "release_file": "member.sfmr",
        }
        evidence = [
            {
                "channel": c,
                "reading": "absolute",
                "value": 2.0,
                "gate": 1.0,
                "side": "above",
                "corroborating": False,
            }
            for c in channels
        ]
        saved_walk, saved_cull = R2.salvage_frame_walk, R2.cull_points
        saved_env = os.environ.get("SFMTOOL_RUNG2_SALVAGE")
        R2.salvage_frame_walk = lambda *a, **k: (None, [], [], {})
        R2.cull_points = lambda *a, **k: ([], {})
        os.environ["SFMTOOL_RUNG2_SALVAGE"] = salvage
        try:
            R2.refuse_or_salvage(
                rec, {"arrays": {}}, hyp, row, evidence, evidence, {}, 14, "why"
            )
        finally:
            R2.salvage_frame_walk, R2.cull_points = saved_walk, saved_cull
            if saved_env is None:
                os.environ.pop("SFMTOOL_RUNG2_SALVAGE", None)
            else:
                os.environ["SFMTOOL_RUNG2_SALVAGE"] = saved_env
        return rec["verdict"], "salvage tried" in (rec["verdict_reason"] or "")

    verdict, offered = routing(("settling_rot_worst", "loo_rot_worst"))
    check(
        verdict == "refuse" and not offered,
        "two pose-instability channels that did not fire alone refuse outright",
    )
    verdict, offered = routing(("settling_rot_worst", "stranger_res_med"))
    check(
        verdict == "refuse" and offered,
        "one pose reading among structure evidence is one reading, and is salvaged",
    )
    os.environ["SFMTOOL_RUNG2_POSE_QUORUM"] = "1"
    try:
        verdict, offered = routing(("settling_rot_worst", "stranger_res_med"))
    finally:
        os.environ.pop("SFMTOOL_RUNG2_POSE_QUORUM", None)
    check(
        verdict == "refuse" and not offered,
        "SFMTOOL_RUNG2_POSE_QUORUM=1 restores the single-channel short-circuit",
    )
    verdict, offered = routing(("settling_rot_worst",))
    check(
        verdict == "refuse" and offered,
        "one pose-instability channel alone is one reading, and is salvaged first",
    )
    verdict, offered = routing(("surface_res_spread", "stranger_res_med"))
    check(
        verdict == "refuse" and offered,
        "structure evidence is offered the salvage however many channels fired",
    )
    verdict, offered = routing(("stranger_res_med",), salvage="0")
    check(
        verdict == "refuse" and not offered,
        "SFMTOOL_RUNG2_SALVAGE=0 restores the straight refusal",
    )

    # -- 6: the densification a re-seat resects against ---------------------
    # THE BAR.  Four posed frames, five clusters all of them see and three only
    # the first three do: the fourth frame stands on five and the rest on eight,
    # so the member's own bar is five.  A frame the member never posed is not
    # part of the core it reads that off.
    bar_graph = _densify_graph(
        R2, [[0, 1, 2, 3]] * 5 + [[0, 1, 2]] * 3 + [[0, 4]] * 9, 5
    )
    bar_ctx = {
        "matches_path": "capture.matches",
        "arrays": {
            0: {
                "idx": 0,
                "names": [f"f{i:02d}" for i in range(5)],
                "posed": np.array([True, True, True, True, False]),
            }
        },
    }
    saved_graph = R2.capture_match_graph
    saved_env = os.environ.get("SFMTOOL_RUNG2_DENSIFY")
    R2.capture_match_graph = lambda _path: bar_graph
    try:
        bar = R2.support_bar(bar_ctx, {"idx": 0})
        support = R2.graph_support(bar_graph, range(4), range(4))
        os.environ["SFMTOOL_RUNG2_DENSIFY"] = "0"
        bar_off = R2.support_bar(bar_ctx, {"idx": 0})
    finally:
        R2.capture_match_graph = saved_graph
        if saved_env is None:
            os.environ.pop("SFMTOOL_RUNG2_DENSIFY", None)
        else:
            os.environ["SFMTOOL_RUNG2_DENSIFY"] = saved_env
    check(
        bar == 5 and sorted(support.values()) == [5, 8, 8, 8],
        "the bar is the support of the member's LEAST supported core frame",
        f"bar {bar}, core support {sorted(support.values())}",
    )
    check(
        bar_off is None,
        "SFMTOOL_RUNG2_DENSIFY=0 leaves the walk no bar, so nothing densifies",
        f"bar {bar_off}",
    )

    # THE PLAN.  Eight clusters the member triangulated over a four-frame core,
    # six more the core sees three times and four it sees twice, none of which
    # the member holds a point for.  f04 stands on two of its own, f05 on all
    # eight, and f06 on nothing at all.
    graph = _densify_graph(
        R2,
        [[0, 1, 2, 3, 4, 5]] * 2
        + [[0, 1, 2, 3, 5]] * 6
        + [[0, 1, 2, 4, 5]] * 3
        + [[0, 1, 2, 4]] * 3
        + [[0, 1, 4, 6]] * 2
        + [[0, 1, 4]] * 2,
        7,
    )
    held = np.arange(8)
    aim = [("f04", 4), ("f05", 5), ("f06", 6)]
    plan, under, order = R2.densify_targets(graph, [0, 1, 2, 3], aim, held, held, 8)
    check(
        under == ["f04", "f06"]
        and plan["f04"]["support_before"] == 2
        and plan["f05"]["support_before"] == 8,
        "a target under the bar is densified and one already at it is not",
        f"under {under}, f04 {plan['f04']['support_before']}, "
        f"f05 {plan['f05']['support_before']}",
    )
    check(
        plan["f04"]["ceiling"] == 12 and plan["f06"]["ceiling"] == 2,
        "the ceiling is where a target's own candidates could carry it",
        f"f04 {plan['f04']['ceiling']}, f06 {plan['f06']['ceiling']}",
    )
    solo, solo_under, solo_order = R2.densify_targets(
        graph, [0, 1, 2, 3], aim[:2], held, held, 8
    )
    admitted = R2.admit_scaffold(
        solo_order, solo, solo_under, 8, {int(c) for c in solo_order}
    )
    check(
        len(admitted) == 6 and len(solo_order) == 10,
        "admission stops at sufficiency, with the rest of the order untouched",
        f"{len(admitted)} of {len(solo_order)} candidates admitted",
    )
    check(
        [int(c) for c in solo_order[:6]] == admitted,
        "what it admits is the PREFIX of the match file's own admission rank",
        f"admitted {admitted}",
    )
    usable = {int(c) for c in order}
    admitted = R2.admit_scaffold(order, plan, under, 8, usable)
    starved = [int(c) for c in plan["f06"]["candidates"]]
    check(
        plan["f06"]["ceiling"] < 8
        and "f06" in under
        and all(c in admitted for c in starved),
        "a target whose ceiling cannot reach the bar is densified with "
        "everything obtainable anyway",
        f"ceiling {plan['f06']['ceiling']}, candidates {starved} all admitted",
    )
    check(
        R2.admit_scaffold(order, plan, ["f06"], 8, usable) == starved,
        "and its admission ends where it runs out, not where it is satisfied",
    )
    thin = R2.admit_scaffold(order, plan, under, 8, usable - {int(order[0])})
    check(
        int(order[0]) not in thin and len(thin) == len(admitted) - 1,
        "a candidate that did not triangulate finitely is passed over in place",
        f"{len(thin)} admitted without cluster {int(order[0])}",
    )

    # THE STRIP.  A point every observation of which is a scaffold row goes; a
    # member point that shares one keypoint with a scaffold cluster stays.
    recon = _StripRecon([0, 1, 2, 3, 0, 2], [5, 5, 7, 7, 9, 7], [0, 0, 1, 1, 2, 2], 3)
    check(
        list(R2.strip_scaffold(recon, R2._obs_keys([2, 3], [7, 7])).mask)
        == [True, False, True],
        "the strip drops exactly the points built only from scaffold rows",
        f"mask {list(recon.mask)}",
    )
    recon = _StripRecon([0, 1], [5, 5], [0, 0], 1)
    check(
        R2.strip_scaffold(recon, []).mask is None,
        "a resection that densified nothing has nothing stripped out of it",
    )


def main():
    print("Fisheye seed Phase-1 primitive gate")
    check_model_equivalence()
    check_zero_knot_identity()
    for module, name in ((F, "exp_fast_seed"), (B, "seed_camera")):
        check(
            module.camera_context()["model"] == "SFMTOOL_PINHOLE"
            and len(module.camera_context()["bspline"]) == 0,
            f"{name}: the resting context is SFMTOOL_PINHOLE at zero knots",
        )
    try:
        # Equidistant: rig inside a point shell, observations to 105 deg.
        run_suite(
            "primitives — equidistant fisheye",
            "SFMTOOL_FISHEYE",
            F_EQUI,
            shell=6.0,
            rig=1.2,
            theta_max=105.0,
            min_behind=60,
        )
        # Pinhole control: the same generator on a narrow-FOV scene, with
        # four times the points so one image sees enough of them to resect.
        run_suite(
            "primitives — pinhole control",
            "SFMTOOL_PINHOLE",
            F_PIN,
            shell=6.0,
            rig=0.6,
            theta_max=25.0,
            min_behind=0,
            n_pt=640,
        )
    finally:
        F.set_camera_context("SFMTOOL_PINHOLE", None)

    try:
        run_ray_suite()
    finally:
        F.set_camera_context("SFMTOOL_PINHOLE", None)

    try:
        run_release_suite()
    finally:
        F.set_camera_context("SFMTOOL_PINHOLE", None)

    try:
        run_embed_suite()
    finally:
        B.set_camera_context("SFMTOOL_PINHOLE", None)

    try:
        run_finalization_suite()
    finally:
        B.set_camera_context("SFMTOOL_PINHOLE", None)

    try:
        run_phase6_suite()
    finally:
        B.set_camera_context("SFMTOOL_PINHOLE", None)

    try:
        run_bspline_context_suite()
    finally:
        B.set_camera_context("SFMTOOL_PINHOLE", None)

    run_salvage_suite()

    print()
    if _FAILURES:
        print(f"FAILED: {len(_FAILURES)} check(s): {'; '.join(_FAILURES)}")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
