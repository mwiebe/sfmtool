# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""Camera context, triangulation and `.sfmr` writers of the seed pipeline.

Holds the per-run camera context -- image size, radial chart, focal, spline
coefficients -- that every camera the seed builds is made from, `triangulate`,
the one triangulation both scripts call, `quaternions_wxyz`, which converts the
poses `triangulate` and the growth loops hold to the quaternions the core
bindings take, the densification that triangulates every cluster at final
poses, and the release-grade writers that put the result on disk.

The camera context here is the seed's ONLY one: `scripts/exp_fast_seed.py`
re-exports `set_camera_context`, `camera_context`, `make_cam`,
`fisheye_stage1` and `triangulate` from this module, installs the context
through them and drives these writers;
`scripts/check_fisheye_seed_primitives.py` exercises the same primitives
against a synthetic capture.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from sfmtool.geometry import (
    CameraIntrinsics,
    bundle_adjust_in_passes,
    triangulate_unplaced_points,
)

# The workspace the writers resolve image names and `.sift` paths against.
# This is the STANDALONE default only: a run installs its own workspace here
# (``exp_fast_seed.bootstrap_module`` assigns it before anything reaches the
# writers), so the argv reading is what a direct import of this module gets and
# never what the seed pipeline uses.
WS = Path(sys.argv[1] if len(sys.argv) > 1 else "e_seoul_ws")
F_GRID = [0.55, 0.7, 0.9, 1.2, 1.6]  # focal candidates, in units of max(w, h)
TRIM_PX = 4.0  # the reprojection bound the dense structure keeps a row under

#: One plain solve over every observation, as settings of the adjustment in
#: passes: one pass with no guard, no stuck class, no mismatch test, no track
#: test and no consensus start, which is the plain solve at the noise level of
#: the start (specs/core/geometry/bundle-adjustment.md, "The passes").  Nothing
#: is set aside and no image is resected.  It is for a state whose cameras may
#: still be misplaced, where the observations the passes would set aside are
#: the ones that show the error; the passes are for a state near its answer.
#: Passed as ``passes=`` to the adjustment step and as keywords to
#: ``bundle_adjust_in_passes``.
PLAIN_SOLVE = {
    "max_passes": 1,
    "guard_sigmas": float("inf"),
    "classes": {"stuck_fraction": 0.0},
    "mismatch": {"set_aside_sigmas": float("inf")},
    "tracks": {"min_track": 0},
    "consensus_start": False,
}

#: The solves of the adjustment in passes with no decision between them: no
#: stuck class, no mismatch test, no track test and no consensus start.  No
#: observation or point is set aside between solves and no image is resected,
#: so every solve is given the same observations and the residual of every one
#: of them is read at the last solve.  Each pass still measures the noise level
#: of its own state and solves at the passes' loss scale and guard, both in
#: that noise level, and the guard leaves out of a solve, for that solve only,
#: an observation 20 noise levels or more from where the solve starts.  It is
#: for an adjustment whose result is scored by a count over its observations
#: and compared with another adjustment's: the decisions read their bounds in
#: the noise level of the state they are made on, so two states that fit
#: differently set aside different observations, and each is then counted
#: over its own survivors.  It is also for a state with gross mismatches whose
#: disagreeing observations must stay in the solve, the adjustment after a rung
#: of the widen, a pool set's probe and the joint adjustment of a pooled set:
#: the plain solve's wide loss scale lets the mismatches hold such a state
#: where it started, and the narrowing loss scale and the guard do not.
#: Passed as ``passes=`` to the adjustment step.
SOLVES_WITHOUT_DECISIONS = {
    "classes": {"stuck_fraction": 0.0},
    "mismatch": {"set_aside_sigmas": float("inf")},
    "tracks": {"min_track": 0},
    "consensus_start": False,
}


# The whole seed pipeline works in the CANONICAL camera frame (-Z forward, +Y
# up): poses are canonical world->camera, 3D points are world points,
# observations are FULL (un-centered) pixel coordinates, and every projection
# goes through the native `CameraIntrinsics` batch functions.  The world frame
# is the COLMAP-world gauge inherited from the affine factorization
# (irrelevant to the reprojection residuals and absorbed by the eval's
# similarity alignment); only the writer rotates it by W to reach the .sfmr
# canonical world.
# (w, h) of the shared camera, part of the context below and installed by the
# caller from the uniform image dims (``exp_fast_seed.capture_context`` does it
# once per run); ``seed_snapshot`` falls back to the dims of the data it is
# handed, so a standalone write still has a size to build a camera from.
_CAM_WH = None


# ── The seed camera context (scripts/notes-fisheye-seed.md, Phase 1) ─────────
#
# THE per-run camera context — image size, model, focal and radial spline —
# behind every camera the seed builds, on both sides of the seed:
# ``exp_fast_seed`` re-exports these same functions, so its stage-1 solve and
# this module's writers read one state.
#
# THE MODEL IS ALWAYS A SPLINE MODEL, from the first camera of the run:
# SFMTOOL_PINHOLE by default, SFMTOOL_FISHEYE once stage 1 confirms an
# equidistant verdict.  It starts at ZERO KNOTS, and a zero-knot spline is its
# chart's base map bit for bit — projection, inverse and pixel Jacobian alike —
# so the seed's arithmetic is exactly what it was under SIMPLE_PINHOLE and
# SIMPLE_FISHEYE.  What it buys is that a lens is no longer a MODEL the run
# has to be promoted onto part-way through: the lens rungs grow coefficients on
# the model the capture has carried all along, and every artifact records the
# camera it was actually solved under.
#
# The CHART is installed by the caller, never inferred here: the confirmed
# equidistant verdict lives in stage 1, which calls ``set_camera_context``
# before anything reaches the writers.  A standalone run therefore stays on the
# perspective chart unless the caller says otherwise, and only the primitives
# that build their camera through ``make_cam`` follow the chart — the
# photometric embed's patch geometry is Phase 4.
_CAM_CONTEXT = {
    "model": "SFMTOOL_PINHOLE",
    "focal": None,
    # The radial-spline coefficients.  EMPTY is the resting state, and it is a
    # real state rather than a missing one: zero knots is the chart's own map.
    "bspline": (),
    # The end of the spline's domain, in the chart's own radial coordinate.
    # ``None`` until a lens rung fits one, whereupon ``make_cam`` stamps the
    # field the image corners subtend (see ``_corner_domain``).
    "d_max": None,
}

#: The two models the context is ever on.
CONTEXT_MODELS = ("SFMTOOL_PINHOLE", "SFMTOOL_FISHEYE")


def set_camera_context(model, focal=None, bspline=None, d_max=None):
    """Install the per-run camera context (see the block comment above).

    ``model`` is one of :data:`CONTEXT_MODELS` and nothing else: the caller
    always knows which chart it means, and a base-model name reaching here would
    silently be a different camera from the one the run solved with.  Old
    artifacts read off disk are normalized where they are read
    (``seed_relax.lens.promote``), not here.

    ``bspline`` / ``d_max`` are the radial-spline coefficients and the END OF
    THEIR DOMAIN.  The domain end is measured in the chart's own radial
    coordinate — incidence angle on the fisheye chart, normalized image-plane
    radius ``rho = tan(theta)`` on the perspective one — and the lens rungs pass
    whichever their own chart measures.  Both default to the resting state: no
    coefficients, and no fitted domain."""
    if model not in CONTEXT_MODELS:
        raise ValueError(
            f"camera context model must be one of {CONTEXT_MODELS}, got {model!r}"
        )
    _CAM_CONTEXT["model"] = model
    _CAM_CONTEXT["focal"] = None if focal is None else float(focal)
    _CAM_CONTEXT["bspline"] = (
        () if bspline is None else np.ascontiguousarray(bspline, dtype=np.float64)
    )
    _CAM_CONTEXT["d_max"] = None if d_max is None else float(d_max)


def camera_context():
    """The active context as a plain dict (a copy)."""
    return dict(_CAM_CONTEXT)


# ── The radial-spline models, keyed off the chart ───────────────────────────
#
# SFMTOOL_FISHEYE and SFMTOOL_PINHOLE are ONE model on two charts: a monotone
# cubic B-spline over the chart's own radial coordinate ``d``, added to ``d``
# before the focal scales it to pixels
# (specs/formats/sfmtool-camera-models.md).  ``d`` is the incidence angle
# ``theta`` on the fisheye chart and the normalized image-plane radius
# ``rho = tan(theta)`` on the perspective one, and that is the ONLY difference:
# same parameter head, same coefficients, same gauge, same monotonicity
# invariant.  Everything this module does with a camera is therefore written in
# ``d``, and the chart is what picks which coordinate that is.
#
# The tables themselves live in ``seed_relax.lens`` — which chart a model name
# is on, and which spline model and domain-end parameter each chart carries —
# because that module is the one that has to classify ARBITRARY stored cameras,
# including the base models the seed no longer builds.  Reading them from there
# keeps the seed's statement of them single.


def spline_model(model=None):
    """``(spline model, domain-end parameter, fisheye chart?)`` for ``model`` —
    the installed context's model when omitted.

    Takes any camera model name, not just a context one: the writer's field
    tests ask it about the camera in their hands."""
    from seed_relax.lens import SPLINE_MODEL, family_of

    m = _CAM_CONTEXT["model"] if model is None else model
    chart = family_of(m)
    return (*SPLINE_MODEL[chart], chart == "fisheye")


def _theta_of_d(d, fisheye_chart=None):
    """The incidence angle at radial coordinate ``d``: ``d`` itself on the
    fisheye chart, ``arctan(d)`` on the perspective one."""
    if fisheye_chart is None:
        fisheye_chart = spline_model()[2]
    return d if fisheye_chart else np.arctan(d)


def fisheye_stage1():
    """Whether a FISHEYE-CHART camera context is installed — the single test
    ``exp_fast_seed`` gates its own fisheye-native path on.  The fisheye chart
    only ever arrives through ``set_camera_context``, which stage 1 calls on a
    CONFIRMED both-cells verdict, so no capture the arbitration did not confirm
    as fisheye can reach any fisheye branch.

    A question about the CHART, not about the lens: what the branches gated here
    ask is whether the map images past 90 degrees, which is settled by the
    chart alone and unmoved by how many knots the run has grown."""
    return spline_model()[2]


def _corner_domain(f):
    """The spline domain end to stamp when no lens rung has fitted one: the
    chart coordinate the image CORNERS sit at, ``r_corner / f``.

    The model requires a positive finite domain end at every knot count, and at
    zero knots there is no basis over it, so the number has to be well-defined
    rather than meaningful.  The corner field is the widest thing the sensor can
    carry, so the placeholder never ends inside the field the first fit will
    want; a fit restamps it from the observations
    (``seed_relax.lens.observed_field``)."""
    w, h = _CAM_WH
    return float(np.hypot(w / 2.0, h / 2.0)) / float(f)


def make_cam(f=None, coeffs=None, d_max=None):
    """The context camera at focal ``f`` (the context focal when omitted).

    Always the context's radial-spline model with the principal point at the
    image centre — SFMTOOL_PINHOLE, or SFMTOOL_FISHEYE under a fisheye context —
    carrying the context's coefficients over the context's domain.  At the
    resting state (no coefficients) that is a ZERO-KNOT spline, which is the
    chart's base map bit for bit, so nothing about the geometry depends on
    whether a lens rung has run.

    ``coeffs`` / ``d_max`` override the context's own for one camera, which is
    what a caller holding a hypothesis's lens wants (see
    :func:`make_cam_bspline`).  Where neither the argument nor the context names
    a domain end, the corner field is stamped (see :func:`_corner_domain`).

    The images share one size, so one camera serves every projection;
    ``ray_to_pixel_batch`` / ``pixel_to_ray_batch`` map canonical camera-space
    points <-> full pixels."""
    w, h = _CAM_WH
    if f is None:
        f = _CAM_CONTEXT["focal"]
    f = float(f)
    model, d_key, _ = spline_model()
    cc = np.asarray(
        _CAM_CONTEXT["bspline"] if coeffs is None else coeffs, dtype=np.float64
    )
    if d_max is None:
        d_max = _CAM_CONTEXT["d_max"]
    if d_max is None:
        d_max = _corner_domain(f)
    params = {
        "focal_length": f,
        "principal_point_x": w / 2.0,
        "principal_point_y": h / 2.0,
        d_key: float(d_max),
        "bspline_coeff_count": float(len(cc)),
    }
    for i, c in enumerate(cc):
        params[f"bspline_c{i}"] = float(c)
    return CameraIntrinsics.from_dict(
        {
            "model": model,
            "width": int(w),
            "height": int(h),
            "parameters": params,
        }
    )


def make_cam_bspline(f, coeffs, d_max):
    """The context camera at ``(f, coeffs)`` on the spline domain ``[0, d_max]``
    — :func:`make_cam` with a lens the CALLER holds rather than the installed
    one, with ``d_max`` in whichever radial coordinate the context's chart
    measures.

    An all-zero ``coeffs`` is the chart's base map — bit for bit, projection,
    inverse and pixel Jacobian alike (the model's zero-spline identity) — so the
    coefficients are the dimensionless radial correction the base map cannot
    express, with ``f`` staying the central scale under the model's
    center-anchored gauge."""
    return make_cam(f, coeffs=coeffs, d_max=d_max)


def focal_and_spline(camera):
    """``(focal, bspline_coefficients)`` of a camera: what the seed reads off
    the camera an adjustment solved.  The coefficients are an empty array for
    a model with no spline."""
    params = camera.parameters
    n_coeffs = int(params.get("bspline_coeff_count", 0.0))
    return float(params["focal_length"]), np.array(
        [params[f"bspline_c{i}"] for i in range(n_coeffs)], dtype=np.float64
    )


def bundle_adjust_one_camera(
    camera,
    quaternions_wxyz,
    translations,
    points,
    uv,
    obs_image,
    obs_point,
    *,
    plain,
    free_points_cross=False,
    **kwargs,
):
    """The native bundle adjustment with every image taken through ``camera``.

    The seed adjusts under one camera.  The binding
    (``sfmtool.geometry.bundle_adjust_in_passes``) takes a camera list and the
    index of each image's camera, and returns the solved cameras; this passes
    the one camera for every image and returns the dict of the last solve
    (poses, points, ``residual_norms`` for every observation, ``cameras``)
    with three entries added: the solved camera's ``focal`` and
    ``bspline_coefficients`` (empty for a model with no spline), which is what
    the seed reads off an adjustment, and ``passes``, the binding's whole
    result.

    ``plain`` chooses the adjustment, and has no default so that every caller
    says which it is: ``True`` is one plain solve over every observation with
    nothing set aside (``PLAIN_SOLVE``), ``False`` the passes at their
    defaults.  A point or an observation the passes set aside stays in the
    arrays, with its residual norm at the adjusted state.

    Where the start has no residual to measure a noise level over, no solve
    runs: the state comes back as it went in and every residual norm is
    ``+inf``.

    ``free_points_cross`` is off by default here, where the binding's own
    default is on: the seed hands its at-infinity marks in as the
    representation each point keeps for the whole solve (a direction stays a
    direction, a position a position).  A caller that turns it on reads the
    representation each point ended with from ``point_at_infinity``.  Every
    other keyword passes through unchanged."""
    n_img = np.asarray(quaternions_wxyz).shape[0]
    result = bundle_adjust_in_passes(
        [camera],
        np.zeros(n_img, dtype=np.uint32),
        quaternions_wxyz,
        translations,
        points,
        uv,
        obs_image,
        obs_point,
        free_points_cross=free_points_cross,
        **(PLAIN_SOLVE if plain else {}),
        **kwargs,
    )
    out = result["solve"]
    if out is None:
        at_infinity = kwargs.get("point_at_infinity")
        out = {
            "cameras": [camera],
            "quaternions_wxyz": np.array(quaternions_wxyz, dtype=np.float64),
            "translations": np.array(translations, dtype=np.float64),
            "points": np.array(points, dtype=np.float64),
            "point_at_infinity": (
                np.zeros(len(points), dtype=bool)
                if at_infinity is None
                else np.array(at_infinity, dtype=bool)
            ),
            "residual_norms": np.full(len(obs_image), np.inf),
        }
    out["passes"] = result
    out["focal"], out["bspline_coefficients"] = focal_and_spline(out["cameras"][0])
    return out


# ── Perspective conversion + triangulation ───────────────────────────────────


def dense_structure(all_c, all_i, all_u, f, rvec, tvec, pts, posed, quiet=False):
    """The fine structure pass the coarse growth defers.

    Growth and the BAs run on the capped cluster subset (the scaling lever), so
    the structure they leave behind covers only that subset — a frame whose
    covisibility lives entirely in capped-out clusters ends up posed but with
    zero observations (a pose-only skeleton). The poses are final here, so
    triangulate EVERY cluster at those poses and keep each posed-frame inlier.
    Returns ``(pts, keep, res)`` over the full observation array; a one-line
    reprojection-inlier summary is printed as the only structure-quality signal
    (the pose-only save had none). A low inlier fraction means the poses/focal
    do not yield consistent multi-view structure even where the poses
    similarity-align to a reference."""
    pts = triangulate(all_c, all_i, all_u, rvec, tvec, posed, len(pts), f, fill=pts)
    ok = posed[all_i] & ~np.isnan(pts[:, 0])[all_c]
    res = np.full(len(all_c), np.inf)
    if ok.any():
        # (empty-input guard: ray_to_pixel_batch returns shape (0, 0) for an
        # empty batch, which does not broadcast against all_u[ok]'s (0, 2))
        xc = (
            Rotation.from_rotvec(rvec[all_i[ok]]).apply(pts[all_c[ok]])
            + tvec[all_i[ok]]
        )
        proj = make_cam(f).ray_to_pixel_batch(np.ascontiguousarray(xc))
        res[ok] = np.linalg.norm(proj - all_u[ok], axis=1)
    keep = res < TRIM_PX
    if not quiet:
        r = res[ok & np.isfinite(res)]
        if len(r):
            print(
                f"structure: {int(ok.sum())} dense obs triangulated; reproj "
                f"<2px {100 * (r < 2).mean():.1f}% <4px {100 * (r < 4).mean():.1f}% "
                f"<10px {100 * (r < 10).mean():.1f}% (median kept "
                f"{np.median(res[keep]):.2f} px)"
            )
        else:
            print("structure: 0 dense obs triangulated")
    return pts, keep, res


def seed_snapshot(
    tag,
    data,
    f,
    rvec,
    tvec,
    pts,
    posed,
    path,
    extra_tool_options=None,
):
    """Write one seed state as a dense, Explorer-loadable release-grade .sfmr.

    ``rvec``/``tvec``/``posed`` are indexed by ``data``'s image index and
    ``pts`` by its cluster index — a caller holding a thinned working set maps
    back to that frame first.  The structure is completed exactly as the final
    save does it (``dense_structure`` at the given poses, then ``save_sfmr``),
    so the file shows the state as the pipeline holds it.  Debug instrumentation
    must never kill the run it instruments, so every failure is caught and
    reported as a one-line warning.

    ``path`` is the destination; ``tag`` names the state in the one-line
    messages.  The file holds poses and points only.
    """
    try:
        global _CAM_WH
        if _CAM_WH is None:
            _CAM_WH = tuple(data["dims"][0])
        all_c, all_i, all_u = data["obs_c"], data["obs_i"], data["obs_uv"]
        pts_dense, keep, res = dense_structure(
            all_c,
            all_i,
            all_u,
            f,
            rvec,
            tvec,
            np.array(pts, dtype=np.float64, copy=True),
            posed,
            quiet=True,
        )
        # `save_sfmr` keeps points with >= 2 surviving observations; when none
        # does (typically a state with 0-1 posed frames) there is no
        # reconstruction to write, and the writer's empty arrays raise instead
        # of saying so.  The missing file IS the signal.
        n_alive = int((np.bincount(all_c[keep], minlength=len(pts_dense)) >= 2).sum())
        if n_alive == 0:
            print(
                f"  [seed-snapshot {tag}: {int(np.asarray(posed).sum())} posed, "
                f"{int(keep.sum())} obs, no multi-view points; skipped]"
            )
            return None
        save_sfmr(
            data,
            f,
            rvec,
            tvec,
            pts_dense,
            keep,
            res,
            path,
            tool_options=extra_tool_options,
            quiet=True,
        )
        print(
            f"  [seed-snapshot {path.name}: {int(np.asarray(posed).sum())} posed, "
            f"{len(np.unique(all_c[keep]))} pts, {int(keep.sum())} obs, f={f:.1f}]"
        )
        return path
    except Exception as exc:
        print(f"  [seed-snapshot {tag} FAILED: {type(exc).__name__}: {exc}]")
        return None


def quaternions_wxyz(rot):
    """World-to-camera rotations as WXYZ quaternions, which is how the core
    bindings take a pose.

    ``rot`` is one rotation vector ``(3,)``, ``(n, 3)`` rotation vectors or
    ``(n, 3, 3)`` matrices; the result is ``(4,)`` for one rotation vector and
    ``(n, 4)`` otherwise.  A row's quaternion does not depend on the other rows
    it is converted with, so a pose converted alone and the same pose converted
    in a batch give the same bits."""
    rot = np.asarray(rot, dtype=np.float64)
    rot = Rotation.from_matrix(rot) if rot.ndim == 3 else Rotation.from_rotvec(rot)
    return np.ascontiguousarray(rot.as_quat()[..., [3, 0, 1, 2]])


def triangulate(obs_c, obs_i, u, rot, tvec, posed, n_cl, f, cam=None, fill=None):
    """Ray-midpoint triangulation of clusters from their posed observations.

    The one triangulation the seed scripts share.  A cluster with two or more
    observations in posed images gets the least-squares point of their rays,
    and any other cluster is NaN.  No cheirality, angle or reprojection test is
    applied.  Without ``fill`` it is
    ``sfmtool.reconstruction.triangulate_points`` in its observation form with
    every rule off, which is the batch triangulation solve of every cluster.

    ``rot``/``tvec`` are canonical world->camera poses indexed by image, the
    rotations as ``(n_img, 3)`` rotation vectors or ``(n_img, 3, 3)`` matrices,
    and ``posed`` is the image mask; rows of images outside it are not read.

    ``cam`` overrides the context camera at ``f``, for geometry solved under a
    lens the context does not carry: a structure triangulated through a
    different map than the one that placed the poses is not the same structure,
    and the writer that reprojects it will cull most of it.

    ``fill`` is an existing ``(n_cl, 3)`` point array.  When given, only the
    clusters whose row is unplaced are solved, by core's
    ``sfmtool.geometry.triangulate_unplaced_points``
    (specs/core/geometry/growth-steps.md), and the step's
    array is returned: the existing points with the solved rows filled in.
    ``fill`` itself is not written.  That step reads a row as unplaced when its
    first coordinate is not finite, and requires ``obs_c`` to be nondecreasing,
    which every observation set the seed holds is: the loader numbers the
    clusters in member order and a working set is a masked subset of it.
    Without ``fill`` a new array of every cluster is returned."""
    posed = np.asarray(posed, dtype=bool)
    # An unposed image's pose row is not a pose, so it is replaced by the
    # identity: the bindings check every quaternion they read.
    quats = np.zeros((len(posed), 4))
    quats[:, 0] = 1.0
    if posed.any():
        quats[posed] = quaternions_wxyz(np.asarray(rot)[posed])
    camera = make_cam(f) if cam is None else cam
    translations = np.ascontiguousarray(tvec, dtype=np.float64)
    if fill is not None:
        return triangulate_unplaced_points(
            camera,
            np.ascontiguousarray(obs_c, dtype=np.uint32),
            np.ascontiguousarray(obs_i, dtype=np.uint32),
            np.ascontiguousarray(u, dtype=np.float64),
            quats,
            translations,
            posed,
            fill,
        )["points"]
    from sfmtool.reconstruction import triangulate_points

    sel = posed[obs_i]
    out = triangulate_points(
        uv=np.ascontiguousarray(u[sel], dtype=np.float64),
        obs_image=np.ascontiguousarray(obs_i[sel], dtype=np.uint32),
        obs_point=np.ascontiguousarray(obs_c[sel], dtype=np.uint32),
        camera=camera,
        quaternions_wxyz=quats,
        translations=translations,
        n_points=int(n_cl),
    )
    return np.ascontiguousarray(np.asarray(out["xyzw"])[:, :3])


# ── Save as .sfmr ────────────────────────────────────────────────────────────


def save_sfmr(
    data,
    f,
    rvec,
    tvec,
    pts,
    keep,
    res,
    out_path,
    return_alive=False,
    tool_options=None,
    quiet=False,
    operation="cluster_bootstrap",
):
    """Write the seed solve as a release-grade reconstruction: poses and
    points, with no patch frames and no normals.

    The seed's observations are the cluster patches' *refined*
    positions, not the SIFT detections, so they are carried inline as
    ``keypoints_xy``: a release-grade file is read on its own, often against
    a workspace whose `.sift` files were never written.

    ``tool_options`` merges extra entries into the file's metadata (a release
    declares which hypothesis it holds); ``operation`` names the stage that
    produced the artifact, which a reader takes the file's provenance from, and
    stays ``cluster_bootstrap`` unless the caller is a different stage;
    ``quiet`` suppresses the summary
    line so an instrumented run stays readable.
    """
    from sfmtool import load_workspace_config
    from sfmtool.colmap.convention import world_rotate_w
    from sfmtool.colmap.io import build_metadata, finite_positions_xyzw
    from sfmtool.fileio import SiftFile
    from sfmtool.reconstruction import SfmrReconstruction
    from sfmtool.workspace import find_workspace_for_path

    out_path = Path(out_path).resolve()
    names, dims = data["names"], data["dims"]
    obs_c, obs_i, obs_f = data["obs_c"], data["obs_i"], data["obs_f"]
    w, h = dims[0]

    # Surviving points, renumbered densely; observations grouped by point.
    alive = np.nonzero(np.bincount(obs_c[keep], minlength=len(pts)) >= 2)[0]
    remap = {int(c): k for k, c in enumerate(alive)}
    order = np.argsort(obs_c[keep], kind="stable")
    ko = np.nonzero(keep)[0][order]
    ko = ko[np.isin(obs_c[ko], alive)]

    track_img = obs_i[ko]
    track_feat = obs_f[ko]
    keypoints_xy = data["obs_uv"][ko].astype(np.float32)
    point_idx = np.array([remap[int(c)] for c in obs_c[ko]])
    obs_counts = np.bincount(point_idx, minlength=len(alive))

    # Write only the posed cameras. Every kept observation belongs to a posed
    # frame, so the images that carry one are exactly the posed set; the rest
    # hold the shared default seed pose (identical camera centers), which both
    # misrepresents the reconstruction (phantom cameras at the origin) and, when
    # many frames are unposed (e.g. an early growth stage), overflows the
    # viewer's k-d tree spatial index. Compact the per-image arrays and remap
    # the observation image indexes; everything downstream then works in the
    # posed-only image space.
    posed_img = np.unique(track_img)
    if len(posed_img) < len(names):
        img_remap = np.full(len(names), -1, np.int64)
        img_remap[posed_img] = np.arange(len(posed_img))
        names = [names[j] for j in posed_img]
        rvec = rvec[posed_img]
        tvec = tvec[posed_img]
        track_img = img_remap[track_img].astype(track_img.dtype)

    positions = pts[alive]
    per_point_err = np.zeros(len(alive), dtype=np.float32)
    np.add.at(per_point_err, point_idx, res[ko].astype(np.float32))
    per_point_err /= np.maximum(obs_counts, 1)

    # The internal poses are already canonical camera frame, in the COLMAP-world
    # gauge; only the world rotation W remains to reach the .sfmr canonical
    # world.  W rotates the point positions and, applied to each rotation row,
    # right-multiplies the world->camera rotations (R_int·Wᵀ); the camera-frame
    # translation is unchanged.
    rot_int = Rotation.from_rotvec(rvec).as_matrix()
    q_can = quaternions_wxyz(world_rotate_w(rot_int.reshape(-1, 3)).reshape(-1, 3, 3))
    t_can = tvec
    p_can = world_rotate_w(positions)
    # The seed triangulates finite points only, so every row is w = 1.
    positions_xyzw = finite_positions_xyzw(p_can)

    image_dir = WS.resolve()
    workspace_dir = find_workspace_for_path(image_dir)
    if workspace_dir is None:
        raise RuntimeError(f"no workspace holds the image directory {image_dir}")
    opts = {"camera_model": _CAM_CONTEXT["model"], "focal_grid": F_GRID}
    opts.update(tool_options or {})
    metadata = build_metadata(
        workspace_dir=workspace_dir,
        output_path=out_path,
        workspace_config=load_workspace_config(workspace_dir),
        operation=operation,
        tool_name="sfmtool",
        tool_options=opts,
        image_count=len(names),
        point_count=len(alive),
        observation_count=int(obs_counts.sum()),
        camera_count=1,
    )

    # Each image's workspace-relative name, and its `.sift` file's hashes and
    # thumbnail, from the feature folder the metadata records.
    prefix_dir = metadata["workspace"]["contents"]["feature_prefix_dir"]
    resolved_names, ft_hashes, sc_hashes, thumbnails = [], [], [], []
    for name in names:
        img_path = Path(name)
        if not img_path.is_absolute():
            img_path = (
                image_dir / name
                if (image_dir / name).exists()
                else workspace_dir / name
            )
        resolved_names.append(img_path.relative_to(workspace_dir).as_posix())
        with SiftFile(img_path.parent / prefix_dir / f"{img_path.name}.sift") as sift:
            ft_hashes.append(bytes.fromhex(sift.content_hash["feature_tool_xxh128"]))
            sc_hashes.append(bytes.fromhex(sift.content_hash["content_xxh128"]))
            thumbnails.append(sift.read_thumbnail())

    # Colors from the .sift thumbnails at the (scaled) observation position.
    colors = np.zeros((len(alive), 3), dtype=np.uint8)
    uv = data["obs_uv"][ko]
    for k in range(len(ko)):
        th = np.asarray(thumbnails[track_img[k]])
        ty = int(np.clip(uv[k, 1] * th.shape[0] / h, 0, th.shape[0] - 1))
        tx = int(np.clip(uv[k, 0] * th.shape[1] / w, 0, th.shape[1] - 1))
        colors[point_idx[k]] = th[ty, tx]

    # The context camera, whole — the chart, the focal AND whatever
    # coefficients the context carries.  The structure this writes was
    # triangulated through ``make_cam``, so a stamp that leaves any of that out
    # hands every downstream consumer — the photometric embed, the reprojection
    # culls, the finalization BA — a camera that does not describe the
    # observations.
    camera = make_cam(float(f))

    sfmr_dict = {
        "metadata": metadata,
        "cameras": [camera],
        "image_names": resolved_names,
        "camera_indexes": np.zeros(len(names), dtype=np.uint32),
        "quaternions_wxyz": np.asarray(q_can, dtype=np.float64),
        "translations_xyz": np.asarray(t_can, dtype=np.float64),
        "positions_xyzw": positions_xyzw,
        "colors_rgb": colors,
        "reprojection_errors": per_point_err,
        "image_indexes": np.asarray(track_img, dtype=np.uint32),
        "feature_indexes": np.asarray(track_feat, dtype=np.uint32),
        "point_indexes": np.asarray(point_idx, dtype=np.uint32),
        "observation_counts": np.asarray(obs_counts, dtype=np.uint32),
        "feature_tool_hashes": ft_hashes,
        "sift_content_hashes": sc_hashes,
        "thumbnails_y_x_rgb": np.stack(thumbnails).astype(np.uint8),
        "keypoints_xy": keypoints_xy,
    }

    recon = SfmrReconstruction.from_data(workspace_dir, sfmr_dict)
    recon.save(out_path)
    if not quiet:
        print(f"\nwrote {out_path} ({len(alive)} points, release-grade)")

    # `alive` maps output point index -> source cluster index; `posed_img` maps
    # output image index -> data image index (the writer keeps only posed
    # frames). The seed finalization maps refined points/views back through them.
    return (recon, alive, posed_img) if return_alive else recon
