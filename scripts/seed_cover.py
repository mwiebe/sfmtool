# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""Prototype: relaxed members grown outward from the pick and adjusted
jointly with it (``SFMTOOL_RELAX_COVER=1``; off by default).

1. :func:`frontier_neighbourhood` centres a neighbourhood of ``COVER_SIZE``
   images on the image outside the merged set that is most covisible with
   it, holding at least ``MIN_SHARED`` merged images so every member overlaps
   by construction.  Only the covisibility graph is read: no image order, no
   names.
2. The driver fits a rotation-only member on it, relaxes it up to the
   fill-in, and gates it (:func:`agreement`, :func:`passes`) against the
   merged set on the images they share; a member that passes carries its
   other images into the merged frame.
3. :func:`joint_merge` builds one structure from the pick's tracks and the
   accepted members' finite points, joined where they observe the same
   feature, adjusts it once under the pick's camera, checks each member's
   images against the adjustment, drops the members that fail and adjusts
   again, and writes the result as a release.

Everything here reads finished arrays and release files; nothing feeds back
into the pick."""

from __future__ import annotations

import os

import numpy as np
from scipy.spatial.transform import Rotation

import seed_camera

#: Images per neighbourhood: the centre plus its ``COVER_SIZE - 1`` most
#: covisible images.  The study's sibling-posed groups were 3-28 images; 16
#: is the middle of that range and keeps each relaxation small.
COVER_SIZE = 16
#: Shared clusters for two images to be linked: the edge the seed's coverage
#: reach already uses (``capture_reach``, 8 shared clusters).
EDGE_MIN_SHARED = 8
#: The agreement gate, as the relaxation study measured it: the median
#: rotation disagreement over the shared images after the best-fit rotation,
#: and the median centre disagreement after scale and translation, as a
#: fraction of the merged reconstruction's extent over the shared images.
GATE_ROT_DEG = 0.8
GATE_CEN_FRAC = 0.073
#: Shared posed images a member needs before it can be measured at all, and
#: the merged images every neighbourhood holds.
MIN_SHARED = 3
#: Growth stops once an accepted member adds fewer new images than this, or
#: after this many neighbourhoods in a row fail the gate.
MIN_NEW_IMAGES = 4
MAX_FAILS_IN_A_ROW = 3
#: The joint check of a member's own images after the adjustment: the median
#: over its images of the 2 px inlier fraction, and the median pose movement
#: from the gated start (rotation, and centre as a fraction of the merged
#: extent).  The movement bars sit above the chain drift the adjustment is
#: there to remove (up to 1.7 deg on KerryPark360 in the first iteration).
CHECK_MIN_INLIER = 0.5
CHECK_MAX_ROT_DEG = 2.5
CHECK_MAX_CEN_FRAC = 0.05
INLIER_PX = 2.0
#: The band a focal released in the joint adjustment must stay inside, as
#: factors of the focal it started from.
FOCAL_BAND = (0.5, 2.0)


def cover_on():
    """Whether the cover runs this session (``SFMTOOL_RELAX_COVER``)."""
    return (os.environ.get("SFMTOOL_RELAX_COVER", "0") or "0").strip() not in ("", "0")


def max_neighbourhoods(n_images):
    """The cap on neighbourhoods tried: three covers' worth of the capture."""
    return max(3, -(-3 * n_images // COVER_SIZE))


def links(counts):
    """The covisibility weights of linked pairs, zero elsewhere."""
    w = np.where(np.asarray(counts) >= EDGE_MIN_SHARED, np.asarray(counts, np.int64), 0)
    np.fill_diagonal(w, 0)
    return w


def frontier_neighbourhood(counts, merged, tried, size=COVER_SIZE):
    """The next neighbourhood to grow into, or None.

    ``counts`` is the shared-cluster matrix, ``merged`` the images posed in
    the merged set and ``tried`` the images no longer eligible as centres.  A
    centre is an image outside the merged set that is linked (``links``) to
    the merged set and shares clusters with at least ``MIN_SHARED`` merged
    images; the one with the largest summed link weight to the merged set is
    taken, and the lower image index breaks an exact tie, as a deterministic
    last resort that carries no meaning.  The neighbourhood is the centre
    plus its most covisible images, linked ones first, with at least
    ``MIN_SHARED`` merged images among them: where the links hold fewer, the
    merged images that share the most clusters with the centre complete it.

    Returns ``(centre, images)``, the centre first."""
    counts = np.asarray(counts, np.int64)
    w = links(counts)
    ok = (
        ~merged
        & (w[:, merged].sum(1) > 0)
        & ((counts[:, merged] > 0).sum(1) >= MIN_SHARED)
    )
    ok[list(tried)] = False
    if not ok.any():
        return None
    cand = np.nonzero(ok)[0]
    c = int(cand[np.lexsort((cand, -w[cand][:, merged].sum(1)))[0]])
    row = counts[c].copy()
    row[c] = 0
    near = np.nonzero(row)[0]
    # Linked images first, each tier by shared clusters.
    order = near[np.lexsort((-row[near], w[c, near] == 0))]
    in_m, out_m = order[merged[order]], order[~merged[order] & (w[c, order] > 0)]
    k_m = max(MIN_SHARED, int((merged[order] & (w[c, order] > 0))[: size - 1].sum()))
    group = np.concatenate([[c], in_m[:k_m], out_m[: size - 1 - k_m]])
    return c, group.astype(np.int64)


# ── The gate ────────────────────────────────────────────────────────────────


def poses(rec):
    """``(names, centres, world-to-camera rotations)`` of a release."""
    q = np.asarray(rec.quaternions_wxyz)
    R = Rotation.from_quat(q[:, [1, 2, 3, 0]]).as_matrix()
    t = np.asarray(rec.translations)
    return list(rec.image_names), -np.einsum("nji,nj->ni", R, t), R


def _diam(c):
    return (
        float(np.max(np.linalg.norm(c[:, None] - c[None], axis=2)))
        if len(c) > 1
        else 0.0
    )


def _angle_deg(Ra, Rb):
    return np.degrees(
        Rotation.from_matrix(np.einsum("nij,nkj->nik", Ra, Rb)).magnitude()
    )


def agreement(R_ref, C_ref, R_mem, C_mem):
    """How a member agrees with a reference over the images they share.

    The rotation is the best fit of the shared orientations (``R_ref ~ R_mem
    g``, so the world rotation is ``Q = g^T``); scale and translation are least
    squares on the shared centres after that rotation.  Returns the transform
    ``(Q, s, t)`` taking member world points into the reference frame
    (``x -> s Q x + t``) and the per-image disagreements."""
    u, _, vt = np.linalg.svd(np.einsum("nji,njk->ik", R_mem, R_ref))
    if np.linalg.det(u @ vt) < 0:
        u[:, 2] *= -1
    g = u @ vt
    rot = _angle_deg(R_ref, R_mem @ g)
    Q = g.T
    a = C_mem @ Q.T
    am, cm = a.mean(0), C_ref.mean(0)
    s = float(((a - am) * (C_ref - cm)).sum() / max(((a - am) ** 2).sum(), 1e-300))
    t = cm - s * am
    cen = np.linalg.norm(s * a + t - C_ref, axis=1) / max(_diam(C_ref), 1e-12)
    return {
        "Q": Q,
        "s": s,
        "t": t,
        "rot_med_deg": float(np.median(rot)),
        "rot_max_deg": float(rot.max()),
        "cen_med_frac": float(np.median(cen)),
        "cen_max_frac": float(cen.max()),
    }


def passes(a):
    return (
        a["s"] > 0
        and a["rot_med_deg"] <= GATE_ROT_DEG
        and a["cen_med_frac"] <= GATE_CEN_FRAC
    )


def gate(names, C, R, member):
    """The member's agreement with the merged set ``(names, C, R)``, or None
    when they share fewer than ``MIN_SHARED`` images."""
    at = {n: k for k, n in enumerate(names)}
    mn, mC, mR = member
    sh = [k for k, n in enumerate(mn) if n in at]
    if len(sh) < MIN_SHARED:
        return None
    ref = [at[mn[k]] for k in sh]
    a = agreement(R[ref], C[ref], mR[sh], mC[sh])
    a.update(n_shared=len(sh), n_images=len(mn), n_added=len(mn) - len(sh))
    return a


def carry_over(names, C, R, member, a):
    """The merged set with the member's other images added through ``a``."""
    at = set(names)
    mn, mC, mR = member
    new = [k for k, n in enumerate(mn) if n not in at]
    return (
        names + [mn[k] for k in new],
        np.concatenate([C, a["s"] * mC[new] @ a["Q"].T + a["t"]]),
        np.concatenate([R, mR[new] @ a["Q"].T]),
    )


# ── The joint adjustment ────────────────────────────────────────────────────


def joint_tracks(sources, names):
    """One structure from several releases' finite points.

    ``sources`` is a list of ``(release dict, (Q, s, t) or None)``, the pick
    first; a point is joined with every point of any source that observes one
    of the same ``(image, feature)`` pairs, and starts at the position of the
    earliest source that holds it.  A joined point keeps one observation per
    image, the earliest.  Observations in images outside ``names`` are left
    out, and so is a point left with fewer than two.

    Returns ``(points, colors, obs, joined)`` with ``obs`` the per-observation
    arrays ``point``, ``image``, ``feature`` and ``uv``, sorted by point, and
    ``joined`` one array per source: the joint point each of its points is
    part of, ``-1`` for a point left out."""
    at = {n: k for k, n in enumerate(names)}
    parent, pos, col, rows = [], [], [], []
    owner, taken = {}, []

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for d, tf in sources:
        img_of = np.array([at.get(n, -1) for n in d["image_names"]])[d["image_indexes"]]
        feat, uv = np.asarray(d["feature_indexes"]), np.asarray(d["keypoints_xy"])
        pidx = np.asarray(d["point_indexes"])
        xyzw = np.asarray(d["positions_xyzw"])
        order = np.argsort(pidx, kind="stable")
        starts = np.concatenate(
            [[0], np.cumsum(d["observation_counts"], dtype=np.int64)]
        )
        taken.append(np.full(len(xyzw), -1, np.int64))
        for p in np.nonzero(xyzw[:, 3] != 0)[0]:
            r = order[starts[p] : starts[p + 1]]
            r = r[img_of[r] >= 0]
            if len(r) < 2:
                continue
            x = xyzw[p, :3] / xyzw[p, 3]
            if tf is not None:
                x = tf["s"] * tf["Q"] @ x + tf["t"]
            g = taken[-1][p] = len(parent)
            parent.append(g)
            pos.append(x)
            col.append(np.asarray(d["colors_rgb"])[p])
            for j in r:
                key = (int(img_of[j]), int(feat[j]))
                rows.append((g, key[0], key[1], float(uv[j, 0]), float(uv[j, 1])))
                o = owner.setdefault(key, g)
                if o != g:
                    a, b = find(o), find(g)
                    parent[max(a, b)] = min(a, b)
    root = np.array([find(g) for g, *_ in rows])
    obs = np.array([r[1:3] for r in rows], np.int64)
    uv = np.array([r[3:] for r in rows])
    # One observation per (point, image), the earliest; then the points that
    # keep two.
    _, first = np.unique(np.stack([root, obs[:, 0]], 1), axis=0, return_index=True)
    first = np.sort(first)
    root, obs, uv = root[first], obs[first], uv[first]
    keep_pt, n_obs = np.unique(root, return_counts=True)
    keep_pt = keep_pt[n_obs >= 2]
    m = np.isin(root, keep_pt)
    remap = {int(g): k for k, g in enumerate(keep_pt)}
    point = np.array([remap[int(g)] for g in root[m]], np.int64)
    srt = np.argsort(point, kind="stable")
    joined = [
        np.array([remap.get(find(g), -1) if g >= 0 else -1 for g in t], np.int64)
        for t in taken
    ]
    return (
        np.asarray(pos)[keep_pt],
        np.asarray(col)[keep_pt],
        {
            "point": point[srt],
            "image": obs[m][srt, 0],
            "feature": obs[m][srt, 1],
            "uv": uv[m][srt],
        },
        joined,
    )


def adjust(cam, pts, obs, C, R, opt_f=False):
    """One adjustment of the whole merged set under ``cam`` with core's
    adjustment step, every observation given; the camera is held unless
    ``opt_f`` releases its focal.

    The step runs the passes' solves with no decision between them
    (``seed_camera.SOLVES_WITHOUT_DECISIONS``): the loss scale narrows from
    solve to solve and each solve's guard leaves out the observations far
    from its start, so a mismatch does not pull a sound member's images, and
    no observation or point is set aside and no image is resected.  The
    members are then checked on their shares of inliers over every
    observation given.  With the decisions on, the merged set of a two-fisheye
    rig capture, which starts with half its observations under 2 px, lost
    every member but its root to the check and ended at the root's 20 images;
    with no decision it ends at 26 (specs/core/geometry/
    seed-hypothesis-loop-measurements.md, "The widen and the pool as solves
    without decisions").

    Returns ``(C, R, points, residual norms per observation, camera,
    inlier bound)``.  The bound, in pixels, is five noise levels at the
    adjusted state (the step's ``inlier_bound_px``): the bound the passes
    would set an observation aside at.  ``_write`` keeps the observations
    under it."""
    from sfmtool.geometry import bundle_adjust_point_subset

    q = Rotation.from_matrix(R).as_quat()[:, [3, 0, 1, 2]]
    out = bundle_adjust_point_subset(
        cam,
        np.ascontiguousarray(obs["point"], np.uint32),
        np.ascontiguousarray(obs["image"], np.uint32),
        np.ascontiguousarray(obs["uv"], np.float64),
        np.ascontiguousarray(q),
        np.ascontiguousarray(-np.einsum("nij,nj->ni", R, C)),
        np.ascontiguousarray(pts, np.float64),
        min_observations_per_image=0,
        min_track_length=2,
        images=np.ones(len(C), bool),
        opt_f=opt_f,
        free_points_cross=False,
        passes=seed_camera.SOLVES_WITHOUT_DECISIONS,
        max_iters=60,
        min_obs=12,
    )
    q = np.asarray(out["quaternions_wxyz"])
    Ra = Rotation.from_quat(q[:, [1, 2, 3, 0]]).as_matrix()
    Ca = -np.einsum("nji,nj->ni", Ra, np.asarray(out["translations"]))
    return (
        Ca,
        Ra,
        np.asarray(out["points"]),
        np.asarray(out["residual_norms"]),
        out["camera"],
        float(out["inlier_bound_px"]),
    )


def check_members(owner, obs, res, C0, R0, Ca, Ra):
    """Each member's own images against the adjustment.

    ``owner`` names the member that brought each merged image (``-1`` for the
    pick).  The adjusted poses are put back in the start frame by the
    similarity that best maps the pick's images onto their start, and each
    image's movement read there.  A member fails on the medians over its
    images; an image of a member that passes fails on its own readings.
    Returns ``({member: reading}, failing image positions)``."""
    owner = np.asarray(owner)
    pk = owner == -1
    a = agreement(R0[pk], C0[pk], Ra[pk], Ca[pk])
    Cb = a["s"] * Ca @ a["Q"].T + a["t"]
    Rb = Ra @ a["Q"].T
    rot = _angle_deg(Rb, R0)
    cen = np.linalg.norm(Cb - C0, axis=1) / max(_diam(C0), 1e-12)
    inl = np.array(
        [
            np.mean(res[obs["image"] == k] < INLIER_PX)
            if (obs["image"] == k).any()
            else 0.0
            for k in range(len(C0))
        ]
    )
    bad = ~pk & (
        (inl < CHECK_MIN_INLIER)
        | (rot > CHECK_MAX_ROT_DEG)
        | (cen > CHECK_MAX_CEN_FRAC)
    )
    out = {}
    for m in np.unique(owner[~pk]):
        k = owner == m
        r = {
            "n_images": int(k.sum()),
            "inlier_med": float(np.median(inl[k])),
            "move_rot_med_deg": float(np.median(rot[k])),
            "move_cen_med_frac": float(np.median(cen[k])),
        }
        r["ok"] = bool(
            r["inlier_med"] >= CHECK_MIN_INLIER
            and r["move_rot_med_deg"] <= CHECK_MAX_ROT_DEG
            and r["move_cen_med_frac"] <= CHECK_MAX_CEN_FRAC
        )
        r["n_images_failing"] = int((bad & k).sum())
        out[int(m)] = r
    out["pick"] = {
        "inlier_med": float(np.median(inl[pk])),
        "move_rot_med_deg": float(np.median(rot[pk])),
        "move_cen_med_frac": float(np.median(cen[pk])),
    }
    return out, np.nonzero(bad)[0]


def joint_merge(
    pick_path,
    member_paths,
    accepted,
    names,
    C,
    R,
    owner,
    out,
    tool_options,
    opt_f=False,
    cam=None,
):
    """Adjust the merged set jointly, drop the members that fail the check
    and the single images that fail it in the members that pass, adjust once
    more, and write the result to ``out``.

    The second adjustment starts at the state the first ended in: its poses,
    its camera and its points.  Its tracks are joined again from the kept
    members alone, so a track that only dropped members or images held is
    gone, and one that a dropped member joined from two may come apart; both
    parts then start at the joined point's adjusted position.  Every point of
    the second joining is part of one of the first, since it joins a subset
    of the same tracks.  All of them are finite positions, in both
    adjustments: ``joint_tracks`` takes no point at infinity and ``adjust``
    lets none cross.  A point the first adjustment left without a position
    has none in the second, which is not given its observations.

    ``accepted`` is ``[(member index, gate record)]`` in acceptance order,
    ``member_paths`` their release files, ``(names, C, R)`` the gated merged
    poses and ``owner`` the member each image came from (``-1``, the pick).
    The adjustment runs under ``cam``, the pick's camera when None, and
    ``opt_f`` releases its focal; a released focal outside ``FOCAL_BAND``
    times the start is refused and that adjustment is run again with the
    focal held.  Either option writes the camera the adjustment ended under;
    with neither, the pick's camera record is written unchanged.
    Returns the record of both adjustments."""
    from sfmtool.fileio import read_sfmr
    from sfmtool.reconstruction import SfmrReconstruction

    own_cam = cam is not None or opt_f
    cam = SfmrReconstruction.load(str(pick_path)).cameras[0] if cam is None else cam
    f0 = float(cam.parameters["focal_length"])
    files = {-1: read_sfmr(str(pick_path))}
    files.update({i: read_sfmr(str(member_paths[i])) for i, _ in accepted})
    tfs = {-1: None, **{i: a for i, a in accepted}}
    owner = np.asarray(owner)
    record = {}
    keep_m = [-1] + [i for i, _ in accepted]
    keep = np.ones(len(names), bool)
    # The first adjustment's points, and the one each member's point is in.
    ended = None
    for rnd in ("first", "second"):
        k = keep & np.isin(owner, keep_m)
        nm = [n for n, ok in zip(names, k) if ok]
        C0, R0 = C[k], R[k]
        pts, cols, obs, joined = joint_tracks([(files[i], tfs[i]) for i in keep_m], nm)
        joined = dict(zip(keep_m, joined))
        if ended is not None:
            pts_ended, joined_ended = ended
            for i, now in joined.items():
                held = now >= 0
                pts[now[held]] = pts_ended[joined_ended[i][held]]
        Ca, Ra, pa, res, cam_a, bound = adjust(cam, pts, obs, C0, R0, opt_f)
        if opt_f and not (
            FOCAL_BAND[0] <= cam_a.parameters["focal_length"] / f0 <= FOCAL_BAND[1]
        ):
            Ca, Ra, pa, res, cam_a, bound = adjust(cam, pts, obs, C0, R0)
        chk, bad = check_members(owner[k], obs, res, C0, R0, Ca, Ra)
        record[rnd] = {
            "n_images": len(nm),
            "n_points": len(pts),
            "n_obs": len(res),
            "inlier_frac": float(np.mean(res < INLIER_PX)),
            "members": {str(m): v for m, v in chk.items()},
        }
        drop = [m for m, v in chk.items() if m != "pick" and not v["ok"]]
        bad = [int(j) for j in np.nonzero(k)[0][bad] if owner[j] not in drop]
        if rnd == "second" or not (drop or bad):
            break
        record["dropped"] = drop
        record["dropped_images"] = [names[j] for j in bad]
        keep_m = [m for m in keep_m if m not in drop]
        keep[bad] = False
        # The second adjustment starts where the first ended, points included:
        # their merged positions do not belong to the adjusted poses.
        C, R = C.copy(), R.copy()
        C[k], R[k] = Ca, Ra
        cam, ended = cam_a, (pa, joined)
    record["kept"] = [m for m in keep_m if m != -1]
    record["focal_start"] = f0
    record["focal"] = float(cam_a.parameters["focal_length"])
    record["inlier_bound_px"] = bound
    record["written"] = _write(
        files,
        nm,
        Ca,
        Ra,
        pa,
        cols,
        obs,
        res,
        bound,
        out,
        tool_options,
        cam_a if own_cam else None,
    )
    return record


def _write(files, names, C, R, pts, cols, obs, res, bound, out, tool_options, cam=None):
    """Write the adjusted merged set, the pick's release as the template.

    The joint adjustment sets nothing aside, so the file's tracks are chosen
    here: an observation is written when its residual norm ``res`` is under
    ``bound`` (the adjustment's own inlier bound, five noise levels at the
    adjusted state), and a point when at least two of its observations are.
    A point's stored error is the mean residual norm of its written
    observations.  The images are written in the image name order every
    sfmtool writer uses, not in the order the merge reached them.  ``cam``,
    when given, replaces the template's camera record.
    Returns the counts of points and observations written and given."""
    from sfmtool.reconstruction import SfmrReconstruction
    from sfmtool.workspace import image_name_order

    perm = np.asarray(image_name_order(list(names)), dtype=np.int64)
    new_of_old = np.empty_like(perm)
    new_of_old[perm] = np.arange(len(perm))
    names = [names[i] for i in perm]
    C, R = np.asarray(C)[perm], np.asarray(R)[perm]
    obs = dict(obs, image=new_of_old[np.asarray(obs["image"])])

    d = dict(files[-1])
    if cam is not None:
        d["cameras"] = [cam]
    src = {}
    for f in files.values():
        for j, n in enumerate(f["image_names"]):
            src.setdefault(n, (f, j))
    res = np.asarray(res, dtype=np.float64)
    fits = np.isfinite(pts[:, 0])[obs["point"]] & (res < bound)
    placed = np.bincount(obs["point"][fits], minlength=len(pts)) >= 2
    remap = np.cumsum(placed) - 1
    m = fits & placed[obs["point"]]
    pidx = remap[obs["point"][m]]
    n_pts = int(placed.sum())
    counts = np.bincount(pidx, minlength=n_pts).astype(np.uint32)
    errors = np.bincount(pidx, weights=res[m], minlength=n_pts) / np.maximum(counts, 1)
    q = Rotation.from_matrix(R).as_quat()[:, [3, 0, 1, 2]]
    d.update(
        image_names=list(names),
        camera_indexes=np.zeros(len(names), np.uint32),
        quaternions_wxyz=np.ascontiguousarray(q),
        translations_xyz=np.ascontiguousarray(-np.einsum("nij,nj->ni", R, C)),
        feature_tool_hashes=[
            src[n][0]["feature_tool_hashes"][src[n][1]] for n in names
        ],
        sift_content_hashes=[
            src[n][0]["sift_content_hashes"][src[n][1]] for n in names
        ],
        thumbnails_y_x_rgb=np.stack(
            [np.asarray(src[n][0]["thumbnails_y_x_rgb"][src[n][1]]) for n in names]
        ).astype(np.uint8),
        positions_xyzw=np.ascontiguousarray(
            np.hstack([pts[placed], np.ones((n_pts, 1))])
        ),
        colors_rgb=np.asarray(cols)[placed].astype(np.uint8),
        reprojection_errors=errors.astype(np.float32),
        image_indexes=obs["image"][m].astype(np.uint32),
        feature_indexes=obs["feature"][m].astype(np.uint32),
        keypoints_xy=obs["uv"][m].astype(np.float32),
        point_indexes=pidx.astype(np.uint32),
        observation_counts=counts,
    )
    for key in (
        "normals_xyz",
        "depth_statistics",
        "observed_depth_histogram_counts",
        "image_to_gray",
        "sharpness",
        "gradient_structure_tensors_xx_yy_xy",
        "content_hash",
    ):
        d.pop(key, None)
    meta = dict(d["metadata"])
    meta.update(
        operation="seed-merged",
        image_count=len(names),
        point_count=n_pts,
        observation_count=int(counts.sum()),
        infinity_point_count=0,
    )
    meta["tool_options"] = {**meta.get("tool_options", {}), **tool_options}
    d["metadata"] = meta
    ws = d.pop("workspace_dir")
    SfmrReconstruction.from_data(ws, d).save(str(out))
    return {
        "n_points": n_pts,
        "n_points_given": len(pts),
        "n_obs": int(m.sum()),
        "n_obs_given": len(res),
    }
