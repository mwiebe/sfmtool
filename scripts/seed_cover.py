# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""Prototype: a covisibility cover of the capture, relaxed and merged into the
pick (``SFMTOOL_RELAX_COVER=1``; off by default).

The seed's far layers today are one per finite sibling, each over that
sibling's whole working set, and the relaxed members built from them are
read on their own.  This prototype instead:

1. covers the capture's covisibility graph greedily with neighbourhoods of
   ``COVER_SIZE`` images (:func:`covisibility_cover`), using only the graph:
   no image order, no names;
2. lets the driver fit a rotation-only member on each neighbourhood and relax
   it, stopping before the fill-in;
3. chains the relaxed members onto the pick (:func:`merge_members`): a member
   joins when it shares at least ``MIN_SHARED`` images with what is merged so
   far and agrees with it there, and its other images are carried over into
   the merged frame;
4. writes the merged poses with the pick's points and the accepted members'
   finite points as one more release (:func:`write_merged`).

Everything here reads finished arrays and release files; nothing feeds back
into the pick."""

from __future__ import annotations

import os

import numpy as np
from scipy.spatial.transform import Rotation

#: Images per neighbourhood: the centre plus its ``COVER_SIZE - 1`` most
#: covisible images.  The study's sibling-posed groups were 3-28 images; 16
#: is the middle of that range and keeps each relaxation small.
COVER_SIZE = 16
#: Shared clusters for two images to be linked: the edge the seed's coverage
#: reach already uses (``capture_reach``, 8 shared clusters).
EDGE_MIN_SHARED = 8
#: Links a centre needs.  A neighbourhood of fewer than 3 images cannot be
#: posed by the rotation fit (``far_field_fit`` needs 3 posed frames), so an
#: image with fewer than 2 links is never a centre; an image no eligible
#: neighbourhood reaches stays uncovered and the cover stops.
MIN_LINKS = 2
#: The agreement gate, as the relaxation study measured it: the median
#: rotation disagreement over the shared images after the best-fit rotation,
#: and the median centre disagreement after scale and translation, as a
#: fraction of the merged reconstruction's extent over the shared images.
GATE_ROT_DEG = 0.8
GATE_CEN_FRAC = 0.073
#: Shared posed images a member needs before it can be measured at all.
MIN_SHARED = 3


def cover_on():
    """Whether the covisibility cover runs this session (``SFMTOOL_RELAX_COVER``)."""
    return (os.environ.get("SFMTOOL_RELAX_COVER", "0") or "0").strip() not in ("", "0")


def covisibility_cover(counts, size=COVER_SIZE):
    """Greedy cover of the images by covisibility neighbourhoods.

    ``counts`` is the (N, N) shared-cluster matrix.  An image's neighbourhood
    is itself plus its ``size - 1`` most covisible linked images.  Each step
    takes the eligible centre whose neighbourhood holds the most images not
    yet covered; ties go to the larger summed covisibility between the centre
    and its neighbourhood, and only then to the lower image index, which is a
    deterministic last resort that carries no meaning (the graph is the only
    input, so the index is just a name for a vertex).  Neighbourhoods may
    overlap; the overlaps are the graph's own.

    Returns ``(groups, uncovered)``: each group an int64 array, centre first,
    and the images no group reaches."""
    w = np.where(np.asarray(counts) >= EDGE_MIN_SHARED, np.asarray(counts, np.int64), 0)
    np.fill_diagonal(w, 0)
    n = len(w)
    nbhd, weight = [], np.zeros(n, np.int64)
    for i in range(n):
        linked = np.nonzero(w[i])[0]
        top = linked[np.argsort(-w[i, linked], kind="stable")[: size - 1]]
        nbhd.append(np.concatenate([[i], top]).astype(np.int64))
        weight[i] = w[i, top].sum()
    eligible = (w > 0).sum(1) >= MIN_LINKS
    covered = np.zeros(n, bool)
    groups = []
    while not covered.all():
        gain = np.array(
            [(~covered[g]).sum() if eligible[i] else 0 for i, g in enumerate(nbhd)]
        )
        if gain.max() == 0:
            break
        best = np.lexsort((np.arange(n), -weight, -gain))[0]
        groups.append(nbhd[best])
        covered[nbhd[best]] = True
    return groups, np.nonzero(~covered)[0]


# ── The merge ───────────────────────────────────────────────────────────────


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
    rot = Rotation.from_matrix(np.einsum("nij,nkj->nik", R_ref, R_mem @ g)).magnitude()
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
        "rot_med_deg": float(np.degrees(np.median(rot))),
        "rot_max_deg": float(np.degrees(rot.max())),
        "cen_med_frac": float(np.median(cen)),
        "cen_max_frac": float(cen.max()),
    }


def passes(a):
    return (
        a["s"] > 0
        and a["rot_med_deg"] <= GATE_ROT_DEG
        and a["cen_med_frac"] <= GATE_CEN_FRAC
    )


def merge_members(pick, members):
    """Chain relaxed members onto the pick.

    ``pick`` is ``(names, C, R)``; ``members`` maps a member index to the
    same.  Each round measures every remaining member against the merged set
    on the images they share, accepts the best-agreeing one that passes (the
    least of the larger of its two disagreements as a fraction of its bar),
    and carries its other images over.  Stops when no remaining member passes.

    Returns ``(names, C, R, accepted, rejected)``; ``accepted`` is the list of
    ``(idx, record)`` in acceptance order, each record holding the transform
    and the disagreements, ``rejected`` the last measurement of every member
    left out (``None`` where it never shared enough images)."""
    names, C, R = list(pick[0]), np.asarray(pick[1]), np.asarray(pick[2])
    at = {n: k for k, n in enumerate(names)}
    left = dict(members)
    accepted, last = [], {}
    while left:
        best = None
        for idx, (mn, mC, mR) in left.items():
            sh = [k for k, n in enumerate(mn) if n in at]
            last[idx] = None
            if len(sh) < MIN_SHARED:
                continue
            ref = [at[mn[k]] for k in sh]
            a = agreement(R[ref], C[ref], mR[sh], mC[sh])
            a.update(n_shared=len(sh), n_images=len(mn))
            last[idx] = a
            score = max(
                a["rot_med_deg"] / GATE_ROT_DEG, a["cen_med_frac"] / GATE_CEN_FRAC
            )
            if passes(a) and (best is None or score < best[0]):
                best = (score, idx, a)
        if best is None:
            break
        _, idx, a = best
        mn, mC, mR = left.pop(idx)
        new = [k for k, n in enumerate(mn) if n not in at]
        for k in new:
            at[mn[k]] = len(names)
            names.append(mn[k])
        C = np.concatenate([C, a["s"] * mC[new] @ a["Q"].T + a["t"]])
        R = np.concatenate([R, mR[new] @ a["Q"].T])
        a["n_added"] = len(new)
        accepted.append((idx, a))
    return names, C, R, accepted, {i: last.get(i) for i in left}


def write_merged(pick_path, member_paths, names, C, R, accepted, out, tool_options):
    """Write the merged poses as a release.

    The pick's file is the template: its camera (every merged image is stamped
    with it), its images and its points.  The added images come with the
    hashes and thumbnails of the member file they came from; each accepted
    member's finite points are carried over through its transform, except a
    point that observes a feature some earlier point already observes.
    Derived fields (normals, depth statistics, image readings) are dropped for
    the writer to compute again."""
    from sfmtool.fileio import read_sfmr
    from sfmtool.reconstruction import SfmrReconstruction

    d = read_sfmr(str(pick_path))
    n0 = len(d["image_names"])
    at = {n: k for k, n in enumerate(names)}
    per_image = {
        k: []
        for k in ("feature_tool_hashes", "sift_content_hashes", "thumbnails_y_x_rgb")
    }
    pts = [np.asarray(d["positions_xyzw"])]
    cols = [np.asarray(d["colors_rgb"])]
    obs = {
        k: [np.asarray(d[k])]
        for k in ("image_indexes", "feature_indexes", "keypoints_xy")
    }
    counts = [np.asarray(d["observation_counts"])]
    used = set(
        zip(obs["image_indexes"][0].tolist(), obs["feature_indexes"][0].tolist())
    )
    n_pts = len(pts[0])
    src = {}
    for idx, a in accepted:
        m = read_sfmr(str(member_paths[idx]))
        for k, nm in enumerate(m["image_names"]):
            if at[nm] >= n0 and at[nm] not in src:
                src[at[nm]] = (m, k)
        img = np.array([at[nm] for nm in m["image_names"]])[m["image_indexes"]]
        feat = np.asarray(m["feature_indexes"])
        pidx = np.asarray(m["point_indexes"])
        xyzw = np.asarray(m["positions_xyzw"])
        order = np.argsort(pidx, kind="stable")
        starts = np.concatenate(
            [[0], np.cumsum(m["observation_counts"], dtype=np.int64)]
        ).astype(np.int64)
        for p in np.nonzero(xyzw[:, 3] != 0)[0]:
            rows = order[starts[p] : starts[p + 1]]
            keys = list(zip(img[rows].tolist(), feat[rows].tolist()))
            if any(k in used for k in keys):
                continue
            used.update(keys)
            x = xyzw[p, :3] / xyzw[p, 3]
            pts.append(np.append(a["s"] * a["Q"] @ x + a["t"], 1.0)[None])
            cols.append(np.asarray(m["colors_rgb"])[p][None])
            obs["image_indexes"].append(img[rows])
            obs["feature_indexes"].append(feat[rows])
            obs["keypoints_xy"].append(np.asarray(m["keypoints_xy"])[rows])
            counts.append(np.array([len(rows)]))
            n_pts += 1
    for k in range(n0, len(names)):
        m, j = src[k]
        for key in per_image:
            per_image[key].append(m[key][j])
    counts = np.concatenate(counts).astype(np.uint32)
    q = Rotation.from_matrix(R).as_quat()[:, [3, 0, 1, 2]]
    d.update(
        image_names=list(names),
        camera_indexes=np.zeros(len(names), np.uint32),
        quaternions_wxyz=np.ascontiguousarray(q),
        translations_xyz=np.ascontiguousarray(-np.einsum("nij,nj->ni", R, C)),
        feature_tool_hashes=list(d["feature_tool_hashes"])
        + per_image["feature_tool_hashes"],
        sift_content_hashes=list(d["sift_content_hashes"])
        + per_image["sift_content_hashes"],
        thumbnails_y_x_rgb=np.concatenate(
            [np.asarray(d["thumbnails_y_x_rgb"])]
            + [np.asarray(t)[None] for t in per_image["thumbnails_y_x_rgb"]]
        ).astype(np.uint8),
        positions_xyzw=np.ascontiguousarray(np.concatenate(pts)),
        colors_rgb=np.concatenate(cols).astype(np.uint8),
        reprojection_errors=np.zeros(n_pts, np.float32),
        image_indexes=np.concatenate(obs["image_indexes"]).astype(np.uint32),
        feature_indexes=np.concatenate(obs["feature_indexes"]).astype(np.uint32),
        keypoints_xy=np.concatenate(obs["keypoints_xy"]).astype(np.float32),
        point_indexes=np.repeat(np.arange(n_pts), counts).astype(np.uint32),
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
        infinity_point_count=int((d["positions_xyzw"][:, 3] == 0).sum()),
    )
    meta["tool_options"] = {**meta.get("tool_options", {}), **tool_options}
    d["metadata"] = meta
    ws = d.pop("workspace_dir")
    SfmrReconstruction.from_data(ws, d).save(str(out))
    return n_pts
