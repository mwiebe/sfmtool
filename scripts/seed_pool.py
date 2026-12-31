# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""Prototype: small candidates from both fields, cross-checked where they
overlap (``SFMTOOL_SEED_POOL=1``; off by default).

1. :func:`walk_sets` covers the capture with overlapping sets of up to
   ``SET_SIZE`` images, each grown as a walk over the covisibility graph with
   pick-images' step rule applied between its members (no image order, no
   names), at most ``MAX_SETS`` of them.
2. The driver solves each set in both fields: a finite (near-field)
   candidate from the seed's probe and widen kept inside the set, and a
   rotation-only (far-field) fit relaxed up to the fill-in on
   :func:`far_set`, a compact set around the images the near candidate
   posed.
3. :func:`measure` compares two candidates on the images they share, and
   :func:`edges` does so for every overlapping pair; a pair agrees when it
   passes ``seed_cover``'s gate, or on rotations alone where a candidate's
   own points carry too little parallax for its centres to count
   (:func:`own_parallax`).
4. :func:`groups` grows groups of mutually consistent candidates in one merged
   frame and ranks them by weighted agreement (``WEIGHTS``: a near/far edge
   counts most).  The driver writes the merge of every group.
   :func:`verdict` reads an outside candidate (such as the seed's pick)
   against the best group's members by the same weights.

Everything here reads release files and finished arrays; nothing feeds back
into the pick."""

from __future__ import annotations

import os

import numpy as np

import seed_cover as SC

#: Images per set: the centre plus its ``SET_SIZE - 1`` most covisible images.
SET_SIZE = 20
#: The cap on sets.  A set costs a near probe and widen plus one relaxation
#: (a few seconds each), so 20 sets bound the phase to a few minutes; on a
#: capture of a few hundred images the cover is then partial, grown outward
#: from the best-linked image.
MAX_SETS = 20
#: Pairs need this many shared posed images to be compared at all.
MIN_SHARED = SC.MIN_SHARED
#: Groups grown per capture.  Each is written as a candidate, so this also caps
#: the pooled candidates.
MAX_GROUPS = 4
#: The confirmation an agreeing edge carries, by the fields it joins: the log
#: of how much more often the pair agrees when both candidates are right than
#: when one is wrong, on the pick suite's ``pool`` run (near/far 21/37 against
#: 23/297, near/near 19/25 against 26/95, far/far 51/59 against 37/78),
#: scaled so a near/far edge counts 1.  Same-field candidates share their
#: field's bias, so their agreement is weaker evidence.  Measured again on
#: relaxed members with the final adjustment they are 1, 0.38 and 0.34 and give
#: no better groups (specs/core/geometry/seed-hypothesis-loop-measurements.md,
#: "Every group of the pool as a candidate").
WEIGHTS = {"fn": 1.0, "nn": 0.5, "ff": 0.3}


def pool_on():
    """Whether the pool runs this session (``SFMTOOL_SEED_POOL``)."""
    return (os.environ.get("SFMTOOL_SEED_POOL", "0") or "0").strip() not in ("", "0")


#: The walk's step rule, pick-images' (specs/core/analysis/pick-images.md,
#: § "The algorithm", "Words" and § "Parameters"): the base target is 10% of
#: the image's long side and the band ``target * (1 +- 0.3)``, 7% to 13%.
STEP_TARGET = 0.10
STEP_BAND = 0.3
#: The most images a set takes from those earlier sets covered, so that
#: consecutive sets overlap on a few images and no more.  8 rather than 5:
#: the near candidates pose only some of their set, and on the two MISS
#: videos 5 left 12-16 pairs sharing three posed images where 8 left 35-56.
OVERLAP = 8
#: The step's match floor, in clusters shared with the member the step is
#: taken from.  Pick-images' 600 mutual matches leaves almost no pair in the
#: band (shared clusters count far fewer points); the covisibility edge floor
#: of 8 left the near candidates too little structure to grow on.  30 is
#: about the median of the band's pairs on the weakest capture measured
#: (20240614_225938434, p10/50/90 of 2/19/115).
STEP_FLOOR = 30


def walk_set(counts, disp, long_side, centre, covered):
    """One set, grown from ``centre`` as a walk over the covisibility graph
    with pick-images' step rule applied between members.

    An image may join when it shares at least ``STEP_FLOOR`` clusters with a
    member.  Its step is its mean sampled feature
    displacement (``disp``, pixels) to the NEAREST such member, as a fraction
    of ``long_side``.  Each round takes an image whose step lies in the band,
    the one sharing the most clusters with that member first; when none does,
    it settles on the largest step below the band, as pick-images' walk
    settles on the largest candidate measured below the band; it never takes
    a step above the band.  Images that earlier sets covered (``covered``)
    join only while the set holds fewer than ``OVERLAP`` of them.  Stops at
    ``SET_SIZE`` images or when no image may join.  The centre comes first.

    What differs from pick-images, and why: there is no frame order, so the
    walk aims at no next frame and does no re-aiming; it chooses among all
    the images linked to the set.  The step is the covisibility's mean
    displacement over sampled clusters, since that is what is bound for an
    unordered capture, where pick-images measures the median over a pair's
    mutual matches.  The match floor is ``STEP_FLOOR`` shared clusters
    rather than pick-images' 600 mutual matches, for the reason given
    there."""
    lo = STEP_TARGET * (1 - STEP_BAND) * long_side
    hi = STEP_TARGET * (1 + STEP_BAND) * long_side
    ok = np.asarray(counts) >= STEP_FLOOR
    np.fill_diagonal(ok, False)
    idx = np.arange(len(ok))
    members, n_cov = [int(centre)], int(covered[centre])
    while len(members) < SET_SIZE:
        m = np.asarray(members)
        link = ok[:, m]
        cand = link.any(1)
        cand[m] = False
        if n_cov >= OVERLAP:
            cand &= ~covered
        if not cand.any():
            break
        dm = np.where(link, disp[:, m], np.inf)
        near = dm.argmin(1)
        step = dm[idx, near]
        shared = counts[idx, m[near]]
        inb = cand & (step >= lo) & (step <= hi)
        if inb.any():
            pool, key = inb, shared
        else:
            pool, key = cand & (step < lo), step
            if not pool.any():
                break
        c = idx[pool]
        i = int(c[np.lexsort((c, -key[c]))[0]])
        members.append(i)
        n_cov += int(covered[i])
    return np.asarray(members, np.int64)


def walk_sets(covis, counts, long_side, cap=MAX_SETS):
    """Overlapping sets covering the linked images, each grown by
    :func:`walk_set`.

    The centres are chosen by covisibility alone: the best-linked image
    first, then the centre of
    ``seed_cover.frontier_neighbourhood`` of the images covered so far, and
    the best-linked uncovered image where no frontier is left.  A walk that
    gathers fewer than three images is not kept as a set.  Stops when every
    linked image is covered or at ``cap`` sets.  Returns ``(sets,
    n_linked)``."""
    counts = np.asarray(counts, np.int64)
    disp = np.asarray(covis.pair_displacement_magnitude())
    w = SC.links(counts)
    linked = w.sum(1) > 0
    covered = np.zeros(len(counts), bool)
    tried, sets = set(), []
    while len(sets) < cap and (linked & ~covered).any():
        nb = SC.frontier_neighbourhood(counts, covered, tried) if sets else None
        if nb is None:
            free = np.nonzero(linked & ~covered)[0]
            c = int(free[np.lexsort((free, -w[free].sum(1)))[0]])
        else:
            c = int(nb[0])
        tried.add(c)
        g = walk_set(counts, disp, long_side, c, covered)
        # A set of fewer than three images can hold no candidate; its images
        # are covered all the same, so the walk moves on.
        if len(g) >= 3:
            sets.append(g)
        covered[g] = True
    return sets, int(linked.sum())


def far_set(counts, anchors, size=SET_SIZE):
    """The far-field set beside a near-field one: the ``anchors`` (the images
    the near candidate posed, or the walk's centre when it posed none) and
    then the images sharing the most clusters with them, linked ones first,
    up to ``size``.

    A rotation-only fit wants a compact set, where a near probe wants a
    spread one, so the two fields get different sets; building the far set on
    the near candidate's posed images keeps them on the same part of the
    capture and gives the cross-field check the anchors to compare on."""
    counts = np.asarray(counts, np.int64)
    anchors = np.asarray(anchors, np.int64)
    w = SC.links(counts)
    score = counts[anchors].sum(0)
    linked = w[anchors].sum(0) > 0
    score[anchors] = 0
    rest = np.nonzero(score > 0)[0]
    rest = rest[np.lexsort((rest, -score[rest], ~linked[rest]))]
    return np.concatenate([anchors, rest[: max(0, size - len(anchors))]])


#: The widest spread a far set's anchors may have, as the largest mean
#: displacement between two of them over the image's long side.  On the pool
#: runs (the close-range captures, whose far field fails on any set, left
#: out) far candidates anchored on images spread under 0.15 came out good 53
#: times in 55, under 0.35 36 in 48, and wider only 41 in 80.
COMPACT_SPAN = 0.35


def far_anchors(disp, long_side, posed, centre):
    """The images a far set is built on: the near candidate's posed images
    when they are compact (their widest pair displacement, ``disp`` in
    pixels, under ``COMPACT_SPAN`` of ``long_side``), the walk's ``centre``
    otherwise, or when there is no near candidate.  Returns ``(anchors,
    kind)`` with ``kind`` ``"near"`` or ``"centre"``."""
    if posed is not None and len(posed) > 0:
        p = np.asarray(posed, np.int64)
        if float(np.max(np.asarray(disp)[np.ix_(p, p)])) < COMPACT_SPAN * long_side:
            return p, "near"
    return np.asarray([centre], np.int64), "centre"


# ── A candidate's own geometry ──────────────────────────────────────────────

#: The parallax a candidate's own points must carry for its camera centres to
#: count (median over its finite points of the widest angle between their
#: rays).  The pick suite's good candidates carry at least 1.6 degrees (near)
#: and 1.7 (far); every BadlandPanorama candidate, near or far, carries at
#: most 0.19, its relaxed members' baselines being invented.
MIN_PARALLAX_DEG = 0.5


def own_parallax(d):
    """The median over a release's finite points (``read_sfmr`` dict) of the
    widest angle between their first six rays, in degrees; 0 with fewer than
    ten finite points."""
    from scipy.spatial.transform import Rotation

    q = np.asarray(d["quaternions_wxyz"])
    R = Rotation.from_quat(q[:, [1, 2, 3, 0]]).as_matrix()
    C = -np.einsum("nji,nj->ni", R, np.asarray(d["translations_xyz"]))
    X = np.asarray(d["positions_xyzw"])
    fin = X[:, 3] != 0
    if fin.sum() < 10:
        return 0.0
    im, pt = np.asarray(d["image_indexes"]), np.asarray(d["point_indexes"])
    P = X[:, :3] / np.where(fin, X[:, 3], 1.0)[:, None]
    m = fin[pt]
    o = np.argsort(pt[m], kind="stable")
    pp = pt[m][o]
    ray = P[pp] - C[im[m][o]]
    ray /= np.linalg.norm(ray, axis=1, keepdims=True)
    starts = np.r_[0, np.nonzero(np.diff(pp))[0] + 1, len(pp)]
    par = [
        np.degrees(np.arccos(np.clip((r @ r.T).min(), -1, 1)))
        for r in (ray[a : min(b, a + 6)] for a, b in zip(starts[:-1], starts[1:]))
        if len(r) >= 2
    ]
    return float(np.median(par)) if par else 0.0


# ── Agreement ───────────────────────────────────────────────────────────────


def measure(ref, mem, metric=True):
    """``mem`` against ``ref`` (each ``(names, C, R)``) on their shared images,
    both ways, or None below ``MIN_SHARED``.

    The medians are the worse of the two directions (each is a fraction of
    its own reference's extent); ``Q, s, t`` take ``mem`` into ``ref``.  With
    ``metric`` False (one of the two fails the parallax test, so its centres
    are unknown) the pair agrees on its rotations alone."""
    at = {n: k for k, n in enumerate(ref[0])}
    sh = [(at[n], k) for k, n in enumerate(mem[0]) if n in at]
    if len(sh) < MIN_SHARED:
        return None
    i = [x for x, _ in sh]
    j = [y for _, y in sh]
    ab = SC.agreement(ref[2][i], ref[1][i], mem[2][j], mem[1][j])
    ba = SC.agreement(mem[2][j], mem[1][j], ref[2][i], ref[1][i])
    out = dict(ab)
    out.update(
        n_shared=len(sh),
        n_added=len(mem[0]) - len(sh),
        rot_med_deg=max(ab["rot_med_deg"], ba["rot_med_deg"]),
        cen_med_frac=max(ab["cen_med_frac"], ba["cen_med_frac"]),
        rot_max_deg=max(ab["rot_max_deg"], ba["rot_max_deg"]),
        cen_max_frac=max(ab["cen_max_frac"], ba["cen_max_frac"]),
        rotation_only=not metric,
    )
    out["agree"] = bool(
        SC.passes(out) if metric else out["rot_med_deg"] <= SC.GATE_ROT_DEG
    )
    return out


def record(a):
    """A measurement without its transform, for the manifest."""
    return {k: v for k, v in a.items() if k not in ("Q", "t")}


def edges(cands):
    """Every pair of candidates sharing ``MIN_SHARED`` posed images, measured
    on rotation alone where either fails the parallax test (``metric``).

    ``cands`` is a list of dicts with ``idx``, ``field``, ``metric`` and
    ``poses``.  Returns ``{(i, j): measurement}`` over list positions
    ``i < j``."""
    out = {}
    for i in range(len(cands)):
        for j in range(i + 1, len(cands)):
            metric = cands[i]["metric"] and cands[j]["metric"]
            a = measure(cands[i]["poses"], cands[j]["poses"], metric)
            if a is not None:
                out[(i, j)] = a
    return out


# ── Consensus ───────────────────────────────────────────────────────────────

#: The share of its field weight a rotation-only agreement carries: one of
#: the two tests a metric agreement passes.  A choice, not a measurement.
ROTATION_ONLY_WEIGHT = 0.5


def weight(a, b, rotation_only=False):
    """The confirmation an agreeing edge between candidates ``a`` and ``b``
    carries (``WEIGHTS``, by the two fields; ``ROTATION_ONLY_WEIGHT`` of it
    for an agreement on rotations alone)."""
    w = WEIGHTS["".join(sorted((a["field"][0], b["field"][0])))]
    return w * (ROTATION_ONLY_WEIGHT if rotation_only else 1.0)


def support(cands, E, members):
    """A group's confirmations.

    Its members' metric agreeing edges among themselves count each at its
    weight (:func:`weight`).  A candidate that fails the parallax test joins
    no group, but agrees with members on rotation: it counts ONCE, at the
    largest rotation-only weight among its agreeing edges into the group,
    and all such candidates together add at most the group's metric score,
    so a crowd of low-parallax candidates cannot outrank metric agreement.
    Returns the sum (``score``), the metric part (``metric``), the counts of
    metric edges per field pair (``fn`` for near/far, ``nn``, ``ff``), and
    the number of rotation-only candidates (``rot``)."""
    ms = set(members)
    out = {"score": 0.0, "metric": 0.0, "fn": 0, "nn": 0, "ff": 0, "rot": 0}
    rot = {}
    for (i, j), a in E.items():
        if not a["agree"]:
            continue
        if i in ms and j in ms and not a["rotation_only"]:
            k = "".join(sorted((cands[i]["field"][0], cands[j]["field"][0])))
            out[k] += 1
            out["metric"] += weight(cands[i], cands[j])
        elif a["rotation_only"] and (i in ms) != (j in ms):
            o = j if i in ms else i
            if not cands[o]["metric"]:
                rot[o] = max(rot.get(o, 0.0), weight(cands[i], cands[j], True))
    out["rot"] = len(rot)
    out["score"] = round(out["metric"] + min(sum(rot.values()), out["metric"]), 3)
    out["metric"] = round(out["metric"], 3)
    return out


def groups(cands, E):
    """Groups of mutually consistent candidates, best first.

    Only candidates that pass the parallax test join a group, since a group
    is merged in one frame of camera centres.  A group starts from the free
    candidate with the largest weighted agreement (:func:`weight`) to the
    other free candidates and grows: the free candidate with the largest
    weighted agreement into the group (more new images breaking a tie) is
    gated against the merged poses (:func:`measure`) and carried over when it
    passes, or set aside for this group when it does not.  A group needs two
    members.  Ranked by :func:`support` score, then distinct images.

    Each group is ``{"members", "accepted", "names", "C", "R", "owner",
    "support"}``, members as list positions, the root first."""
    nbr = {i: {} for i in range(len(cands)) if cands[i]["metric"]}
    for (i, j), a in E.items():
        if a["agree"] and not a["rotation_only"]:
            nbr[i][j] = nbr[j][i] = weight(cands[i], cands[j])

    def into(i, ms):
        return sum(w for j, w in nbr[i].items() if j in ms)

    free = {i for i in nbr if nbr[i]}
    out = []
    while free and len(out) < MAX_GROUPS:
        root = min(free, key=lambda i: (-into(i, free), -len(cands[i]["poses"][0]), i))
        names, C, R = (list(cands[root]["poses"][0]), *cands[root]["poses"][1:])
        members, accepted, owner, skip = [root], [], [-1] * len(names), set()
        while True:
            ms = set(members)
            pool = [i for i in free - ms - skip if into(i, ms) > 0]
            if not pool:
                break
            have = set(names)
            i = min(
                pool,
                key=lambda i: (
                    -into(i, ms),
                    -sum(n not in have for n in cands[i]["poses"][0]),
                    i,
                ),
            )
            a = measure((names, C, R), cands[i]["poses"])
            if a is None or not a["agree"]:
                skip.add(i)
                continue
            n0 = len(names)
            names, C, R = SC.carry_over(names, C, R, cands[i]["poses"], a)
            owner += [i] * (len(names) - n0)
            members.append(i)
            accepted.append((i, a))
        free -= set(members)
        if len(members) < 2:
            continue
        out.append(
            dict(
                members=members,
                accepted=accepted,
                names=names,
                C=C,
                R=R,
                owner=owner,
                support=support(cands, E, members),
            )
        )
    out.sort(key=lambda g: (-g["support"]["score"], -len(g["names"])))
    return out


def verdict(group, cands, poses, metric=True, field="near"):
    """An outside candidate of ``field`` (such as the seed's pick) read
    against a group; ``metric`` says whether it passes the parallax test.

    Each group member that shares ``MIN_SHARED`` images with it votes for it
    (agrees) or against it (does not), with the weight of the edge the two
    would make (:func:`weight`); the verdict is ``confirms`` or
    ``challenges`` by the larger weighted vote and ``silent`` when no member
    overlaps or the votes tie.  The reading against the group's merged poses
    rides along."""
    if group is None:
        return {"verdict": "silent", "reason": "no group"}
    out = {"for": 0.0, "against": 0.0, "nf_for": 0, "nf_against": 0}
    for i in group["members"]:
        a = measure(cands[i]["poses"], poses, metric)
        if a is None:
            continue
        side = "for" if a["agree"] else "against"
        out[side] += weight(cands[i], {"field": field}, a["rotation_only"])
        if cands[i]["field"] != field:
            out[f"nf_{side}"] += 1
    out["verdict"] = (
        "confirms"
        if out["for"] > out["against"]
        else "challenges"
        if out["against"] > out["for"]
        else "silent"
    )
    m = measure((group["names"], group["C"], group["R"]), poses, metric)
    out["merged"] = None if m is None else record(m)
    return out
