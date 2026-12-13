# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""Prototype: small candidates from both fields, cross-checked where they
overlap (``SFMTOOL_SEED_POOL=1``; off by default).

1. :func:`walk_sets` covers the capture with overlapping sets of up to
   ``SET_SIZE`` images, each grown as a walk over the covisibility graph with
   pick-images' step rule applied between its members (no image order, no
   names), at most ``MAX_SETS`` of them.
2. The driver solves each set twice: a finite (near-field) candidate from the
   seed's probe and widen kept inside the set, and a rotation-only
   (far-field) fit on the same set relaxed up to the fill-in.
3. :func:`measure` compares two candidates on the images they share, and
   :func:`edges` does so for every overlapping pair; a pair agrees when it
   passes ``seed_cover``'s gate and the scale check (:func:`scale_ok`).
4. :func:`groups` grows groups of mutually consistent candidates in one merged
   frame and ranks them by weighted agreement (``WEIGHTS``: a near/far edge
   counts most), and :func:`verdict` reads an outside candidate (such as the
   seed's pick) against the best group's members by the same weights.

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
#: The scale check.  ``rho`` is the cosine between the two candidates' centred
#: shared centres after the best-fit rotation, which is also the least-squares
#: scale over the scale the two extents imply.  A pair whose centres do not
#: co-vary (rho near zero: one of them collapsed to a point, or the fit
#: shrank one onto the other's mean) does not agree, whatever its medians say.
MIN_RHO = 0.9
#: Groups grown per capture.
MAX_GROUPS = 4
#: The confirmation an agreeing edge carries, by the fields it joins: the log
#: of how much more often the pair agrees when both candidates are right than
#: when one is wrong, on the pick suite's ``pool`` run (near/far 21/37 against
#: 23/297, near/near 19/25 against 26/95, far/far 51/59 against 37/78),
#: scaled so a near/far edge counts 1.  Same-field candidates share their
#: field's bias, so their agreement is weaker evidence.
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
    ``SET_SIZE`` images or when no image may join.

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
    return np.sort(np.asarray(members, np.int64))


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


# ── Agreement ───────────────────────────────────────────────────────────────


def _rho(R_ref, C_ref, C_mem, Q):
    a = C_mem @ Q.T
    a, b = a - a.mean(0), C_ref - C_ref.mean(0)
    den = np.sqrt((a**2).sum() * (b**2).sum())
    return float((a * b).sum() / den) if den > 0 else 0.0


def measure(ref, mem):
    """``mem`` against ``ref`` (each ``(names, C, R)``) on their shared images,
    both ways, or None below ``MIN_SHARED``.

    The medians are the worse of the two directions (each is a fraction of
    its own reference's extent); ``Q, s, t`` take ``mem`` into ``ref``."""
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
        rho=_rho(ref[2][i], ref[1][i], mem[1][j], ab["Q"]),
    )
    out["agree_raw"] = bool(SC.passes(out))
    out["agree"] = bool(out["agree_raw"] and scale_ok(out))
    return out


def scale_ok(a):
    return a["s"] > 0 and a["rho"] >= MIN_RHO


def record(a):
    """A measurement without its transform, for the manifest."""
    return {k: v for k, v in a.items() if k not in ("Q", "t")}


def edges(cands):
    """Every pair of candidates sharing ``MIN_SHARED`` posed images.

    ``cands`` is a list of dicts with ``idx`` and ``poses``.  Returns
    ``{(i, j): measurement}`` over list positions ``i < j``."""
    out = {}
    for i in range(len(cands)):
        for j in range(i + 1, len(cands)):
            a = measure(cands[i]["poses"], cands[j]["poses"])
            if a is not None:
                out[(i, j)] = a
    return out


# ── Consensus ───────────────────────────────────────────────────────────────


def weight(a, b):
    """The confirmation an agreeing edge between candidates ``a`` and ``b``
    carries (``WEIGHTS``, by the two fields)."""
    return WEIGHTS["".join(sorted((a["field"][0], b["field"][0])))]


def support(cands, E, members):
    """A set of candidates' agreeing edges among themselves: the weighted sum
    (``score``) and the count per field pair (``fn`` for near/far, ``nn``,
    ``ff``)."""
    ms, out = set(members), {"score": 0.0, "fn": 0, "nn": 0, "ff": 0}
    for (i, j), a in E.items():
        if a["agree"] and i in ms and j in ms:
            k = "".join(sorted((cands[i]["field"][0], cands[j]["field"][0])))
            out[k] += 1
            out["score"] += WEIGHTS[k]
    out["score"] = round(out["score"], 3)
    return out


def groups(cands, E):
    """Groups of mutually consistent candidates, best first.

    A group starts from the free candidate with the largest weighted
    agreement (:func:`weight`) to the other free candidates and grows in one
    merged frame: the free candidate with the largest weighted agreement into
    the group (more new images breaking a tie) is gated against the merged
    poses (:func:`measure`, agreement and scale) and carried over when it
    passes, or set aside for this group when it does not.  A group needs two
    members.  Ranked by :func:`support` score, then distinct images.

    Each group is ``{"members", "accepted", "names", "C", "R", "owner",
    "support"}``, members as list positions, the root first."""
    nbr = {i: {} for i in range(len(cands))}
    for (i, j), a in E.items():
        if a["agree"]:
            w = weight(cands[i], cands[j])
            nbr[i][j] = nbr[j][i] = w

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


def verdict(group, cands, poses, field="near"):
    """An outside candidate of ``field`` (such as the seed's pick) read
    against a group.

    Each group member that shares ``MIN_SHARED`` images with it votes for it
    (agrees) or against it (does not), with the weight of the edge the two
    would make (``WEIGHTS``); the verdict is ``confirms`` or ``challenges``
    by the larger weighted vote and ``silent`` when no member overlaps or the
    votes tie.  The reading against the group's merged poses rides along."""
    if group is None:
        return {"verdict": "silent", "reason": "no group"}
    out = {"for": 0.0, "against": 0.0, "nf_for": 0, "nf_against": 0}
    for i in group["members"]:
        a = measure(cands[i]["poses"], poses)
        if a is None:
            continue
        w = weight(cands[i], {"field": field})
        side = "for" if a["agree"] else "against"
        out[side] += w
        if cands[i]["field"] != field:
            out[f"nf_{side}"] += 1
    out["verdict"] = (
        "confirms"
        if out["for"] > out["against"]
        else "challenges"
        if out["against"] > out["for"]
        else "silent"
    )
    m = measure((group["names"], group["C"], group["R"]), poses)
    out["merged"] = None if m is None else record(m)
    return out
