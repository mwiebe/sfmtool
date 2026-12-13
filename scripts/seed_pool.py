# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""Prototype: small candidates from both fields, cross-checked where they
overlap (``SFMTOOL_SEED_POOL=1``; off by default).

1. :func:`cover_sets` covers the capture with overlapping covisibility
   neighbourhoods of ``SET_SIZE`` images, read off the covisibility graph
   alone (no image order, no names), at most ``MAX_SETS`` of them.
2. The driver solves each set twice: a finite (near-field) candidate from the
   seed's probe and widen kept inside the set, and a rotation-only
   (far-field) fit on the same set relaxed up to the fill-in.
3. :func:`measure` compares two candidates on the images they share, and
   :func:`edges` does so for every overlapping pair; a pair agrees when it
   passes ``seed_cover``'s gate and the scale check (:func:`scale_ok`).
4. :func:`groups` grows groups of mutually consistent candidates in one merged
   frame, and :func:`verdict` reads an outside candidate (such as the seed's
   pick) against the best group.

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


def pool_on():
    """Whether the pool runs this session (``SFMTOOL_SEED_POOL``)."""
    return (os.environ.get("SFMTOOL_SEED_POOL", "0") or "0").strip() not in ("", "0")


def cover_sets(counts, size=SET_SIZE, cap=MAX_SETS):
    """Overlapping neighbourhoods covering the linked images.

    The first centre is the image with the largest summed link weight; each
    later set is ``seed_cover.frontier_neighbourhood`` of the images covered
    so far, so it overlaps them by construction.  When no frontier is left
    but linked images remain uncovered (a second component), the best-linked
    of them starts a new set.  Stops when every linked image is covered or at
    ``cap`` sets.  Returns ``(sets, n_linked)``."""
    counts = np.asarray(counts, np.int64)
    w = SC.links(counts)
    linked = w.sum(1) > 0
    covered = np.zeros(len(counts), bool)
    tried, sets = set(), []
    while len(sets) < cap and (linked & ~covered).any():
        nb = SC.frontier_neighbourhood(counts, covered, tried, size) if sets else None
        if nb is None:
            free = np.nonzero(linked & ~covered)[0]
            c = int(free[np.lexsort((free, -w[free].sum(1)))[0]])
            row = counts[c].copy()
            row[c] = 0
            near = np.nonzero(row)[0]
            near = near[np.lexsort((-row[near], w[c, near] == 0))]
            nb = c, np.concatenate([[c], near[: size - 1]]).astype(np.int64)
        c, g = nb
        tried.add(int(c))
        sets.append(np.sort(g))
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


def groups(cands, E):
    """Groups of mutually consistent candidates, best first.

    A group starts from the free candidate with the most agreeing edges and
    grows in one merged frame: the free candidate with the most agreeing
    edges into the group (more new images breaking a tie) is gated against
    the merged poses (:func:`measure`, agreement and scale) and carried over
    when it passes, or set aside for this group when it does not.  A group
    needs two members.  Ranked by distinct images, then agreeing edges inside.

    Each group is ``{"members", "accepted", "names", "C", "R", "owner",
    "n_edges"}``, members as list positions, the root first."""
    nbr = {i: set() for i in range(len(cands))}
    for (i, j), a in E.items():
        if a["agree"]:
            nbr[i].add(j)
            nbr[j].add(i)
    free = {i for i in nbr if nbr[i]}
    out = []
    while free and len(out) < MAX_GROUPS:
        root = min(
            free, key=lambda i: (-len(nbr[i] & free), -len(cands[i]["poses"][0]), i)
        )
        names, C, R = (list(cands[root]["poses"][0]), *cands[root]["poses"][1:])
        members, accepted, owner, skip = [root], [], [-1] * len(names), set()
        while True:
            pool = [i for i in free - set(members) - skip if nbr[i] & set(members)]
            if not pool:
                break
            have = set(names)
            i = min(
                pool,
                key=lambda i: (
                    -len(nbr[i] & set(members)),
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
        ms = set(members)
        out.append(
            dict(
                members=members,
                accepted=accepted,
                names=names,
                C=C,
                R=R,
                owner=owner,
                n_edges=sum(
                    1 for (i, j), a in E.items() if a["agree"] and i in ms and j in ms
                ),
            )
        )
    out.sort(key=lambda g: (-len(g["names"]), -g["n_edges"]))
    return out


def verdict(group, poses):
    """An outside candidate read against a group's merged poses:
    ``confirms`` (it agrees there), ``challenges`` (it overlaps and does not
    agree) or ``silent`` (fewer than ``MIN_SHARED`` shared images)."""
    if group is None:
        return {"verdict": "silent", "reason": "no group"}
    a = measure((group["names"], group["C"], group["R"]), poses)
    if a is None:
        return {"verdict": "silent"}
    return {"verdict": "confirms" if a["agree"] else "challenges", **record(a)}
