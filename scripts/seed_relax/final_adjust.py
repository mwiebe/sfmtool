# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""The last adjustment of a relaxed member: poses and points, in passes.

The adjustments between the fill-in's bands and after the hand-over are plain
solves over every observation, and they keep each point the bearing or the
position it was handed to them as.  Two things are therefore still wrong in the
state they leave: mismatched observations pull on the poses, and a point that
was marked a bearing while the poses were off holds them to a direction it does
not have.  This stage runs the adjustment in passes at its defaults, with the
free points crossing, so it sets the mismatches aside at the noise level it
measures and solves each point as a position or a bearing by its own
observations.  The LENS IS HELD.

It runs before the depth reading, which is what decides whether a position the
adjustment gave a point is one the member may state.

An observation set aside stays in the member.  It disagrees with this solve at
this noise level, which is a reading and not a refusal: the writer keeps it in
its track, the inlier fraction counts it as the miss it is, and a later
adjustment decides on it again.  A stuck image stays too, and the census names
it.  A POINT set aside was not solved with the poses it would be written beside,
and neither was a point seen once, which the passes do not read; both are
estimated again at those poses under the rules of the re-estimation, whose
cheirality prune is the one thing here that takes an observation out.
"""

from __future__ import annotations

import numpy as np

from . import fill, structure


def adjust_in_passes(mx, cam, state, tol_rad):
    """``(state, census)`` with the poses and the points adjusted in passes.

    The stage REFUSES, and hands the state back as it came, where the
    adjustment raises, where it ends degenerate, and where no residual is
    finite."""
    try:
        new, rec = fill.adjust_held(mx, cam, state, in_passes=True)
    except Exception as exc:  # noqa: BLE001 -- the state before it still stands
        return state, {"refused": f"{type(exc).__name__}: {exc}"}
    passes = rec["passes"]
    if passes["end"] == "degenerate":
        return state, {"refused": "the adjustment ended degenerate"}
    if not rec["resid_finite_frac"] > 0.0:
        return state, {"refused": "no finite residual"}

    was_inf = np.asarray(state["at_inf"], bool)
    now_inf = new["at_inf"]
    last = passes["passes"][-1]
    read = np.isin(new["clusters"], mx.obs_c[rec["rows"]])
    aside = read & (np.asarray(passes["inclusion"].points) != 0)
    census = {
        "end": passes["end"],
        "n_passes": len(passes["passes"]),
        "sigma_px": last["sigma_px"],
        "n_obs": rec["n_obs"],
        "n_obs_set_aside": int(
            np.count_nonzero(np.asarray(passes["inclusion"].observations))
        ),
        "n_points": int(read.sum()),
        "n_points_set_aside": int(aside.sum()),
        "n_to_position": int((was_inf & ~now_inf).sum()),
        "n_to_bearing": int((~was_inf & now_inf).sum()),
        "stuck_frames": [int(new["frames"][k]) for k in last["stuck"]],
    }
    unsolved = aside | ~read
    census["n_pruned_obs"] = 0
    if unsolved.any():
        new, census["n_pruned_obs"] = _estimate_again(mx, cam, new, unsolved, tol_rad)
    rows, slot_i, slot_c = structure.state_rows(mx, new)
    rot, cen = structure.centres_of(new)
    resid = structure.reprojection(
        cam, rot, cen, new["points"], new["at_inf"], mx.obs_uv[rows], slot_i, slot_c
    )
    fin = resid[np.isfinite(resid)]
    census["reproj_med_px"] = float(np.median(fin)) if len(fin) else None
    census["reproj_p90_px"] = float(np.percentile(fin, 90)) if len(fin) else None
    return new, census


def _estimate_again(mx, cam, state, which, tol_rad):
    """``(state, pruned)`` with the points ``which`` marks estimated at the
    state's own poses, under the rules every point is re-estimated by."""
    rows, slot_i, slot_c = structure.state_rows(mx, state)
    sel = which[slot_c]
    slot = np.cumsum(which) - 1
    pts, inf, _census, pruned = structure.estimate_points(
        cam,
        state["quats"],
        state["trans"],
        mx.obs_uv[rows[sel]],
        slot_i[sel],
        slot[slot_c[sel]],
        int(which.sum()),
        tol_rad,
        prune_behind=True,
    )
    state = dict(state)
    state["points"] = state["points"].copy()
    state["points"][which] = pts
    state["at_inf"] = state["at_inf"].copy()
    state["at_inf"][which] = inf
    return structure.with_pruned(state, rows[sel][pruned]), int(pruned.sum())


def final_adjust_stage(mx, cam, state, tol_rad, trace=None):
    """The stage as the pipeline runs it."""
    state, census = adjust_in_passes(mx, cam, state, tol_rad)
    if trace is not None:
        if census.get("refused"):
            trace(f"    final adjustment: refused ({census['refused']})")
        else:
            trace(
                f"    final adjustment: {census['end']} after "
                f"{census['n_passes']} passes, {census['n_obs_set_aside']} of "
                f"{census['n_obs']} observations and "
                f"{census['n_points_set_aside']} of {census['n_points']} points "
                f"set aside, reproj med {census['reproj_med_px']}"
            )
    return state, census
