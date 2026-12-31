# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""Experiment: rapid basin exploration from cluster patches.

The first stage of a divide-and-conquer bootstrap: from a workspace holding a
`*-clusters-patches.matches` file, find the camera basins the capture's
geometry supports as fast as possible, and commit every one of them.

  1. Coarse admission: the N widest clusters, stated as a POPULATION
     (`SFMTOOL_SEED_RUNG1`, default 3000, 0 = uncapped).  A feature wider
     than a repeating texture's period cannot alias to a false lattice
     offset, so this is the admission on which basin structure is legible.
  2. Pairwise focal vote, measured once over the FULL admission: wide-
     baseline image pairs each estimate a fundamental matrix (native RANSAC)
     and cast a Bougnoux focal vote; the median picks the BASIN -- no
     structure, so no bas-relief trap.  The same pool carries the
     equidistant-fisheye camera-model verdict.
  3. The hypothesis loop.  Each PASS explores one admitted selection:
     covisibility seed groups (parallax-gated: a video's most-covisible
     frames are its most static ones) -> affine ALS factorization +
     Tomasi-Kanade metric upgrade -> an 8-image core grown by P3P resection
     at a probe focal from the vote -> ladder-widen by far-first verified
     resections, with an optional photometric verification pass that un-poses
     junk rungs the geometric gates missed -> a fixed-focal scan across a
     vote-centred grid -> an iterated release under an anti-affine basin
     guard, and a b-spline radial correction on top of the released focal.
     EVERY distinct finalist of the pass commits.  The committed candidates'
     coverage claims order the complement queue the next pass explores; the
     loop ends when the complement is not a new admission, when a pass
     produces no reconstruction, or at the candidate budget.
  4. Far-field layers: a rotation-only sibling of each committed candidate
     and one of the whole capture, so the observations a finite pass cannot
     price are priced by the model that can -- bearing without range.  The
     relaxation rung then commits a finite sibling of each such layer.
  5. The evaluation battery measures every committed member and attaches
     the evidence to its manifest entry and its corpus record.

Run: pixi run -e dev python scripts/exp_fast_seed.py <workspace>

Writes `<workspace>/sfmr/candidate_solves/`: one release per committed member
plus a manifest carrying each member's record and evaluation block.  That
directory is the product -- the whole set, nothing discarded, no winner
stamped.
"""

import dataclasses
import itertools
import json
import os
import shutil
import sys
import time
from contextlib import contextmanager
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from sfmtool.geometry import (
    bundle_adjust_point_subset,
    bundle_adjust_point_subset_at_focals,
    count_observations_of_finite_points,
    factorize_affine,
    gather_image_correspondences,
    pose_inlier_fraction,
    resect_pose,
)
from sfmtool.reconstruction import select_point_subset_of_tracks

# The seed's ONE camera context lives in `seed_camera` (see the block comment
# below): the image size, the base model, the focal and any radial spline, and
# every camera built from them.  This script installs it and reads it through
# the same functions the writers do, so there is a single state to reason about.
# `seed_camera` imports nothing from here, so the dependency runs one way.
import seed_camera
import seed_cover
import seed_pool

WS = Path(sys.argv[1] if len(sys.argv) > 1 else "e_seoul_ws")
_T0 = time.perf_counter()
# The cluster SELECTION the exploration actually solves on: the derivation
# `load_clusters` admitted (reference/kept members, the coarse top-N cut,
# optional thinning restriction, span filter).  The hypothesis loop derives
# every complement admission from it.
_SEL_MATCHES = None
# The loader's own context (image table, admission span), so
# the hypothesis loop can repackage a derived selection exactly like the
# admission it came from.
_LOAD_CTX = {}

# BA row budget: each bundle adjustment keeps rows from at most MAX_CL
# clusters, at most OBS_PER_IMG per image, chosen by core's point subset
# (`row_budget`; specs/core/reconstruction/point-subset.md) among the
# posed images, in GLOBAL admission-rank order (member count descending, cluster-id
# tiebreak; the member count is the span, since a selection holds at most one
# member per image in a cluster).
# The global rank encodes the trusted quality order, whereas ranking by
# IN-WINDOW span promotes junk-dominated high-span prefixes.  Covisibility,
# factorization, resection, and triangulation are never budgeted — a capped
# working set starves the seed window (dino's high-span prefix is
# junk-dominated and a 2000-cluster load cap collapsed its factorization
# outright).  The admissions (SFMTOOL_SEED_RUNG1, and the per-group one) hold
# at most 3000 clusters by default, so at the defaults no working set exceeds
# MAX_CL and only the per-image cap binds.  When an admission is raised past
# MAX_CL, the budget follows core's rule: a cluster that cannot keep its
# minimum track under the per-image cap does not take a place in it.
MAX_CL = int(os.environ.get("SFMTOOL_MAX_CL", "3000"))
SCAN_CAP = int(os.environ.get("SFMTOOL_SCAN_CAP", "8"))  # core images per try
# The commit bar's kept-frame count: an outcome commits (and a committed
# hypothesis qualifies) on at least this many kept frames.  It sits ONE BELOW
# the core cap rather than at it: the probe grows a seed group to SCAN_CAP
# frames, so a bar equal to the cap fails on the first frame lost in growth,
# and on SeoulBull the probe focal's ordinary noise (258 vs 265 px) decided
# whether group 0-4 grew to 8 or 7 and so which group seeded the first
# candidate (specs/core/geometry/seed-hypothesis-loop-measurements.md).  8 is
# the bar the commit used before the cap was considered; it still applies
# when SFMTOOL_SCAN_CAP raises the cap past 9.
COMMIT_MIN_KEPT = min(8, SCAN_CAP - 1)
# RANSAC draws behind each pair's focal vote and each ray-space pair init's
# parallax and cheiral reading.  The pair reads the median of its draws, so a
# single draw's sample sequence does not decide a vote or a gauge pair: on
# SeoulBull one draw per pair moves the pooled vote between 251 and 323 px
# across seeds 0 to 9 of one unchanged file.
VOTE_DRAWS = max(1, int(os.environ.get("SFMTOOL_VOTE_DRAWS", "5")))
# Wide-baseline shell: after the covisibility-driven core, resect up to this
# many far images (widest viewpoint angles).  The focal is unobservable on a
# near-affine core — a sliver of a long orbit fits ANY focal at high inlier
# fraction (living-room: 86% inliers at f 45% off) — and the shell is what
# makes the scan discriminate and the released f converge.
SHELL = 6
# Per-image BA row cap (see MAX_CL): BA cost stays flat as the shell widens
# the image set.
OBS_PER_IMG = int(os.environ.get("SFMTOOL_OBS_PER_IMG", "250"))
# Anchor-cluster budget for the photometric verification pass.
N_ANCHORS = 400
# NEAR-STATIC GATE.  A probed core whose translation parallax is under this
# many degrees is rejected as a seed: a video's most-mutually-covisible frames
# are where the camera moved least, and such a core fits ANY focal at high
# inlier fraction while its depths are unusable (the affine-band study's
# bas-relief edge).  The gate is advisory in the attempt (a rejected seed is
# still finished when nothing else survives) and its verdict is RECORDED on the
# release, but it does not rank: the parallax of a seed says what its geometry
# could observe, not whether the solve that grew from it is right, and on
# 20250712_195736354 the class rule promoted the wrong attempt on exactly that
# confusion (a 0.71 deg seed grew the solve a human called good, and the
# 1.15 deg seed beside it grew the one they called bad).
NEAR_STATIC_DEG = 1.0

# Probe measurability gate.  A probe reports the inlier fraction of its own
# adjustment (`adjust_point_subset`); a window that measures at or near zero
# consensus is UNMEASURED, not good, and must not commit on parallax alone (an
# adjustment with too few rows to constrain anything, a degenerate window, a BA
# that never took a step).  Both bars are per-attempt, over the covisibility
# group chunks only (the rotation core is a different seed class and does not
# set the bar).
#   ABS is the standing floor: the lowest healthy committed probe on the fleet
#     is 40.5% (Daegu), so a near-zero consensus is never a real window.
#   REL kills a window measured far below its own attempt's siblings: 38.1%
#     against 85.0%/92.3% siblings (20250706_204855796), while healthy commits
#     sit at ratio 1.00 (Daegu) and 0.83 (vid2) of their attempt's max.
PROBE_GATE_ABS = 0.15
PROBE_GATE_REL = 0.5

# ── Camera-model escalation (specs/core/geometry/estimate-intrinsics.md) ─────
#
# The whole pipeline is pinhole-only.  Handed a fisheye capture it does not
# announce that; it degrades quietly (kerry: a center-out solve at 59% inliers
# that every per-image gate passes).  The vote kernel can arbitrate the camera
# MODEL, but only by paying for two self-consistency scans per pair per column,
# and a capture whose pinhole vote is strong has nothing for that arbitration to
# overturn.
#
# So the vote here is ONE `estimate_intrinsics` call under its AUTO column
# policy.  The kernel votes pinhole-only first, escalates to the camera-model
# columns exactly when that vote comes back weak, and hands back which weak-vote
# reasons fired (`escalation`), the verdict, whether the verdict is confirmed,
# and — when it escalated — the pinhole vote it screened on (`screening_vote`),
# which is where stage 1's own pinhole numbers come from.  The escalation
# disjunction, its four cut points and the fleet measurement behind them live in
# the kernel; this script reads the decision rather than restating it.
#
# VERDICT CONFIRMATION.  The arbitration's bare verdict is NOT trustworthy on
# its own: run unconditionally it returns SimpleFisheye on three
# rectilinear fleet captures (BadlandPanorama, 20240614_224244438,
# MossyRailing), and its certified-mass margin (1.08x-3.60x on those three)
# overlaps a true fisheye capture's (OmniTemple1, 1.46x), so no margin cut
# separates them.  What does separate them, with no threshold at all, is WHICH
# CELLS carry the equidistant column's evidence: all three false verdicts win
# on the epipolar cell with EXACTLY ZERO certified rotation-cell mass, while all
# four true fisheye captures earn mass in both cells (rotation-cell mass 4 / 26
# / 41 / 44).  That asymmetry is structural rather than lucky — the rotation
# cell fits a pure rotation of unit RAYS, which a wrong ray map cannot fake,
# whereas the epipolar cell's essentialness residual is a weaker statement a
# wrong map can partially satisfy.  The kernel owns that rule and reports it as
# `confirmed`; this script routes on it and nothing else.

# Canonical camera frame (-Z forward, +Y up) throughout; full-pixel
# observations; one shared camera with the principal point at the centre.  The
# image size lives with the rest of the camera context, in `seed_camera`;
# `capture_context` installs it and everything here reads it back from there.
# The capture's intrinsics estimate flows FUNCTIONALLY: `estimate_intrinsics`
# returns it, `route_camera_model` acts on it at the call site, and it rides on
# `Rung.intrinsics` for every later phase.  No module global carries it.


def elapsed():
    return time.perf_counter() - _T0


# ── Where the run spent its time ────────────────────────────────────────────
#
# THE PRODUCT STATES ITS OWN BREAKDOWN.  `write_candidate_solves` writes these
# buckets into the manifest head beside `elapsed_s`, so "which phase is the
# wall time" is a question the product answers rather than one a reader scrapes
# out of a log's timestamps.  Always on, with no switch to arm or to forget: a
# `perf_counter` pair per phase is not a cost any phase can feel, and a
# breakdown that only some runs carry is not a breakdown a fleet can compare.
#
# A bucket is a NAME, the wall time spent inside it and the number of times it
# was entered.  Buckets NEST -- the relaxation chain's `relax.*` stages run
# inside `relax_far_layers`, the adjustments they run sum inside them again
# under `relax.bundle_adjust`, `attach_blocks` runs inside `finish_evaluation`
# -- so the block is a breakdown to read down, not a partition to add up.
# `elapsed_s` remains the only total.
_TIMINGS = {}


def clear_timings():
    """Start the breakdown over.  `capture_context` calls this, so a driver
    that builds a second context in one process measures that run and not the
    sum of both."""
    _TIMINGS.clear()


def add_timing(name, seconds):
    """Add one measured call to the ``name`` bucket.

    The sink form, for a caller that already holds the duration -- notably the
    relaxation package, which reports its stages through
    ``seed_relax.timing``."""
    b = _TIMINGS.get(name)
    if b is None:
        _TIMINGS[name] = {"s": float(seconds), "n": 1}
    else:
        b["s"] += float(seconds)
        b["n"] += 1


@contextmanager
def timed(name):
    """Time what runs inside, under ``name``.

    Usable both ways round: ``with timed("claims"): ...`` for a phase written
    inline, and ``@timed("measure_members")`` on a function that IS a phase
    (a `contextmanager` doubles as a decorator, and rebuilds itself per call)."""
    t0 = time.perf_counter()
    try:
        yield
    finally:
        add_timing(name, time.perf_counter() - t0)


def timings_block():
    """The breakdown as the manifest states it: the widest bucket first,
    seconds rounded to milliseconds."""
    return {
        k: {"s": round(v["s"], 3), "n": int(v["n"])}
        for k, v in sorted(_TIMINGS.items(), key=lambda kv: -kv[1]["s"])
    }


# ── Fisheye seed camera context (scripts/notes-fisheye-seed.md, Phases 1-6) ──
#
# A per-run CAMERA CONTEXT — image size, radial chart, focal, spline
# coefficients — behind every camera the seed builds.  The model is a spline
# model from the first camera of the run, starting at zero knots, and a
# zero-knot spline is its chart's base map bit for bit; the default chart is the
# perspective one (SFMTOOL_PINHOLE), which is the code path this script has
# always run.
#
# THE CONTEXT IS ONE OBJECT, and it lives in ``seed_camera``: the stage-1 solve
# here and the writers there build their cameras out of the same state, so a
# model installed on one side cannot be missing from the other.  The names below
# are that module's own, re-exported so this script's callers (and the primitive
# gate) can reach them under either name.
#
# ROUTING.  A CONFIRMED equidistant verdict — the kernel's corroborated one,
# acted on in ``route_camera_model`` — installs the fisheye context, always.
#
# Nothing routes WITHOUT a confirmed verdict.  An unconfirmed
# verdict stays annotation-only exactly as before, and that is load-bearing
# rather than conservative: run unconditionally the arbitration claims three
# rectilinear fleet captures (see VERDICT CONFIRMATION above), and all three win
# on the epipolar cell with zero rotation-cell mass.  A capture with no verdict
# has no equidistant focal to build a context from at all.
#
# The fisheye chart is SFMTOOL_FISHEYE at zero knots — `theta = r/f`, one focal
# and a centred principal point, the exact analog of the perspective chart — at
# the verdict's EQUIDISTANT focal, which is a different quantity from the
# pinhole vote and not commensurable with it.  (Phase 1-2 carried the same map
# as SIMPLE_RADIAL_FISHEYE with k1 = 0 by hand; Phase 3a made it a native model
# with closed-form projection both ways and an analytic pixel Jacobian, so the
# native BA and pose refinement linearize analytically instead of
# central-differencing.)
#
# What Phase 1 buys: every geometric primitive here reaches its camera through
# ``make_cam``, so ``triangulate``, ``resect_verified``,
# ``pose_inlier_fraction`` and the native BA all become equidistant under the
# context, and the native kernels behind them are model-generic including at
# theta >= 90 deg (audited, with Rust tests).  Phase 2 replaced the
# pinhole-specific ESTIMATORS (affine factorization, pair parallax, rotation
# core) with ray-space equivalents, and Phase 3b the last one: the focal is
# scanned over an equidistant band and RELEASED, so the scan spread that orders
# the attempts and the scan-derived confidence flags apply to a
# fisheye capture exactly as they do to a pinhole one.

# The shared context's own accessors, re-exported: `set_camera_context` installs
# the base model and focal (and, from the finalization's spline rung, the
# coefficients), `camera_context` reads it back, `make_cam` builds the context
# camera, and `fisheye_stage1` asks whether the installed base is a fisheye one.
set_camera_context = seed_camera.set_camera_context
camera_context = seed_camera.camera_context
make_cam = seed_camera.make_cam
fisheye_stage1 = seed_camera.fisheye_stage1
# The one triangulation of the seed scripts, shared with the writers: clusters
# from their posed observations, or only the clusters still missing a point
# (``fill=``, core's ``triangulate_unplaced_points``).
triangulate = seed_camera.triangulate
# The growth loops below hold a pose as a rotation vector and core's growth
# steps (specs/core/geometry/growth-steps.md) take a WXYZ
# quaternion; this is the one conversion.
quaternions_wxyz = seed_camera.quaternions_wxyz

# ── Equidistant focal band (scripts/notes-fisheye-seed.md, Phase 3) ──────────
#
# Under `theta = r/f` the focal and the field of view are tied by
# `f = r_edge / theta_edge`, so a beyond-180-degree capture's plausible focals
# run well below the pinhole plausibility floor (0.3 x max(w, h)) — a 480 px
# sensor at 200 deg implies f ~ 137 px.  The band is the focal-vote kernel's
# own FOV-derived one (specs/core/geometry/focal-vote.md, Camera-Model Columns), reused
# verbatim so the scan cannot rank a focal the vote would not have scanned.
FISHEYE_BAND = (0.075, 3.0)
# Per-step ratio of the focal scan's lattice (SCAN_RATIO below), shared by the
# pinhole and the equidistant scan: one rung is a 15% step in focal, and the
# window of SCAN_POINTS rungs spans 1.15**4 = 1.75x.  Neither model's window is
# centred on its structure-free focal; it is the SCAN_POINTS rungs nearest it.
FISHEYE_SCAN_RATIO = 1.15
# The focal scan's LATTICE (specs/core/geometry/seed-hypothesis-loop.md, Focal
# scan): rungs ``max(w, h) * SCAN_RATIO**k`` for integer ``k``, one set per
# capture under either camera model.  A scan evaluates the SCAN_POINTS rungs
# nearest the structure-free focal, and when its peak sits at an end of that
# window it adds rungs past that end, up to SCAN_EXTEND_MAX on each side.
SCAN_RATIO = FISHEYE_SCAN_RATIO
SCAN_POINTS = 5
SCAN_EXTEND_MAX = 3
# Refit band margin (inlier fraction, 5 points): the rungs within it of the
# best coarse rung, and no more than SCAN_BAND_RUNGS rungs from it, are refit.
SCAN_TIE = 0.05
SCAN_BAND_RUNGS = 2
# Refit tie (inlier fraction, half a point, `SFMTOOL_REFIT_TIE`): the refits
# within it of the best refit tie, and the structure-free focal breaks that tie;
# a release step within it of the best fraction seen is kept.
REFIT_TIE = float(os.environ.get("SFMTOOL_REFIT_TIE", "0.005"))
# A release that leaves the scan basin and settles is kept when its inlier
# fraction exceeds the scan winner's, over the same rows, by more than this many
# standard errors of the winner's fraction (sqrt(p (1 - p) / rows)).  Over the
# fleet's replayed scans, the settled walks the rule refuses gained at most 2.3
# standard errors and those it keeps at least 3.1.
RELEASE_LEAVE_SIGMAS = 3.0
# Largest drop (inlier fraction, half a point) between consecutive scanned
# rungs that still counts as a monotonic rise for the `edge_scan` flag.
EDGE_SCAN_DROP = 0.005

# Floor on the structure-free vote's PRECISION BAND (log-focal), the band the
# finalization's arbitration reads (Phase 6, Item 2).  The band itself is the
# vote pool's own log-focal IQR — an instrument reporting its own dispersion,
# data-derived per capture rather than a constant.  A pool can be unanimous and
# still carry a systematic error, though, so the band never closes below the
# accuracy the column has been MEASURED to have: the equidistant column reads
# +2.06% / +1.93% against the two rig-calibrated captures' best-fit equidistant
# focals (KerryPark480 / KerryPark360), and on uncontaminated support a
# free-focal release lands within 0.7% of the vote (the coverage-complement
# experiment).  2% is the largest of those, i.e. the choice most permissive to
# the structure candidate.  On the pinhole branch the measured pool IQR runs
# 0.04-0.28, so the floor never binds there.
VOTE_BAND_FLOOR_LOG = float(np.log(1.02))

# Trim bar (px) on the rotation core's rotation-locked translation resection,
# measured in Phase 6, Item 3 (scripts/notes-fisheye-seed.md), and a
# per-resection trace of the residual distribution it trims.
RESECT_MAX_PX = 8.0
RESECT_TRACE = os.environ.get("SFMTOOL_RESECT_TRACE", "0") == "1"
# Survivor floor of that resection, read by the kernel on its final kept set
# rather than on every trim round, and the factor its one retry widens the
# trim gate by before an image is dropped from the skeleton
# (specs/core/geometry/rotation-locked-resection.md, Callers).
RESECT_MIN_INLIERS = 10
RESECT_RETRY_WIDEN = 2.0
# The retry's floor is relative to the observations the image offers: the
# share of them its translation must keep within the ordinary gate, and an
# absolute minimum of twice the two observations that determine a translation.
RESECT_RETRY_MIN_SHARE = 0.10
RESECT_RETRY_MIN_COUNT = 4


def resect_retry_floor(n_offered):
    """Fewest observations within ``RESECT_MAX_PX`` that accept the retry of
    an image offering ``n_offered`` observations: a tenth of them, and never
    fewer than ``RESECT_RETRY_MIN_COUNT``."""
    return max(RESECT_RETRY_MIN_COUNT, int(np.ceil(RESECT_RETRY_MIN_SHARE * n_offered)))


def fisheye_focal_band():
    """The FOV-derived plausible equidistant focal band `(lo, hi)` in px."""
    m = max(seed_camera._CAM_WH)
    return FISHEYE_BAND[0] * m, FISHEYE_BAND[1] * m


def focal_floor():
    """Absolute plausibility floor on a released focal, px — FOV-derived under
    an equidistant context, the pinhole band's 0.3 x max(w, h) otherwise."""
    if fisheye_stage1():
        return fisheye_focal_band()[0]
    return 0.3 * max(seed_camera._CAM_WH)


def scan_band():
    """The `(lo, hi)` px band the focal scan's lattice rungs lie in: the
    FOV-derived band under an equidistant context, the pinhole plausibility
    floor and no upper bound otherwise."""
    if fisheye_stage1():
        return fisheye_focal_band()
    return focal_floor(), np.inf


def lattice_focal(k):
    """Rung ``k`` of the focal scan's lattice, px: ``max(w, h) * 1.15**k``.

    The lattice is a property of the capture's image size alone, so every
    scan of a capture reads its focals off one set of rungs whatever the vote
    says; the vote only chooses which rungs are scanned."""
    return float(max(seed_camera._CAM_WH)) * SCAN_RATIO**k


def lattice_index(f):
    """Index of the lattice rung nearest ``f`` (nearest in log-focal)."""
    return int(
        np.round(np.log(f / float(max(seed_camera._CAM_WH))) / np.log(SCAN_RATIO))
    )


def lattice_window(f_center, n=SCAN_POINTS):
    """The ``n`` lattice rungs nearest ``f_center`` inside the scan band, in
    increasing focal.  A centre that moves by less than half a step from a
    rung moves no rung."""
    lo, hi = scan_band()
    k0 = lattice_index(f_center) - (n - 1) // 2
    while lattice_focal(k0) < lo:
        k0 += 1
    while lattice_focal(k0 + n - 1) > hi and lattice_focal(k0 - 1) >= lo:
        k0 -= 1
    return np.array([lattice_focal(k) for k in range(k0, k0 + n)])


def bootstrap_module():
    """``seed_camera`` with THIS run's workspace installed — the only way
    anything here reaches the seed writers.

    The workspace is the one piece of run state the module cannot derive: its
    own module-level default is the standalone ``sys.argv`` one, and the
    writers resolve every image name and `.sift` path against it.  The camera
    context needs no handover, because it is the same context this script
    installs and reads."""
    seed_camera.WS = WS
    return seed_camera


# ── Data loading ─────────────────────────────────────────────────────────────


def repackage_selection(sel_h, names, dims):
    """A cluster selection handle as the flat observation dict stage 1 solves
    on: one row per member, cluster ids dense in the handle's own numbering,
    plus the global admission rank (member count descending, cluster-id
    tiebreak; the member count is the span here, since a selection holds at
    most one member per image in a cluster).

    Every selection reaches the pipeline through here — the loader's initial
    admission and the hypothesis loop's coverage complements alike — so a
    complement is loaded exactly like the admission it was derived from.
    ``names``/``dims`` come from the file the chain started at: an id
    restriction never touches the image table, so every handle in the chain
    shares that image frame.
    """
    sizes = np.diff(np.asarray(sel_h.cluster_starts, dtype=np.int64))
    n_sel = len(sizes)
    # The admission rank is the selection's member-count rank
    # (specs/core/features/cluster-selection.md § "Orders").
    rank = sel_h.cluster_member_count_rank()
    # The backbone's own geometry (.matches v6), stored float32 and widened
    # here because everything downstream solves in float64.  The shape is the
    # member's ABSOLUTE affine shape S: the map from the detector's canonical
    # unit frame onto this member's image pixels.  Only the candidate battery
    # reads it; the geometry the seed solves on is the position, so no `.sift`
    # file is opened here at all.
    uv_raw = np.asarray(sel_h.member_positions(), dtype=np.float64)
    shapes_raw = np.asarray(sel_h.member_affine_shapes(), dtype=np.float64)
    obs_c = np.repeat(np.arange(n_sel, dtype=np.int64), sizes)
    # MEMBER ORDER IS FIXED HERE, by content: every stage downstream reads the
    # observation rows in the selection's canonical member order (the cluster's
    # reference member first, then by image index and keypoint position), so
    # the order the file lists a cluster's members in never reaches a solver.
    # A seed that read the file's order changed its candidates when only that
    # order changed (specs/core/geometry/seed-hypothesis-loop-measurements.md).
    perm = sel_h.canonical_member_order()
    uv_s = uv_raw[perm]
    shapes = shapes_raw[perm]
    out = {
        "names": names,
        "dims": dims,
        "obs_c": obs_c,
        # The selection keeps the file's own image table, so its member
        # image indexes are already in the loader's frame.
        "obs_i": np.asarray(sel_h.member_images, dtype=np.int64)[perm],
        "obs_f": np.asarray(sel_h.member_features, dtype=np.int64)[perm],
        "obs_uv": np.ascontiguousarray(uv_s),
        "adm_rank": rank,
        "cl_quality": np.asarray(sel_h.cluster_worst_consistency(), dtype=np.float64),
        "n_img": len(names),
        "n_cl": n_sel,
    }
    # The candidate battery's warp channel reads the member's ABSOLUTE shape S,
    # which is this same leading 2x2: two members of one cluster carry the
    # measured pixel-to-pixel warp `S_j S_i^-1` between their images.  Carried
    # here rather than re-parsed, so the battery costs the file no second read;
    # the rows are the observation rows, so it indexes exactly like `obs_uv`.
    out["obs_shape"] = np.ascontiguousarray(shapes, dtype=np.float64)
    return out


# ── Rung 1: alias-free basin exploration ────────────────────────────────────
#
# The seed does not have to answer the capture in one pass, and its first pass
# should not try to.  Rung 1 asks one question only: WHICH BASINS does this
# capture's geometry support?  It answers it on the coarsest clusters alone,
# and it stops before the photometric finalization.
#
# Coarse features are the alias-free evidence.  On a repeating scene texture --
# a tiled floor, a brick wall, a railing -- fine features match
# self-consistently at FALSE lattice offsets, and the aliased basin is
# internally clean and OUTNUMBERS the true one, so a pass that admits
# everything commits to the lie (20250906_211742965's tile-grid floor: the
# unfiltered run never found the floor-nearest basin at all; admitting only the
# clusters whose support is wider than the tile period surfaced it as
# hypothesis 1).  A feature wider than the period cannot alias that way, so the
# coarse admission is not a speed trick -- it is the only admission on which
# the basin structure is legible.
#
# The rung's OUTPUT IS THE HYPOTHESIS SET.  Every committed hypothesis is
# written and kept; the rank orders them for whatever runs next, but it
# discards nothing, because the set is worth more than a stamped winner: on
# this fleet the first-ranked candidate is unqualified far more often than the
# set is empty, and another member is repeatedly the one that explains the
# part of the capture the first cannot reach.  A rung that threw the
# alternatives away would be spending the coarse admission's whole point.
#
# N = 3000 is the fleet's SEEDABILITY floor, measured, not chosen: sweeping the
# fraction bars first showed a scene-scale threshold lets the kept population
# span 40x across a fleet (so "one bar" is not one working set), and sweeping
# counts then bracketed the floor -- N = 1000 seeded only 25 of 42 captures at
# 34.5% median focal error, N = 5000 seeded 42 of 42 at 5.0%, and the interior
# sweep put the knee at 3000.  That is a floor for FINDING THE BASIN, not for
# measuring the lens: metric anchoring wants far more evidence than 3000
# clusters carry, and it belongs to a later rung that starts from the basin
# this one hands it.
@dataclasses.dataclass
class Rung:
    """Everything rung 1 carries between its phases, in one object.

    The carrier of the pipeline, not a mode of it: the loader builds exactly
    one and hands it to every seam that needs a phase's state -- the coarse
    admission's population figures, the referee's full observation arrays, the
    group-local re-admission's pre-restriction handle and radii, the far-field
    and relaxed layers the evaluation battery reads, the staging directory the
    product is swapped in from, and the committed set itself.  Holding them in
    one value is what keeps the order the phases run in out of the contract.

    ``SFMTOOL_SEED_RUNG1=N`` tunes the coarse cluster budget (and, unless
    ``SFMTOOL_SEED_LOCAL_ADMISSION`` overrides it, the per-group one).  ``0``
    means uncapped.  There is no switch that removes the rung."""

    #: The cluster budget, capture-wide and (unless overridden) per group.
    n: int
    #: The per-group budget.  ``SFMTOOL_SEED_LOCAL_ADMISSION`` overrides it as a
    #: plain integer -- the only knob left, kept for the N_local sweep, which
    #: needs to move the group budget without moving the capture's.
    n_local: int
    #: The run's identity.  It lives in the manifest rather than in file names,
    #: so the product's paths are stable and a new run replaces it wholesale.
    stamp: str
    #: Where releases accumulate before the product is swapped into place.
    stage: Path
    # ── the global (stage A) admission, as the manifest reports it ──
    n_clusters_total: int = 0
    n_clusters_kept: int = 0
    min_kept_radius_px: float = 0.0
    # ── the referee's evidence: the FULL admission's observation arrays,
    # held only until the vote has read them ──
    vote_obs: tuple = ()
    vote_clusters: int = 0
    vote_observations: int = 0
    #: The capture's intrinsics estimate (`estimate_intrinsics`): the pinhole
    #: screening numbers, the camera-model verdict and, when confirmed, the
    #: fisheye block.  Starts as the neutral reading so the `SFMTOOL_F0` debug
    #: path (which skips the vote) leaves every consumer well-defined.
    intrinsics: dict = dataclasses.field(
        default_factory=lambda: {
            "focal_px": None,
            "n_pool": 0,
            "pool_spread": 0.0,
            "parallax_poverty": 0.0,
            "n_rotation": 0,
            "escalation": [],
            "camera_model": None,
            "confirmed": None,
            "fisheye": None,
            "eq_parallax_poverty": None,
            "eq_n_rotation": None,
        }
    )
    #: The same arrays, kept past the vote for the evaluation battery's
    #: two-view witness and released as soon as it has read them.  Empty
    #: whenever the battery is off, and whenever the coarse cut was a no-op
    #: (there the solve's own admission IS the full one).
    eval_obs: tuple = ()
    #: The committed FAR-FIELD layers' own arrays, in commit order, so the
    #: battery can measure a rotation-only member on its own model instead of
    #: recording it unmeasurable.  Each entry is what
    #: ``rotation_only_hypothesis`` handed back under ``_eval``.
    far_layers: list = dataclasses.field(default_factory=list)
    #: The RELAXED members committed off those layers, in commit order, so the
    #: battery measures each one on the finite channels its model now answers.
    #: Each entry is ``{"idx", "res", "result"}`` -- the manifest index, the
    #: committed ``res`` dict and the relaxation's own result.
    relaxed_layers: list = dataclasses.field(default_factory=list)
    # ── the pre-restriction handle and per-member radii the group-local
    # re-admission draws on ──
    handle: object = None
    m_cl: object = None
    m_img: object = None
    radius: object = None
    n_full: int = 0
    # ── the loader context a re-admission needs to repackage a selection ──
    min_span: int = 2
    names: tuple = ()
    dims: tuple = ()
    # ── exploration cost controls, both defaulting to the measured behaviour ──
    #: Photometric verification of a widened window: ``full`` localizes anchors
    #: in every posed view and un-poses the frames that keep too little support;
    #: ``skip`` trusts the geometric gates alone.  It decides which frames
    #: survive the widen, so changing it is content-changing by construction --
    #: but under the coarse rung it is measurably inert: the 42-entry fleet at
    #: N=3000 logged ZERO un-posing events (rung1-eval-c-20260823), and the
    #: four-entry A/B produced bit-equal products, while the verify was the
    #: rung's largest cost bucket (0.6-3.3s/entry).  Wide clusters give every
    #: widened frame ample photometric support; the check earns its cost on
    #: fine-feature rungs, so ``skip`` is the COARSE rung's default and the
    #: machinery stays for the rungs that need it.
    verify: str = "skip"
    # ── the committed set ──
    hypotheses: list = dataclasses.field(default_factory=list)
    # ── memoization across hypothesis explorations ──
    #
    # The complement exploration re-probes seed groups the first hypothesis
    # already probed, and the coverage claim it derives from does not touch what
    # a probe reads: the group's frames, the local re-admission over their
    # covisible neighbourhood, and the level's image restriction.  Given those
    # three, the whole factorize -> grow -> adjust chain is a deterministic
    # function of the matches file, so the second probe reproduces the first
    # number for number (measured on every arm-B and arm-C log).  Both memos are
    # keyed on exactly those three, so a hit is an identity rather than an
    # approximation.
    workset_memo: dict = dataclasses.field(default_factory=dict)
    probe_memo: dict = dataclasses.field(default_factory=dict)
    finish_memo: dict = dataclasses.field(default_factory=dict)
    memo_hits: int = 0

    def vote_admission(self, obs_c, obs_i, u):
        """The observations the pairwise focal vote is measured on: the FULL
        admission, since the coarse cut narrowed what the solve sees.

        The vote is the capture-level independent REFEREE
        (`specs/core/geometry/seed-hypothesis-loop.md`): it is measured once over the
        whole capture's pair graph, every hypothesis reads it rather than
        re-deriving one from its own restricted graph, and the arbitration
        measures each release against it.  A referee that reads only the
        evidence the contestants were given is not independent of them -- and
        the coarse restriction starves it hardest exactly where it matters,
        because dropping to a few thousand of a capture's clusters can leave
        too few surviving pairs to vote at all (six fleet entries returned NO
        vote under the rung's admission while voting perfectly well on the full
        one).

        Which clusters the SOLVE explores is a statement about what geometry to
        develop; it is not a statement about how much evidence the capture
        offers for its lens."""
        return self.vote_obs if self.vote_obs else (obs_c, obs_i, u)

    def local_admission(self, images):
        """The working admission for an attempt's IMAGE SET: the ``n_local``
        coarsest clusters carried by those images, as an ordinary derived
        selection.

        Coarseness is measured ON THOSE IMAGES (a cluster's widest member
        there), not capture-wide, so the ranking answers "what does this window
        see coarsely", which is the question the window's own solve depends on.
        Eligibility is the loader's span bar counted on the same images.

        The selection is derived from the PRE-restriction handle, so the group
        can reach clusters the global cut dropped -- that is the entire point.
        Its members are then the cluster's full member list, every image
        included, so the widen ladder still has structure to resect against
        wherever the admitted clusters are seen.

        Returns the repackaged observation dict (carrying ``local_admission``
        for the manifest), or None when the image set carries nothing."""
        on = np.isin(self.m_img, images)
        if not on.any():
            return None
        m_cl_on = self.m_cl[on]
        cnt = np.bincount(m_cl_on, minlength=self.n_full)
        r_loc = np.zeros(self.n_full)
        np.maximum.at(r_loc, m_cl_on, self.radius[on])
        elig = np.nonzero(cnt >= self.min_span)[0]
        if len(elig) < 2:
            return None
        # Radius descending, cluster id ascending among ties -- the same stable
        # ordering the global cut uses, so the two are one rule at two scopes.
        top = np.sort(elig[np.argsort(-r_loc[elig], kind="stable")[: self.n_local]])
        sel = self.handle.select_clusters(
            min_span=self.min_span, restrict_cluster_ids=[int(c) for c in top]
        )
        d = repackage_selection(sel, self.names, self.dims)
        d["local_admission"] = {
            "n_clusters": int(d["n_cl"]),
            "min_radius_px": float(r_loc[top].min()),
            "n_images": int(len(images)),
        }
        return d


# ── The 2-knot spline lens release ──────────────────────────────────────────
#
# A committed hypothesis ships a LENS, not just a focal.  The upstream
# radial-spline models (SFMTOOL_PINHOLE over the perspective chart,
# SFMTOOL_FISHEYE over the equidistant one) add a monotone cubic B-spline
# correction to the base model's radial coordinate before the focal scales it
# to pixels, with dimensionless coefficients on a center-anchored gauge, so
# `f` stays the central scale and the spline can only bend the map away from
# the axis.  TWO KNOTS is the point: this rung is a STARTING distortion
# correction handed to whatever refines the hypothesis later, not a lens fit.
#
# The pattern is the finalization's spline rung miniaturized: a control arm
# with the coefficients frozen at zero, a spline arm co-releasing f with them
# (the gauge means the spline cannot express a central-scale correction, so the
# two must move together), and keep-best against the control on median and
# peripheral reprojection.
#
# A REFUSAL SHIPS THE SPLINE MODEL WITH ZERO COEFFICIENTS.  A zero spline is
# the base map bit for bit -- projection, unprojection and pixel Jacobian alike
# -- so a refused hypothesis's structure is what it always was, while its
# camera record is one a later rung can release coefficients on with no model
# switch.  Falling back to the base MODEL NAME would close that door for
# nothing.
BSPLINE_KNOTS = 2
# Acceptance bars, taken from the finalization rung unchanged: the released arm
# may not be worse than the better of the control and the pre-rung state by
# more than 2% on either the median or the peripheral median, and may not lose
# valid observations.  Ratios rather than absolutes, because the two arms are
# the same observations under two lenses.
BSPLINE_GAIN_BAR = 1.02
# Headroom past the outermost observation for the spline's domain end, so the
# basis covers the field it was fitted on rather than ending inside it.
BSPLINE_DOMAIN_HEADROOM = 1.02
# The outer fraction of the OBSERVED radial distribution that counts as
# PERIPHERAL: the field where a radial correction can do anything, and where a
# lens error shows.  The finalization rung states this as a fixed 60 degrees of
# incidence, which is right for a fisheye and vacuous for a pinhole capture --
# 60 degrees is rho = 1.73, i.e. 1.73 x f in pixels, several times outside the
# frame of every pinhole entry measured here, so the mask selected nothing and
# the peripheral bar silently stopped being a bar at all.  A quantile of the
# field the capture actually imaged is the same statement without the
# assumption: it is the periphery of THIS lens, on either base.
BSPLINE_PERIPHERAL_Q = 0.75


def spline_scores(res, peripheral):
    """``(median residual, peripheral median, finite count)`` of one arm.

    The peripheral mask is fixed at the PRE-RUNG camera so every arm is scored
    on the same observations; a lens that improves the median by dropping the
    field it cannot model would otherwise score as an improvement."""
    fin = np.isfinite(res)
    med = float(np.median(res[fin])) if fin.any() else np.inf
    pf = fin & peripheral
    return med, (float(np.median(res[pf])) if pf.any() else np.nan), int(fin.sum())


def equivalent_focal(B, f_chart, coeffs, d_max, r_obs, f0):
    """The EQUIVALENT base focal of a composite map: the single ``f_eq`` with
    ``r = f_eq * d`` that best fits the released map over the OBSERVED radial
    distribution, least squares, ``f_eq = sum(r * d) / sum(d^2)``.

    This is the quantity hypotheses are compared on once coefficients exist,
    and the one commensurable with the capture-level vote.  The raw chart focal
    is not: under the center-anchored gauge `f` and the coefficients trade
    against each other, so two lenses with the same map can carry different
    `f`, and comparing those numbers compares parameterizations rather than
    optics."""
    cam = B.make_cam_bspline(f_chart, coeffs, d_max)
    dd = r_obs / f0
    th = B._theta_of_d(dd)
    rays = np.stack([np.sin(th), np.zeros_like(th), -np.cos(th)], axis=1)
    px = np.asarray(cam.ray_to_pixel_batch(np.ascontiguousarray(rays)))
    r_map = px[:, 0] - float(seed_camera._CAM_WH[0]) / 2.0
    ok = np.isfinite(r_map) & (dd > 0)
    if not ok.any():
        return float("nan")
    return float((r_map[ok] * dd[ok]).sum() / (dd[ok] ** 2).sum())


def spline_release(obs_c, obs_i, u, rvec, tvec, pts, f0, posed, rank_c):
    """The hypothesis's lens: a 2-knot spline arm against a spline-free
    control, keep-best.

    Both arms are the adjustment step under one row budget
    (``row_budget(posed, rank_c)``).  The spline's domain and the peripheral
    mask are read off the adjustment's observations before either arm runs, so
    those observations are selected here once, with the same budget: both arms
    are given exactly these rows.

    On ACCEPTANCE the arm's own poses and structure ship with its lens: they
    were solved under it, and a released map paired with structure triangulated
    under a different one is not a reconstruction.  On REFUSAL nothing is
    adopted and the coefficients are all zero, which is the base map bit for
    bit, so the release is what it would have been without this rung.

    Returns the lens record, or ``None`` where there is no domain to promote
    onto at all."""
    B = bootstrap_module()
    rows = row_budget(posed, rank_c)
    placed = np.flatnonzero(~np.isnan(pts[obs_c, 0]))
    live = placed[
        select_point_subset_of_tracks(
            *_step_indexes(obs_c[placed], obs_i[placed]), len(pts), len(posed), **rows
        )["keep_observation"]
    ]
    cx, cy = float(B._CAM_WH[0]) / 2.0, float(B._CAM_WH[1]) / 2.0
    r_obs = np.hypot(u[live][:, 0] - cx, u[live][:, 1] - cy)
    field_r = float(r_obs.max()) if r_obs.size else 0.0
    d_max = BSPLINE_DOMAIN_HEADROOM * field_r / f0
    if not (np.isfinite(d_max) and d_max > 0.0):
        return None
    zero = np.zeros(BSPLINE_KNOTS)
    peripheral = r_obs >= np.quantile(r_obs, BSPLINE_PERIPHERAL_Q)

    def arm(opt_bspline):
        # In passes: the state comes from the focal release and is near its
        # answer, and a lens solved over the mismatches the passes set aside
        # would bend to fit them.
        return adjust_point_subset(
            B.make_cam_bspline(f0, zero, d_max),
            obs_c,
            obs_i,
            u,
            rvec,
            tvec,
            pts,
            rows,
            opt_f=True,
            opt_distortion=opt_bspline,
            max_nfev=30,
        )

    # The CONTROL arm's own state, for the evolution corpus alone: the survey
    # scores both arms of the keep-best against ground truth, so the arm that
    # did not ship has to leave the function.  Unset off the corpus, so what a
    # production run carries is unchanged.
    control = {}

    def refused(reason, report, arm_out=None, **scores):
        """A refusal, WITH the arm it refused.

        The verdict is the zero spline the hypothesis ships, but the arm that
        lost is the evidence for the verdict, and a bar nobody can look behind
        is a bar nobody can revise.  So the refused arm travels with the
        refusal and is written beside the release."""
        rec = {
            "coeffs": zero,
            "d_max": d_max,
            "f_chart": f0,
            "f_eq": f0,
            "report": report,
            "accepted": False,
            "refused": {"reason": reason, "report": report, **scores},
        }
        if control:
            rec["control"] = control
        if arm_out is not None:
            rec["refused"].update(
                rvec=arm_out["rvec"],
                tvec=np.asarray(arm_out["translations"]),
                pts=np.asarray(arm_out["points"]),
            )
        return rec

    try:
        ctl, out = arm(False), arm(True)
    except Exception as exc:  # noqa: BLE001 — a lens rung never kills the run
        print(f"  spline rung FAILED ({type(exc).__name__}: {exc}); zero spline")
        return refused("failed", "the spline arm raised")
    if evo_on():
        control.update(
            f=float(ctl["focal"]),
            rvec=ctl["rvec"],
            tvec=np.asarray(ctl["translations"]),
            pts=np.asarray(ctl["points"]),
        )
    coeffs = np.asarray(out["bspline_coefficients"], dtype=np.float64)
    f_chart = float(out["focal"])
    f_eq = equivalent_focal(B, f_chart, coeffs, d_max, r_obs, f0)
    # The step returns a residual per observation; the scores and the
    # peripheral mask are over the adjusted rows, in their order.  A point the
    # passes of either arm set aside comes back unplaced, with no residual, so
    # both arms are scored over the rows of the points neither set aside: the
    # valid counts then differ only by the observations an arm's lens put
    # outside its domain or behind the camera, which is what the "domain"
    # verdict below reads.
    set_aside = np.union1d(
        ctl["passes"]["points_set_aside"], out["passes"]["points_set_aside"]
    )
    scored = ~np.isin(obs_c[live], set_aside)
    res_ctl = np.asarray(ctl["residual_norms"], dtype=np.float64)[live][scored]
    res_out = np.asarray(out["residual_norms"], dtype=np.float64)[live][scored]
    medc, perc, nfinc = spline_scores(res_ctl, peripheral[scored])
    med1, per1, nfin1 = spline_scores(res_out, peripheral[scored])
    report = (
        f"median {medc:.3f} -> {med1:.3f} px, peripheral {perc:.3f} -> "
        f"{per1:.3f} px, valid {nfinc} -> {nfin1}, f {f0:.1f} -> {f_chart:.1f} "
        f"chart / {f_eq:.1f} equivalent"
    )
    scores = {
        "camera": {
            "model": B.spline_model()[0],
            "params": {
                "focal_length": f_chart,
                B.spline_model()[1]: float(d_max),
                "coefficients": [float(c) for c in coeffs],
            },
        },
        "f_chart": f_chart,
        "f_equiv": None if not np.isfinite(f_eq) else f_eq,
        "median_before": medc,
        "median_after": med1,
        "peripheral_before": None if not np.isfinite(perc) else perc,
        "peripheral_after": None if not np.isfinite(per1) else per1,
        "valid_before": nfinc,
        "valid_after": nfin1,
    }
    # The composite map has to stay in the basin the scan committed to; the
    # spline's freedom is radial shape, not a second chance at focal.
    if not (np.isfinite(f_eq) and focal_floor() <= f_eq <= 1.15 * f0):
        print(f"  spline rung REFUSED (composite map outside the basin): {report}")
        return refused("basin", report, out, **scores)
    # Two distinct verdicts, kept apart because they mean different things: a
    # lens that fits no better, and a lens that fits better by pushing
    # observations out of its own domain.
    if nfin1 < nfinc:
        print(f"  spline rung REFUSED (lost valid observations): {report}")
        return refused("domain", report, out, **scores)
    if med1 > BSPLINE_GAIN_BAR * medc or (
        np.isfinite(perc) and np.isfinite(per1) and per1 > BSPLINE_GAIN_BAR * perc
    ):
        print(f"  spline rung REFUSED (no gain): {report}")
        return refused("no_gain", report, out, **scores)
    print(f"  spline rung: {report}")
    print(f"  spline coefficients: {np.array2string(coeffs, precision=6)}")
    return {
        "coeffs": coeffs,
        "d_max": d_max,
        "f_chart": f_chart,
        "f_eq": f_eq,
        "report": report,
        "accepted": True,
        # The corpus's copies of the two arms' scores and of the arm that lost.
        **({"scores": scores, "control": control} if evo_on() else {}),
        "rvec": out["rvec"],
        "tvec": np.asarray(out["translations"]),
        "pts": np.asarray(out["points"]),
        # Inliers under 2 px over the posed set's inlier denominator.
        "inl": float(out["inlier_fraction"]),
    }


def copy_probe(cand):
    """A private copy of a probe outcome ``(inl, par, rvec, tvec, pts, posed,
    med_inl)``.

    The stages downstream of a probe MUTATE its arrays in place -- the widen
    ladder poses its first rung's image in `rvec`, `tvec` and `posed`, and the
    photometric verify un-poses frames -- so a
    memoized probe is stored and returned as copies.  Handing out the stored
    arrays would let the first use rewrite what the second one reads."""
    inl, par, rvec, tvec, pts, posed, med_inl = cand
    return (inl, par, rvec.copy(), tvec.copy(), pts.copy(), posed.copy(), med_inl)


#: The coarse cluster budget when ``SFMTOOL_SEED_RUNG1`` says nothing.  It is
#: the fleet's measured seedability floor (see the `Rung` preamble).
RUNG1_DEFAULT_N = 3000


def rung1_n():
    """The coarse cluster budget (``SFMTOOL_SEED_RUNG1``).

    Unset, empty or unreadable it is ``RUNG1_DEFAULT_N``.  An explicit ``0``
    means UNCAPPED -- the coarse admission keeps every cluster.  The variable
    tunes the budget and nothing else: it cannot turn the rung off, because
    the rung IS the pipeline."""
    raw = os.environ.get("SFMTOOL_SEED_RUNG1", "")
    if not raw:
        return RUNG1_DEFAULT_N
    try:
        return max(int(raw), 0)
    except ValueError:
        return RUNG1_DEFAULT_N


def make_rung(handle, m_cl, m_img, radius, n_full, names, dims, min_span):
    """Build the run's `Rung`, staging directory included.

    The staging directory is emptied on creation: a previous run that died
    between writing a release and swapping the product in leaves one behind, and
    it is scratch, never evidence."""
    from datetime import datetime

    # An explicit budget of 0 is UNCAPPED: the budget becomes the whole
    # population, so the coarse cut takes its no-op branch and the group-local
    # re-admission ranks over everything the capture holds.
    n = rung1_n() or n_full
    try:
        override = int(os.environ.get("SFMTOOL_SEED_LOCAL_ADMISSION", "0") or 0)
    except ValueError:
        override = 0
    stage = WS / "sfmr" / "candidate_solves.partial"
    if stage.exists():
        shutil.rmtree(stage, ignore_errors=True)
    stage.mkdir(parents=True, exist_ok=True)
    return Rung(
        n=n,
        n_local=override if override > 0 else n,
        stamp=os.environ.get("SFMTOOL_ROUND_STAMP")
        or datetime.now().strftime("%Y%m%dT%H%M"),
        stage=stage,
        handle=handle,
        m_cl=m_cl,
        m_img=m_img,
        radius=radius,
        n_full=n_full,
        min_span=min_span,
        names=names,
        dims=dims,
    )


@timed("load_clusters")
def load_clusters():
    """Flat observation arrays of every usable cluster, plus each cluster's
    global admission rank (member count descending, cluster-id tiebreak; the
    member count is the cluster's span here) — the quality ordering the per-BA
    row budget truncates against.

    Everything geometric comes off the stored affines: the last column is the
    member's absolute keypoint position (.matches v4+) and the leading 2x2 its
    absolute affine shape (v5), whose column norms give the member's feature
    extent -- so no `.sift` file is read here at all.  Admission
    (reference/kept members, span filter) runs as the matches-format crate's
    ``select_clusters`` derivation.
    """
    from sfmtool.fileio import MatchesFile

    patches = sorted(WS.glob("matches/*-clusters-patches.matches"))
    mfile = MatchesFile(patches[0])
    names = list(mfile.image_names)
    dims = [(int(w), int(h)) for w, h in np.asarray(mfile.image_dims)]

    min_span = 2

    # Native admission: the matches-format select_clusters derivation is
    # exactly this loader's predicate (drop unrefinable clusters, keep
    # reference/kept members on selected images, span-filter), with
    # cluster and member order preserved.  The selected file keeps at
    # most one reference/kept member per (cluster, image), so each
    # cluster's span IS its member count.
    sel_h = mfile.select_clusters(min_span=min_span)

    # THE COARSE ADMISSION, armed by the rung alone.  On a repeating scene
    # texture -- a tiled floor -- fine features match self-consistently at FALSE
    # lattice offsets: the aliased basin is internally clean and outnumbers the
    # true one, so attempt selection commits to it.  A feature whose support is
    # wider than the tile period cannot alias that way, so restricting stage 1
    # to the coarse clusters buys an unaliased basin before any commitment.
    #
    # The radius is read off the stored affines (no `.sift` read): the leading
    # 2x2 is the member's absolute shape S, whose two column norms average to
    # the detector's affine SCALE.  The patch half-extent in image pixels is
    # `refine_radius x scale`.  ANY member over the bar qualifies the cluster: a coarse
    # feature seen coarsely once is a coarse feature, and the cluster's other
    # members are its own matches, not independent evidence.
    #
    # The bar is stated as a POPULATION (keep the N coarsest), not as a
    # threshold.  The scene-scale forms this replaced (a pixel bar and a
    # fraction-of-frame bar) let the kept population span two orders of
    # magnitude across a fleet, which means runs at "one bar" were never one
    # working set; they were the instruments of the sweep that found N, and the
    # sweep is done.
    shp_s = np.asarray(sel_h.member_affine_shapes(), dtype=np.float64)
    radius = (
        0.5
        * float(mfile.refine_radius)
        * (
            np.linalg.norm(shp_s[:, :, 0], axis=1)
            + np.linalg.norm(shp_s[:, :, 1], axis=1)
        )
    )
    starts_s = np.asarray(sel_h.cluster_starts, dtype=np.int64)
    m_cl = np.repeat(np.arange(len(starts_s) - 1, dtype=np.int64), np.diff(starts_s))
    m_img = np.asarray(sel_h.member_images, dtype=np.int64)
    n_before = len(starts_s) - 1
    # The cluster's own coarseness: its widest member.
    cl_radius = np.zeros(n_before)
    np.maximum.at(cl_radius, m_cl, radius)
    # The rung carries the UNRESTRICTED handle and these radii, because two
    # of its phases read them: the referee reads the full observation arrays
    # (the vote must not shrink with the solve's working set), and a
    # group-local re-admission re-derives the coarse population over its own
    # images out of the whole capture rather than out of stage A's survivors
    # (which could only ever narrow it further).
    rung = make_rung(
        sel_h,
        m_cl,
        m_img,
        radius,
        n_before,
        names,
        dims,
        min_span,
    )
    rung.n_clusters_total = n_before
    rung.vote_clusters = n_before
    print(
        f"group-local admission armed: top {rung.n_local} per attempt image "
        f"set, drawn from {n_before} clusters"
    )
    if rung.n >= n_before:
        # Nothing to drop: the whole admission IS the top N.  Skip the
        # re-selection entirely so the handle stays the one an unfiltered
        # run would carry, bit for bit.
        rung.n_clusters_kept = n_before
        rung.min_kept_radius_px = float(cl_radius.min())
        print(
            f"coarse admission: top {rung.n} -> kept {n_before}/{n_before} "
            f"(min radius in kept set: {cl_radius.min():.1f} px) "
            f"[no-op: N >= cluster count]"
        )
    else:
        # Radius descending, cluster id ascending among ties: a stable sort
        # of the negated radii is exactly that, so the kept set is a
        # function of the file and N alone.
        keep = np.sort(np.argsort(-cl_radius, kind="stable")[: rung.n])
        # The referee's arrays in the same canonical member order every
        # repackaged selection carries (the cluster column is unchanged by it).
        pos_v = np.asarray(sel_h.member_positions(), dtype=np.float64)
        perm_v = sel_h.canonical_member_order()
        rung.vote_obs = (
            m_cl,
            m_img[perm_v],
            np.ascontiguousarray(pos_v[perm_v]),
        )
        # Restrict the HANDLE, not the file: `restrict_cluster_ids` names
        # ids of the file it is called on, and the radii above are in
        # `sel_h`'s own dense numbering.  Re-selecting also re-runs the full
        # admission derivation, so the narrowed handle is an ordinary
        # selection that the hypothesis loop reads exactly like the
        # unrestricted one.
        sel_h = sel_h.select_clusters(
            min_span=min_span, restrict_cluster_ids=[int(c) for c in keep]
        )
        n_kept = len(np.asarray(sel_h.cluster_starts)) - 1
        rung.n_clusters_kept = n_kept
        rung.min_kept_radius_px = float(cl_radius[keep].min())
        print(
            f"coarse admission: top {rung.n} -> kept {n_kept}/{n_before} "
            f"(min radius in kept set: {cl_radius[keep].min():.1f} px)"
        )

    # The selection the exploration solves on: every cluster id a candidate
    # produces is an id in it, and the hypothesis loop derives its complements
    # FROM this handle.
    global _SEL_MATCHES, _LOAD_CTX
    _SEL_MATCHES = sel_h
    _LOAD_CTX = {
        "names": names,
        "dims": dims,
        # The capture's match graph, by the path this loader actually opened:
        # a stage that needs the pair rows behind a member's observations reads
        # the file the pipeline solved from rather than looking for one.
        "matches_path": Path(patches[0]),
        "min_span": min_span,
    }
    return repackage_selection(sel_h, names, dims), rung


# ── Pairwise focal vote (Bougnoux + rotation self-calibration) ───────────────
#
# Each image pair casts an independent focal vote through whichever estimator
# its geometry supports (native kernel, `sfmtool-core`): parallax-rich pairs
# vote Bougnoux (fundamental-matrix RANSAC on the pair's cluster
# correspondences, principal point at the centre); rotation-dominated pairs
# vote by self-calibration from the conjugate homography K·R·K⁻¹ that
# explains them.  Each family is degenerate on the other's pairs.  The
# families pool into one log-space median unless their medians disagree
# beyond 0.25 log-focal (majority family then stands alone).  The pooled
# median is a consensus that needs NO
# reconstruction — immune to the bas-relief warp that traps every
# structure-based estimate on hard captures (swivel-chair, dino-ledge: votes
# within 5% where the full pipeline sat 17-84% off).  It is coarse (-10..+5%
# observed), so it picks the BASIN: the probe focal and the scan grid centre.
# Structure-based release does the refinement.


def _fill_verdict(out, est):
    """Fill ``out`` with the kernel's escalated camera-model verdict.

    Called only when ``estimate_intrinsics``'s AUTO policy found the
    pinhole-only vote weak.  Pure reporting: it prints the arbitration
    transcript and, when the verdict is corroborated, attaches the
    confirmed-verdict block (``out["fisheye"]``) with the winning column's own
    parallax diagnostics beside it for ``route_camera_model`` to swap in.
    Nothing here routes or records.

    The CONFIRMATION rule: a verdict is attached only when the equidistant
    column carries certified rotation-cell mass.  Run unconditionally the
    bare verdict claims three rectilinear fleet captures, and all three win
    on the epipolar cell alone (see VERDICT CONFIRMATION above).  An
    unconfirmed verdict is annotation-only, so a wrong verdict still costs at
    most a wrong label."""
    # The escalated vote table.  The verdict fields are read off `est`; the
    # per-column masses and spreads the annotation and the transcript state are
    # only in the table, so they are read there.
    two = est["vote"]
    cols = {c["camera_model"]: c for c in two["columns"]}
    ph, eq = cols.get("Pinhole", {}), cols.get("SimpleFisheye", {})
    m_p, m_e = int(ph.get("n_informative", 0)), int(eq.get("n_informative", 0))
    m_epi = int(eq.get("n_informative_epipolar", 0))
    m_rot = int(eq.get("n_informative_rotation", 0))
    lo, hi = min(m_p, m_e), max(m_p, m_e)
    margin = (hi / lo) if lo else float("inf") if hi else float("nan")
    eq_focal = eq.get("focal_px")
    print(
        f"  camera-model arbitration: verdict {est['camera_model']}, "
        f"certified model-informative mass pinhole {m_p} / equidistant {m_e} "
        f"(margin {margin:.2f}x, equidistant cells epipolar {m_epi} / "
        f"rotation {m_rot}), equidistant focal "
        f"{'none' if eq_focal is None else f'{eq_focal:.1f}'} px over "
        f"{eq.get('n_pool', 0)} votes at log-focal IQR "
        f"{float(eq.get('pool_spread') or 0.0):.4f}"
    )
    if est["camera_model"] != "SimpleFisheye":
        return
    if est["confirmed"] is not True:
        # Verdict NOT corroborated by the rotation cell — the false-positive
        # signature.  Report it and leave the run unannotated.
        print(
            "  camera-model verdict NOT confirmed: the equidistant column's "
            f"evidence is single-cell (epipolar {m_epi}, rotation {m_rot}); a "
            "capture this pipeline genuinely cannot model earns mass in both. "
            "Treating the capture as pinhole."
        )
        return
    # The verdict's own focal, from the kernel.  It is the equidistant column's
    # consensus (that column won), which is why the arbitration line above and
    # this block carry the same number.
    f_eq = est["focal_px"]
    out["fisheye"] = {
        "focal_px": f_eq,
        "margin": margin,
        "mass_pinhole": m_p,
        "mass_equidistant": m_e,
        "mass_epipolar": m_epi,
        "mass_rotation": m_rot,
        # The equidistant column's own log-focal IQR — how tightly the pairwise
        # evidence pins the focal WITHOUT any structure.  The finalization's
        # vote-vs-structure arbitration reads it as the vote's precision band
        # (see `vote_band` in run_pipeline).
        "pool_spread": float(eq.get("pool_spread") or 0.0),
        "trigger": ",".join(out["escalation"]),
    }
    # The winning column's parallax diagnostics, staged for the routing swap:
    # `parallax_poverty` is the median rotation/essential consensus ratio, and
    # the pinhole column's version of it is measured through a ray map this
    # capture does not obey.  The equidistant column measured the same
    # quantity correctly.
    out["eq_parallax_poverty"] = float(eq.get("parallax_poverty") or 0.0)
    out["eq_n_rotation"] = int(eq.get("n_rotation") or 0)


def route_camera_model(vote):
    """Route on a confirmed equidistant verdict — the one place the intrinsics
    estimate becomes capture state.

    A CONFIRMED SimpleFisheye verdict ROUTES: it installs the
    equidistant camera context, so stage 1 and the finalization solve the map
    the capture actually obeys instead of a pinhole approximation of it, and
    it swaps ``vote``'s parallax diagnostics to the winning column's.  No
    confirmed verdict is a no-op.

    An equidistant focal is not a pinhole focal.  It parameterizes
    `theta = r/f`, not `r = f*tan(theta)`; the two agree only near the axis
    and diverge without bound at the periphery (kerry: equidistant 138 px
    against a pinhole vote of 144 px).  A routed capture therefore does not
    keep the pinhole vote as a fallback anywhere — the probe, the scan grid,
    the divergence guard and the finalization's arbitration all read the
    verdict's own equidistant focal instead.  Handing the equidistant number
    to a pinhole probe would still be a units error; what changed is that
    the probe is no longer a pinhole one."""
    fs = vote["fisheye"]
    if fs is None:
        return
    f_eq = fs["focal_px"]
    pin_txt = "none" if vote["focal_px"] is None else f"{vote['focal_px']:.1f} px"
    eq_txt = "none" if f_eq is None else f"{f_eq:.1f} px"
    detected = (
        "FISHEYE DETECTED: the capture arbitrates to an equidistant-fisheye "
        f"model, corroborated by both cells (f_equidistant ~ {eq_txt} vs the "
        f"pinhole vote {pin_txt})."
    )
    # Routing.  The confirmed verdict routes; a verdict with no equidistant
    # focal has nothing to route to, so the run stays pinhole and says so.
    if f_eq is None:
        why_not = "the confirmed verdict carries no equidistant focal"
        print(
            f"{detected}  NOT ROUTED ({why_not}): the seed solve proceeds on "
            "the pinhole vote and will degrade gracefully (center-out), which "
            "is a KNOWN outcome rather than a silent one.  Do not read the "
            "released focal as a lens calibration."
        )
        return
    print(detected)
    set_camera_context("SFMTOOL_FISHEYE", f_eq)
    # The parallax diagnostics that steer stage 1's seed-class choice must be
    # read off the WINNING column (`_fill_verdict` staged them); the swap is
    # part of the routing, so an unrouted verdict keeps the pinhole reading.
    vote["parallax_poverty"] = float(vote["eq_parallax_poverty"])
    vote["n_rotation"] = int(vote["eq_n_rotation"])
    print(
        "  ROUTED to the fisheye seed: camera context -> SFMTOOL_FISHEYE "
        f"at the equidistant focal {f_eq:.1f} px.  Stage 1 now runs "
        "its ray-space seed (Phase 2): ray-space two-view pair init instead "
        "of the affine factorization, ray parallax, a ray-rotation far-field "
        "core, the equidistant scan grid about this value, and the "
        "free-focal release under the scan-basin guard.  Column diagnostics: "
        f"parallax-poverty {vote['parallax_poverty']:.2f}, "
        f"rotation votes {vote['n_rotation']}."
    )


def estimate_intrinsics(obs_c, obs_i, u):
    """The capture's structure-free intrinsics estimate: pinhole focal AND
    camera-model verdict, returned as one value the pipeline flows through.

    The call is the core ``estimate_intrinsics`` kernel under its AUTO column
    policy (specs/core/geometry/estimate-intrinsics.md): Bougnoux votes from
    parallax-rich pairs, rotation-self-calibration votes from
    rotation-dominated pairs, pooled into one log-space median
    (specs/core/geometry/focal-vote.md), escalating to the two-column
    camera-model arbitration itself when that vote comes back weak.

    Pure measurement: prints the transcript, returns the reading, and neither
    routes nor records — routing is ``route_camera_model``, applied by the
    caller, and the value rides on ``Rung.intrinsics`` for the later phases.
    ``focal_px`` / ``n_pool`` / ``pool_spread`` / ``parallax_poverty`` /
    ``n_rotation`` are the PINHOLE numbers (an escalated result reports the
    winning column at the top level, so they are read off the screening
    vote); ``fisheye`` is the CONFIRMED equidistant verdict block, else
    None."""
    from sfmtool import geometry

    w, h = seed_camera._CAM_WH
    # The kernel takes the cluster-grouped (CSR) form the .matches backbone
    # stores; the working arrays here are member-parallel, and `obs_c` is
    # nondecreasing by construction, so one searchsorted is the exact index.
    n_cl = int(obs_c[-1]) + 1 if len(obs_c) else 0
    starts = np.searchsorted(obs_c, np.arange(n_cl + 1, dtype=obs_c.dtype))
    est = geometry.estimate_intrinsics(
        np.ascontiguousarray(starts, dtype=np.uint32),
        np.ascontiguousarray(obs_i, dtype=np.uint32),
        np.ascontiguousarray(u, dtype=np.float64),
        int(w),
        int(h),
        seed=0,
        draws=VOTE_DRAWS,
        columns="auto",
    )
    # Stage 1's own pinhole numbers: the vote the kernel screened on when it
    # escalated, and the only vote it ran when it did not.
    res = est["screening_vote"] or est["vote"]
    out = {
        "focal_px": None if res["focal_px"] is None else float(res["focal_px"]),
        "n_pool": int(res["n_pool"]),
        # The pinhole vote pool's own log-focal IQR — the structure-free
        # measurement's dispersion, read as the vote's PRECISION BAND by the
        # finalization's arbitration (see `vote_band` in run_pipeline).
        "pool_spread": float(res["pool_spread"] or 0.0),
        "parallax_poverty": float(res["parallax_poverty"]),
        "n_rotation": int(res["n_rotation"]),
        "escalation": list(est["escalation"] or []),
        "camera_model": est["camera_model"],
        "confirmed": est["confirmed"],
        "fisheye": None,
        "eq_parallax_poverty": None,
        "eq_n_rotation": None,
    }
    if res["epipolar_focal_px"] is not None and res["rotation_focal_px"] is not None:
        print(
            f"  vote split: epipolar {res['epipolar_focal_px']:.0f} "
            f"({res['n_epipolar']} pair votes), "
            f"rotation {res['rotation_focal_px']:.0f} "
            f"({res['n_rotation']} pair votes), pool {res['n_pool']}, "
            f"parallax-poverty {out['parallax_poverty']:.2f}"
        )
    print(
        f"  vote pool: {res['n_pool']} votes, log-focal IQR "
        f"{out['pool_spread']:.4f} (the vote's own precision)"
    )
    if out["escalation"]:
        print(
            f"  low-confidence pinhole vote ({','.join(out['escalation'])}): "
            f"escalating to the camera-model columns"
        )
        _fill_verdict(out, est)
    return out


def rotation_core(o_c, o_i, o_u, nw, n_cl, f0):
    """Core hypothesis from the native far-field rotation initializer, or None.

    Thin wrapper over ``sfmtool.geometry.rotation_init``
    (specs/core/geometry/rotation-init.md): far-field conjugate homographies fix a
    rotation skeleton (spanning tree + chordal-mean averaging), the near
    field seeds the baseline and structure, translation grows by
    rotation-locked resection, and the finishing adjustment models the far
    field at infinity (which is what keeps the scale gauge from collapsing
    the core to a panorama).  Adapts the kernel's posed-subset dict to
    grow_to_cap's per-hypothesis candidate tuple.
    """
    from sfmtool.geometry import rotation_init

    w, h = seed_camera._CAM_WH
    res = rotation_init(
        np.ascontiguousarray(o_c, dtype=np.uint32),
        np.ascontiguousarray(o_i, dtype=np.uint32),
        np.ascontiguousarray(o_u, dtype=np.float64),
        int(w),
        int(h),
        float(f0),
        seed=0,
        min_images=SCAN_CAP,
        max_images=min(nw, SCAN_CAP + 6),
    )
    if res["outcome"] != "posed":
        return None
    posed_idx = np.asarray(res["image_indexes"], dtype=np.int64)
    if len(posed_idx) < 3:
        return None
    quats = np.asarray(res["quaternions_wxyz"], dtype=np.float64)
    trans = np.asarray(res["translations"], dtype=np.float64)
    frac = np.asarray(res["inlier_fractions"], dtype=np.float64)
    rvec = np.zeros((nw, 3))
    tv_arr = np.zeros((nw, 3))
    rvec[posed_idx] = Rotation.from_quat(quats[:, [1, 2, 3, 0]]).as_rotvec()
    tv_arr[posed_idx] = trans
    # Every finite row is read as a point, the rows `point_at_infinity` marks
    # (unit world-frame directions) included, as this wrapper always has.
    pts = np.asarray(res["points"], dtype=np.float64)
    if len(pts) < n_cl:
        pad = np.full((n_cl - len(pts), 3), np.nan)
        pts = np.vstack([pts, pad])
    pm = np.zeros(nw, bool)
    pm[posed_idx] = True
    med_inl = float(np.median(frac)) if len(frac) else 1.0
    inl = float(np.mean(frac)) if len(frac) else 0.0
    par = core_parallax(rvec, tv_arr, pts, pm, o_c, o_i)
    return inl, par, rvec, tv_arr, pts, pm, med_inl


# ── Seed: covisibility grouping + affine factorization ───────────────────────


def build_covisibility(obs_c, obs_i, n_img, n_cl):
    from sfmtool.matching import ClusterCovisibility

    starts = np.searchsorted(obs_c, np.arange(n_cl + 1)).astype(np.uint32)
    return ClusterCovisibility.from_arrays(starts, obs_i.astype(np.uint32), n_img)


# The CAPTURE-level covisibility graph: built once, from the FULL admission,
# before any hypothesis runs.  Coverage reach asks how much of the capture a
# solve connects to — a capture-level question, exactly like the focal vote the
# loop already holds capture-level — so the arbitration's gates read reach on
# THIS graph for every hypothesis alike, and a complement's smaller admission
# cannot deflate the answer for a solve that genuinely spans the capture (the
# claim removes clusters, the removal costs edges near the >= 8-shared-cluster
# threshold, and two fleet rescues died on reach alone: 70% -> 59% and
# 62% -> 49% against a 60% bar).  A pass's OWN graph stays the exploration's:
# the thinning ladder is choosing among working sets of the admission it is
# actually solving.
_COVIS_CAPTURE = {}


def capture_covisibility(obs_c, obs_i, n_img, n_cl):
    """Resolve the capture-level covisibility graph, building it on first call
    from the full admission's observation arrays."""
    if "v" not in _COVIS_CAPTURE:
        _COVIS_CAPTURE["v"] = build_covisibility(obs_c, obs_i, n_img, n_cl)
        _COVIS_CAPTURE["obs_c"] = obs_c
    return _COVIS_CAPTURE["v"]


def capture_reach(images):
    """Coverage reach of a posed image set on the capture-level graph."""
    return float(_COVIS_CAPTURE["v"].reach(np.ascontiguousarray(images, np.uint32), 8))


def window_spans(obs_c, obs_i, imgs, min_span):
    """Observation selection for clusters seen in >= min_span window images."""
    inw = np.isin(obs_i, imgs)
    cl, il = obs_c[inw], np.searchsorted(imgs, obs_i[inw])
    span = np.zeros(cl.max() + 1 if len(cl) else 1, int)
    for c in np.unique(cl):
        span[c] = len(np.unique(il[cl == c]))
    sel = inw.copy()
    sel[inw] = np.isin(cl, np.nonzero(span >= min_span)[0])
    uniq, c2 = np.unique(obs_c[sel], return_inverse=True)
    return sel, np.searchsorted(imgs, obs_i[sel]), uniq, c2


def factorize_window(obs_c, obs_i, u, imgs, min_span=3):
    """ALS affine factorization + metric upgrade of a candidate window.

    Returns (metric hypotheses as (rot, scale, t_aff), used mask, span-2
    selection for the window mini-BA) or None when too sparse.
    """
    sel, il, uniq, c2 = window_spans(obs_c, obs_i, imgs, min_span)
    if sel.sum() < 30:
        return None
    fac = factorize_affine(
        c2.astype(np.uint32),
        il.astype(np.uint32),
        np.ascontiguousarray(u[sel]),
        len(imgs),
        len(uniq),
    )
    used = np.asarray(fac.used_images)
    t_aff = np.asarray(fac.translations)
    upgraded = fac.metric_upgrade()
    hyps = []
    if upgraded is not None:
        for hyp in upgraded:
            rot = np.asarray(hyp.rotations)
            scale = np.asarray(hyp.scales)
            if (scale[used] > 0).all():
                hyps.append((rot, scale, t_aff))
    return hyps, used, window_spans(obs_c, obs_i, imgs, 2)


def perspective_init(rot, scale, t_cam, used, f0):
    """Weak-perspective -> pinhole poses in the canonical camera frame.

    PINHOLE-ONLY, by construction: the `-f0/scale` conversion is the
    weak-perspective depth of a rectilinear projection, and the affine
    factorization it consumes assumes a locally-linear image map.  The fisheye
    branch never calls it — `fisheye_window_seed` replaces the whole
    factorization + metric-upgrade + perspective-init chain with ray-space
    two-view geometry (scripts/notes-fisheye-seed.md, Phase 2)."""
    rot_can = rot * np.array([1.0, -1.0, -1.0])[None, :, None]
    trans = np.zeros((len(rot), 3))
    for i in np.nonzero(used)[0]:
        trans[i] = [t_cam[i, 0] / scale[i], -t_cam[i, 1] / scale[i], -f0 / scale[i]]
    return rot_can, trans


# ── Fisheye seed: ray-space two-view geometry (Phase 2) ──────────────────────
#
# The fisheye branch's replacement for the pinhole seed's affine
# factorization.  Weak-perspective factorization assumes a locally-linear
# projection, which a >180-degree equidistant map is not; the ray-space
# equivalent is the focal-vote column scan's own estimators, run ONCE at the
# verdict's camera instead of scanned over candidate focals
# (specs/core/geometry/focal-vote.md, "Camera-Model Columns"; the kernel is
# sfmtool_core::geometry::relative_pose, exposed as
# `estimate_essential_rays` / `fit_ray_rotation`).
#
# Everything below lives on the sphere.  A ray with theta >= 90 degrees has no
# planar projection at all, and on these captures ~20% of the correspondences
# are past that line, so:
#   * consensus bounds are ANGLES, derived per camera from a pixel tolerance
#     through the map's local dr/dtheta (`fisheye_ray_tol`);
#   * the four-way chirality disambiguation of an essential decomposition
#     counts depth ALONG THE RAY, never `z > 0` — a `z > 0` test discards the
#     entire periphery, which is the same defect Phase 1 fixed in the native
#     bundle adjuster's in-front gate.

# Keypoint localization tolerance the angular bounds derive from (the column
# scan's SCAN_TOL_PX).
FISHEYE_TOL_PX = 3.0
# Correspondences per pair fed to the ray estimators (deterministic stride
# subsample); the column scan caps at the same 600.
FISHEYE_PAIR_CORR = 600
# Minimal samples drawn per ray estimate.
FISHEYE_PAIR_SAMPLES = 256
# A pair needs this many shared clusters before it is worth an estimate.
FISHEYE_PAIR_MIN_CORR = 30
# Cheiral support a ray-space pair init must muster to seed a window.
FISHEYE_PAIR_MIN_INL = 20
# Translation-parallax floor (deg) a seed pair should clear.  Below it the pair
# is preferred only when nothing else is available — the 1.0 deg bas-relief
# edge of the affine-band study.
FISHEYE_PAIR_PARALLAX_DEG = 1.0
# Rotation-cell support: a far-field edge needs this many rotation inliers.
FISHEYE_ROT_MIN_INL = 20


# ``fisheye_stage1`` -- True when stage 1 runs its fisheye-native path -- is the
# shared context's own test, re-exported near the top of this module.  The
# context is installed only on a CONFIRMED equidistant verdict, so that single
# test is the whole gate: a capture the arbitration did not confirm as fisheye can never
# reach any code below.


def fisheye_ray_tol(f):
    """Angular consensus bound (rad) from a pixel tolerance, through the map.

    A fixed angular threshold does not transfer across lenses and resolutions;
    the focal-vote spec's convention is to carry a pixel tolerance through the
    map's local `dr/dtheta`, which for the equidistant map is the focal itself
    at every radius."""
    return float(FISHEYE_TOL_PX / f)


def _image_cluster_index(obs_c, obs_i, u, n_img):
    """Per-image (cluster ids, uv), cluster-sorted — the pair-correspondence
    index the ray estimators query.

    A dict-per-pair form is O(n_obs) per pair, which the rotation core's
    ~100-pair sweep cannot afford on a 360k-observation capture; this pays
    O(n_obs log n_obs) once."""
    order = np.lexsort((obs_c, obs_i))
    oc, oi, ou = obs_c[order], obs_i[order], u[order]
    starts = np.searchsorted(oi, np.arange(n_img + 1))
    return [
        (oc[starts[i] : starts[i + 1]], ou[starts[i] : starts[i + 1]])
        for i in range(n_img)
    ]


def _pair_from_index(index, a, b):
    """Shared-cluster correspondences of images ``a``/``b`` plus their ids."""
    ca, ua = index[a]
    cb, ub = index[b]
    common, ia, ib = np.intersect1d(ca, cb, return_indices=True)
    return (
        np.ascontiguousarray(ua[ia]),
        np.ascontiguousarray(ub[ib]),
        common,
    )


def _cap_corr(*arrays, cap=None):
    """Deterministic stride subsample of parallel correspondence arrays."""
    cap = FISHEYE_PAIR_CORR if cap is None else cap
    n = len(arrays[0])
    if n <= cap:
        return arrays
    idx = np.linspace(0, n - 1, cap).astype(np.int64)
    return tuple(np.ascontiguousarray(a[idx]) for a in arrays)


def _tri_ray_pair(d1, d2, r_rel, t_rel):
    """Native ray-midpoint triangulation of a pair, in camera 1's frame.

    Camera 1 is the gauge (identity pose), camera 2 is at ``(r_rel, t_rel)``.
    The Phase-1 primitive (`triangulate_batch`) does the work, so this is the
    same midpoint solve the rest of the pipeline uses — no DLT on a `z = 1`
    plane, which a beyond-hemisphere ray has no representation on."""
    from sfmtool.analysis import triangulate_batch

    n = len(d1)
    c2 = -r_rel.T @ t_rel
    dirs = np.empty((2 * n, 3))
    dirs[0::2] = d1
    dirs[1::2] = d2 @ r_rel  # rowwise r_rel.T @ d2: camera-2 rays in frame 1
    ctr = np.zeros((2 * n, 3))
    ctr[1::2] = c2
    off = np.arange(0, 2 * n + 1, 2, dtype=np.int64)
    out = triangulate_batch(np.ascontiguousarray(dirs), np.ascontiguousarray(ctr), off)
    return np.asarray(out["points"]), c2


def ray_pair_pose(x1, x2, f, seed=0, min_inliers=FISHEYE_PAIR_MIN_INL):
    """Ray-space two-view init of an image pair, or None.

    Estimates the epipolar matrix on UNIT RAYS (the column scan's estimator at
    a known camera), decomposes it four ways, and picks the hypothesis with the
    most RAY-NATIVE cheiral support: depth along the ray positive in BOTH
    cameras, `x . d1 > 0` and `(R x + t) . d2 > 0`.  The familiar `z > 0` test
    is wrong here by construction — every observation past 90 degrees has
    `z <= 0` while sitting perfectly in front of the lens.

    Returns a dict with the relative pose (world = camera 1), the epipolar
    consensus mask, the cheiral count and the pair's median translation-
    parallax angle in degrees (rotation removed by the decomposition)."""
    from sfmtool.geometry import estimate_essential_rays

    if len(x1) < FISHEYE_PAIR_MIN_CORR:
        return None
    cam = make_cam(f)
    d1 = np.ascontiguousarray(cam.pixel_to_ray_batch(np.ascontiguousarray(x1)))
    d2 = np.ascontiguousarray(cam.pixel_to_ray_batch(np.ascontiguousarray(x2)))
    est = estimate_essential_rays(
        d1,
        d2,
        max_angle_rad=fisheye_ray_tol(f),
        min_inliers=min_inliers,
        samples=FISHEYE_PAIR_SAMPLES,
        seed=seed,
    )
    if est is None:
        return None
    inl = np.asarray(est["inliers"], dtype=bool)
    a1, a2 = np.ascontiguousarray(d1[inl]), np.ascontiguousarray(d2[inl])
    best = None
    for r_rel, t_rel in _decompose_essential(np.asarray(est["e_matrix"])):
        x, c2 = _tri_ray_pair(a1, a2, r_rel, t_rel)
        good = np.isfinite(x).all(axis=1)
        good &= np.einsum("ij,ij->i", x, a1) > 0.0
        good &= np.einsum("ij,ij->i", x @ r_rel.T + t_rel, a2) > 0.0
        ng = int(good.sum())
        if best is None or ng > best[0]:
            best = (ng, r_rel, t_rel, x, good, c2)
    ng, r_rel, t_rel, x, good, c2 = best
    if ng < min_inliers:
        return None
    xa = x[good]
    v1 = xa / (np.linalg.norm(xa, axis=1, keepdims=True) + 1e-12)
    v2 = xa - c2
    v2 /= np.linalg.norm(v2, axis=1, keepdims=True) + 1e-12
    par = float(np.degrees(np.median(np.arccos(np.clip((v1 * v2).sum(1), -1.0, 1.0)))))
    return {
        "rot": r_rel,
        "tvec": t_rel,
        "inliers": inl,
        "n_cheiral": ng,
        "parallax_deg": par,
        "essentialness": float(est["essentialness"]),
    }


def ray_pair_pose_draws(x1, x2, f, draws=None):
    """``ray_pair_pose`` read over ``draws`` RANSAC seeds (``VOTE_DRAWS`` by
    default), or None.

    Draw ``k`` runs at seed ``k``.  The pair's reading is the median over the
    draws that produced a pose -- its parallax and its cheiral count, each the
    median of its own column -- and is None unless more than half of the draws
    produced one.  The pose returned is the draw at the lower middle of the
    parallaxes (ties by draw index), so its rotation and translation are one
    estimate's, and it carries the medians as ``parallax_med`` and
    ``n_cheiral_med``.  A pair whose translation direction is poorly
    constrained reads 0.71 deg under one seed and 1.48 deg under eleven others
    (KerryPark480's pair (0, 1)); the median keeps the reading the seeds agree
    on.  Bit-identical for a fixed draw count."""
    k = VOTE_DRAWS if draws is None else max(1, int(draws))
    poses = [(s, ray_pair_pose(x1, x2, f, seed=s)) for s in range(k)]
    got = [(s, p) for s, p in poses if p is not None]
    if 2 * len(got) <= k:
        return None
    by_par = sorted(got, key=lambda sp: (sp[1]["parallax_deg"], sp[0]))
    rep = dict(by_par[(len(by_par) - 1) // 2][1])
    rep["parallax_med"] = float(np.median([p["parallax_deg"] for _s, p in got]))
    rep["n_cheiral_med"] = float(np.median([p["n_cheiral"] for _s, p in got]))
    return rep


def _best_ray_pair(index, pairs, f):
    """Best ray-space pair init over ``pairs``, or None.

    Ranking, in order: clears the parallax floor, then cheiral support, then
    parallax, each read as the median over ``VOTE_DRAWS`` RANSAC draws
    (``ray_pair_pose_draws``), so which pair leads does not depend on one
    draw.  A pair with real baseline and broad support is what seeds
    structure; a pair below the floor is taken only when nothing else exists
    (the caller's own low-parallax fallbacks then arbitrate)."""
    best = None
    for a, b in pairs:
        x1, x2, _ids = _pair_from_index(index, a, b)
        if len(x1) < FISHEYE_PAIR_MIN_CORR:
            continue
        px1, px2 = _cap_corr(x1, x2)
        pose = ray_pair_pose_draws(px1, px2, f)
        if pose is None:
            continue
        key = (
            pose["parallax_med"] >= FISHEYE_PAIR_PARALLAX_DEG,
            pose["n_cheiral_med"],
            pose["parallax_med"],
        )
        if best is None or key > best[0]:
            best = (key, a, b, pose)
    return best


def _ray_grow_local(lc, li, lu, rvec, tvec, used, ncl, f, gate=0.25):
    """Grow a posed pair across a local image set by ray-P3P + pose refine.

    Both are Phase-1 primitives and already model-correct under the camera
    context (Lambda Twist is bearing-vector native and the refinement's
    residual goes through the map), so the only fisheye-specific thing here is
    that the structure it resects against came from ray-space geometry.
    Mutates and returns ``(rvec, tvec, used, pts)``."""
    cam = make_cam(f)
    lc32, li32 = _step_indexes(lc, li)
    pts = triangulate(lc, li, lu, rvec, tvec, used, ncl, f)
    blocked = np.zeros(len(used), bool)
    while True:
        cnt = count_observations_of_finite_points(
            lc32, li32, pts, len(used), images=~used & ~blocked
        )
        j = int(np.argmax(cnt))
        if cnt[j] < 12:
            break
        g = gather_image_correspondences(j, lc32, li32, lu, pts)
        found = resect_verified(cam, g["uv"], g["points"])
        if found is None or found[2] < gate:
            blocked[j] = True
            continue
        rvec[j], tvec[j], used[j] = found[0], found[1], True
        pts = triangulate(lc, li, lu, rvec, tvec, used, ncl, f)
    return rvec, tvec, used, pts


def fisheye_window_seed(obs_c, obs_i, u, imgs, f):
    """Ray-space two-view seed of one covisibility window, or None.

    The fisheye replacement for ``factorize_window`` -> ``metric_upgrade`` ->
    ``perspective_init``: the window's best covisible pair is initialized from
    ray-space epipolar geometry, the window's clusters are triangulated from
    it, the rest of the window joins by ray-P3P, and a fixed-focal mini-BA
    settles it.  There is no reflection twin to carry — the pinhole path grows
    two hypotheses because the metric upgrade's mirror fits a near-affine
    window equally well, whereas ray cheirality picks one of the four essential
    decompositions outright.

    Returns the candidate tuple ``grow_to_cap`` builds — (window inlier
    fraction, image ids, used mask, cluster ids, rvec, tvec, points) — so
    ``_grow_one`` consumes it unchanged."""
    imgs = np.asarray(sorted(int(x) for x in imgs), dtype=np.int64)
    sel, il, cl_ids, c2 = window_spans(obs_c, obs_i, imgs, 2)
    if sel.sum() < 30:
        return None
    lu = np.ascontiguousarray(u[sel])
    nw, ncl = len(imgs), len(cl_ids)
    index = _image_cluster_index(c2, il, lu, nw)
    best = _best_ray_pair(index, itertools.combinations(range(nw), 2), f)
    if best is None:
        print(f"seed group {[int(k) for k in imgs]}: no ray-space pair init")
        return None
    _key, a, b, pose = best
    print(
        f"seed group {[int(k) for k in imgs]}: ray pair "
        f"({int(imgs[a])}, {int(imgs[b])}) {pose['n_cheiral']} cheiral, "
        f"parallax {pose['parallax_deg']:.2f} deg, essentialness "
        f"{pose['essentialness']:.4f} [{elapsed():.1f}s]"
    )
    rvec = np.zeros((nw, 3))
    tvec = np.zeros((nw, 3))
    used = np.zeros(nw, bool)
    used[a] = used[b] = True
    rvec[b] = Rotation.from_matrix(pose["rot"]).as_rotvec()
    tvec[b] = pose["tvec"]
    rvec, tvec, used, pts = _ray_grow_local(c2, il, lu, rvec, tvec, used, ncl, f)
    ok = ~np.isnan(pts[:, 0])[c2] & used[il]
    if ok.sum() < 30:
        return None
    inl, rvec, tvec, pts = window_seed_adjust(f, c2, il, lu, rvec, tvec, pts, used)
    return inl, imgs, used, cl_ids, rvec, tvec, pts


def grow_to_cap_rays(groups, f0, obs_c, obs_i, u, n_img, n_cl, cap, rank):
    """Fisheye analog of ``grow_to_cap``: ray-space window seeds, then the
    shared P3P growth loop."""
    cands = []
    for imgs in groups:
        cand = fisheye_window_seed(obs_c, obs_i, u, imgs, f0)
        if cand is not None:
            cands.append(cand)
    cands.sort(key=lambda t: -t[0])
    return [
        _grow_one(c, f0, obs_c, obs_i, u, n_img, n_cl, cap, rank) for c in cands[:2]
    ]


def far_field_fit(obs_c, obs_i, u, n_img, n_cl, f, image_count, images=None):
    """The FAR-FIELD READING of a set of frames: one rotation per frame at one
    shared centre and one direction per cluster, by core's rotation-only start
    (specs/core/geometry/rotation-only-start.md § "The seed prototype's
    rotation-only member"): the pair table, the shared-cluster rule, ray
    rotation edges at the camera ``f``, the averaging weighted by inlier
    counts, and the fit at the 2 px bar every hypothesis is scored on.

    The pairs come from the observations of ``images`` (all when None), and the
    rule's budget is stated against ``image_count`` frames.  The fit reads every
    observation; one in a frame the averaging did not pose has an infinite
    residual.  Returns ``rvec`` (n_img, 3) (zero where unposed), ``posed``,
    ``dirs`` (n_cl, 3) (NaN where no posed frame sees the cluster) and ``res``
    (per observation, px), with the rule's ``budget`` and ``floor`` and the
    edge count, or None when fewer than three frames are posed."""
    from sfmtool.geometry import (
        average_rotations,
        covisible_image_pairs,
        fit_rotation_only,
        ray_rotation_edges,
        rotation_edge_candidates_by_shared_clusters,
    )

    c32, i32 = _step_indexes(obs_c, obs_i)
    uv = np.ascontiguousarray(u, dtype=np.float64)
    m = slice(None) if images is None else np.isin(i32, images)
    cams = [make_cam(f)]
    cam_idx = np.zeros(n_img, np.uint32)
    cand = rotation_edge_candidates_by_shared_clusters(
        **covisible_image_pairs(c32[m], i32[m], uv[m]), image_count=image_count
    )
    floor = int(cand["min_shared_clusters"])
    found = ray_rotation_edges(
        cams,
        cam_idx,
        c32[m],
        i32[m],
        uv[m],
        cand["image_pairs"],
        max_error_px=FISHEYE_TOL_PX,
        max_correspondences=FISHEYE_PAIR_CORR,
        min_inliers=max(6, min(FISHEYE_ROT_MIN_INL, floor // 2)),
        samples=FISHEYE_PAIR_SAMPLES,
    )
    out = {
        "budget": max(120, 4 * image_count),
        "floor": floor,
        "n_edges": len(found["image_pairs"]),
    }
    avg = average_rotations(
        found["image_pairs"],
        found["rotations"],
        weights=found["inlier_counts"].astype(np.float64),
    )
    posed_idx = np.asarray(avg["image_indexes"], dtype=np.int64)
    if len(posed_idx) < 3:
        return dict(out, n_posed=len(posed_idx), posed=None)
    fit = fit_rotation_only(
        cams, cam_idx, avg["image_indexes"], avg["rotations"], c32, i32, uv, 2.0
    )
    rvec = np.zeros((n_img, 3))
    rvec[posed_idx] = Rotation.from_matrix(avg["rotations"]).as_rotvec()
    posed = np.zeros(n_img, bool)
    posed[posed_idx] = True
    dirs = np.full((n_cl, 3), np.nan)
    dirs[: len(fit["bearings"])] = fit["bearings"]
    res = np.asarray(fit["residuals_px"], dtype=np.float64)
    return dict(
        out,
        n_posed=len(posed_idx),
        rvec=rvec,
        posed=posed,
        dirs=dirs,
        res=np.where(np.isnan(res), np.inf, res),
    )


def resect_locked(cam, q_wxyz, points, uv):
    """Rotation-locked translation of one skeleton image, or None.

    The kernel judges its survivor floor (``RESECT_MIN_INLIERS``) on the
    final kept set, and returns the translation fitted over that set.  An
    image that still fails is tried once more with a trim gate
    ``RESECT_RETRY_WIDEN`` times wider, which lets the first solve
    start from a broader set when a few strays pull it out of the basin.  The
    retry is accepted when its translation keeps at least
    ``resect_retry_floor`` of the offered observations within the ordinary
    gate, so the wider gate finds the translation and the ordinary gate still
    judges it, on a floor relative to what the image offers rather than a
    count.  The retry's ``inliers`` are those ordinary-gate survivors."""
    from sfmtool.geometry import resect_translation

    q = [float(x) for x in q_wxyz]
    x = np.ascontiguousarray(points, dtype=np.float64)
    uv = np.ascontiguousarray(uv, dtype=np.float64)
    out = resect_translation(cam, q, x, uv, RESECT_MAX_PX, RESECT_MIN_INLIERS)
    if out is not None:
        return out
    floor = resect_retry_floor(len(uv))
    wide = resect_translation(cam, q, x, uv, RESECT_RETRY_WIDEN * RESECT_MAX_PX, floor)
    if wide is None:
        return None
    keep = np.asarray(wide["residual_norms"], dtype=np.float64) < RESECT_MAX_PX
    if int(keep.sum()) < floor:
        return None
    if RESECT_TRACE:
        print(
            f"    [resect retry: {int(keep.sum())} of {len(uv)} within "
            f"{RESECT_MAX_PX:g} px after a {RESECT_RETRY_WIDEN * RESECT_MAX_PX:g} px "
            f"trim, floor {floor}]"
        )
    return dict(wide, inliers=keep)


def rotation_core_rays(obs_c, obs_i, u, n_img, n_cl, f, max_pairs=120):
    """Fisheye rotation core: a far-field skeleton from ray-rotation fits.

    The pinhole ``rotation_core`` reads its skeleton off far-field CONJUGATE
    HOMOGRAPHIES, which a fisheye map induces at no focal — a rotating fisheye
    camera produces no pixel homography.  The equidistant analog is the focal
    vote's rotation cell: under the right ray map a parallax-free pair simply
    IS a pure rotation of unit rays, needing no conjugacy construction and
    valid over the whole sphere (theta >= 90 degrees rays participate like any
    others).  So:

      * take the ``max_pairs`` pairs sharing the most clusters, each sharing
        at least ``FISHEYE_PAIR_MIN_CORR``, and fit a ray rotation on each
        (core's ``rotation_edge_candidates_by_shared_clusters`` and
        ``ray_rotation_edges``); the pairs a rotation explains are the
        far-field edges;
      * fix the gauge with the best ray-space epipolar pair, and average the
        edges into absolute rotations (core's ``average_rotations``, weighted
        by inlier counts) with that pair's rotation added as an edge that
        outweighs all the others together, so the tree takes it first and the
        chordal mean keeps the skeleton close to the baseline, over the
        component of the edge graph that pair is in; then re-gauge so the
        pair's first image has the identity rotation;
      * triangulate, and grow the remaining skeleton images by ROTATION-LOCKED
        resection — the native `resect_translation`, whose ray-space rows are
        camera-model-agnostic.

    Returns ``rotation_core``'s tuple (inlier fraction, parallax, rvec, tvec,
    points, posed mask, median inlier fraction), or None."""
    from scipy import sparse
    from scipy.sparse.csgraph import connected_components

    from sfmtool.geometry import (
        average_rotations,
        covisible_image_pairs,
        ray_rotation_edges,
        rotation_edge_candidates_by_shared_clusters,
    )

    c32, i32 = _step_indexes(obs_c, obs_i)
    uv = np.ascontiguousarray(u, dtype=np.float64)
    # A budget of exactly ``max_pairs`` and a floor of exactly
    # FISHEYE_PAIR_MIN_CORR shared clusters.
    cand = rotation_edge_candidates_by_shared_clusters(
        **covisible_image_pairs(c32, i32, uv),
        image_count=n_img,
        min_pairs=max_pairs,
        pairs_per_image=0,
        min_shared_clusters_floor=FISHEYE_PAIR_MIN_CORR,
        min_shared_clusters_ceiling=FISHEYE_PAIR_MIN_CORR,
    )
    pairs = [(int(a), int(b)) for a, b in cand["image_pairs"]]
    if len(pairs) < 2:
        return None
    found = ray_rotation_edges(
        [make_cam(f)],
        np.zeros(n_img, np.uint32),
        c32,
        i32,
        uv,
        cand["image_pairs"],
        max_error_px=FISHEYE_TOL_PX,
        max_correspondences=FISHEYE_PAIR_CORR,
        min_inliers=FISHEYE_ROT_MIN_INL,
        samples=FISHEYE_PAIR_SAMPLES,
    )
    if len(found["image_pairs"]) == 0:
        return None
    seed_pair = _best_ray_pair(_image_cluster_index(obs_c, obs_i, u, n_img), pairs, f)
    if seed_pair is None:
        return None
    _key, sa, sb, pose = seed_pair
    weights = found["inlier_counts"].astype(np.float64)
    edge_pairs = np.vstack([found["image_pairs"], [[sa, sb]]]).astype(np.int64)
    edge_rots = np.concatenate([found["rotations"], pose["rot"][None]])
    edge_weights = np.append(weights, weights.sum())
    # ``average_rotations`` keeps the largest component, so it is given only
    # the gauge pair's: the skeleton is the component the gauge chains into.
    _n, label = connected_components(
        sparse.coo_matrix(
            (np.ones(len(edge_pairs)), (edge_pairs[:, 0], edge_pairs[:, 1])),
            shape=(n_img, n_img),
        ),
        directed=False,
    )
    keep = label[edge_pairs[:, 0]] == label[sa]
    avg = average_rotations(
        np.ascontiguousarray(edge_pairs[keep], dtype=np.uint32),
        np.ascontiguousarray(edge_rots[keep]),
        weights=np.ascontiguousarray(edge_weights[keep]),
    )
    posed_idx = np.asarray(avg["image_indexes"], dtype=np.int64)
    if len(posed_idx) < 3:
        return None
    rots = np.asarray(avg["rotations"])
    rots = rots @ rots[np.searchsorted(posed_idx, sa)].T
    rvec = np.zeros((n_img, 3))
    rvec[posed_idx] = Rotation.from_matrix(rots).as_rotvec()
    skeleton = np.zeros(n_img, bool)
    skeleton[posed_idx] = True
    tvec = np.zeros((n_img, 3))
    posed = np.zeros(n_img, bool)
    posed[sa] = posed[sb] = True
    tvec[sb] = pose["tvec"]

    cam = make_cam(f)
    pts = triangulate(obs_c, obs_i, u, rvec, tvec, posed, n_cl, f)
    # Rotation-locked translation growth over the skeleton, most-supported
    # first; an image whose locked resection fails simply stays unposed and
    # the caller's P3P growth may still reach it.
    accepted = []
    for _round in range(len(posed_idx)):
        cnt = count_observations_of_finite_points(
            c32, i32, pts, n_img, images=~posed & skeleton
        )
        j = int(np.argmax(cnt))
        if cnt[j] < 12:
            break
        g = gather_image_correspondences(j, c32, i32, u, pts)
        q = quaternions_wxyz(rvec[j])
        out = resect_locked(cam, q, g["points"], g["uv"])
        if out is None:
            if RESECT_TRACE:
                print(f"    [resect img {j}: failed, dropped from the skeleton]")
            skeleton[j] = False
            continue
        if RESECT_TRACE:
            rn = np.asarray(out["residual_norms"], dtype=np.float64)
            keep_r = np.asarray(out["inliers"], dtype=bool)
            fin = rn[np.isfinite(rn) & (rn < 1e5)]
            print(
                f"    [resect img {j}: {int(keep_r.sum())}/{len(keep_r)} kept at "
                f"{RESECT_MAX_PX:g} px; residual p50 "
                f"{np.median(fin) if len(fin) else float('nan'):.2f} p90 "
                f"{np.percentile(fin, 90) if len(fin) else float('nan'):.2f} "
                f"max {fin.max() if len(fin) else float('nan'):.2f}; "
                f"{int((~np.isfinite(rn) | (rn >= 1e5)).sum())} out of domain]"
            )
        tvec[j] = np.asarray(out["translation"])
        posed[j] = True
        accepted.append(
            pose_inlier_fraction(cam, q, tvec[j], g["uv"], g["points"], 3.0)
        )
        pts = triangulate(obs_c, obs_i, u, rvec, tvec, posed, n_cl, f)
    if int(posed.sum()) < 3:
        return None

    live = ~np.isnan(pts[obs_c, 0]) & posed[obs_i]
    if live.sum() < 30:
        return None
    # In passes, unlike the other window seeds.  The core poses every frame it
    # can by rotation-locked resection against a first triangulation, and its
    # rows are off by a median near 20 px, some by hundreds (KerryPark480).
    # One solve over all of them ends at its iteration budget still near
    # 20 px.  The passes' guard and mismatch test take the worst rows out
    # before the fit is scored, and the score is what the measurability gate
    # reads.
    inl, rvec, tvec, pts = window_seed_adjust(
        f, obs_c, obs_i, u, rvec, tvec, pts, posed, plain=False
    )
    par = core_parallax(rvec, tvec, pts, posed, obs_c, obs_i)
    med_inl = float(np.median(accepted)) if accepted else 1.0
    return inl, par, rvec, tvec, pts, posed, med_inl


# ── Geometry kernels ─────────────────────────────────────────────────────────


# ── Stage-1 checkpoints ──────────────────────────────────────────────────────
#
# Stage 1 names its checkpoints in the census lines `stage1_census` prints
# under SFMTOOL_STAGE_DUMPS:
#
#   01-probe-<pass>-<a>    the perspective-initialized probe core at f_probe
#   02-widen-<pass>-<a>    after the widen ladder
#   03-verify-<pass>-<a>   after the photometric verify un-posing
#   04-release-<pass>      the pass's released estimate
#
# <pass> is the run_pipeline pass tag, "nosel" with a "-h<k>" suffix past the
# first hypothesis, and <a> counts probe attempts within the pass.
_CENSUS = {"tag": "nosel", "n_attempt": 0}


def _snap_full_frame(data, keep, rvec, tvec, posed, f):
    """Working-set per-image arrays -> the full ``data`` image frame.

    ``attempt``'s working set renumbers IMAGE indexes whenever the covisibility
    thinning is active (``keep`` maps working index -> data image index; it is
    ``arange`` at the unthinned level).  Cluster ids and therefore the ``pts``
    array are never renumbered, so only the per-image arrays move frames.
    """
    n_all = data["n_img"]
    idx = np.asarray(keep, dtype=np.int64)
    rv = np.zeros((n_all, 3))
    tv = np.tile([0.0, 0.0, -f], (n_all, 1))
    pd = np.zeros(n_all, bool)
    rv[idx] = rvec
    tv[idx] = tvec
    pd[idx] = posed
    return rv, tv, pd


def stage1_census(tag, data, keep, posed):
    """Per-image cluster-observation census at a stage-1 checkpoint.

    The finalization's per-image observation waterfall (`SFMTOOL_STAGE_DUMPS`)
    starts at the embed; this is its CEILING —
    what the matcher's clusters offer each image before any photometric pass
    has had a say.  Two counts per image: every cluster observation it carries,
    and the subset on clusters at least two POSED frames see (the ones dense
    triangulation can place, i.e. what actually reaches the embed).  No-op
    unless the stage dumps are on."""
    if not os.environ.get("SFMTOOL_STAGE_DUMPS"):
        return
    try:
        idx = np.asarray(keep, dtype=np.int64)
        pd = np.zeros(data["n_img"], bool)
        pd[idx] = np.asarray(posed, bool)
        oc, oi = data["obs_c"], data["obs_i"]
        n_img, n_cl = data["n_img"], data["n_cl"]
        total = np.bincount(oi, minlength=n_img)
        sel = pd[oi]
        n_posed_views = np.bincount(oc[sel], minlength=n_cl)
        usable = np.bincount(oi[sel & (n_posed_views[oc] >= 2)], minlength=n_img)
        print(f"  stage1 {tag}: posed {pd.tolist()}")
        print(f"  stage1 {tag}: cluster obs per image {total.tolist()}")
        print(f"  stage1 {tag}: triangulable obs per image {usable.tolist()}")
    except Exception as exc:
        print(f"  [stage1-census {tag} FAILED: {type(exc).__name__}: {exc}]")


# ── The evolution corpus (SFMTOOL_SEED_EVO_DUMP) ────────────────────────────
#
# `SFMTOOL_SEED_EVO_DUMP=<dir>` records the rung's WHOLE EXPLORATION, not just
# the set it ships: every candidate the ladder produced, at every stage of its
# evolution that has poses and points, plus one `evolution.json` holding every
# cheap evidence channel the run already computed about each of them.
#
# The corpus exists to be SCORED against ground truth, and a corpus of
# survivors alone cannot be: a criterion that separates good candidates from
# bad ones needs the bad ones.  So the drops are in it too — probes the
# measurability gate refused, near-static seeds skipped for a better window,
# widened outcomes a later level displaced, finalists that collapsed as
# duplicates, candidates past the budget — each carrying the reason it never
# reached the product.  Nothing here decides anything; every field is a
# candidate criterion for a survey that has not been run yet, which is why the
# rule is to record more rather than less.
#
# Stage tags are open-ended strings: later rungs will add stages, and a reader
# keyed on a closed set would have to change with each one.  A candidate's
# serial is allocated when its PROBE lands and never reused, so the same number
# names it whether it went on to commit or was dropped two lines later.
#
# The dump is instrumentation: it never steers.  With the variable unset every
# hook returns before it reads anything.
_EVO = {"resolved": False, "dir": None, "serial": 0, "cands": {}, "order": []}


def evo_dir():
    """The evolution-dump directory, or None when the corpus is not armed."""
    if not _EVO["resolved"]:
        d = os.environ.get("SFMTOOL_SEED_EVO_DUMP")
        out = Path(d) if d else None
        if out is not None:
            out.mkdir(parents=True, exist_ok=True)
        _EVO["dir"] = out
        _EVO["resolved"] = True
    return _EVO["dir"]


def evo_on():
    return evo_dir() is not None


def _jsonable(v):
    """Numpy scalars, arrays and masks as plain JSON values."""
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if isinstance(v, np.ndarray):
        return [_jsonable(x) for x in v.tolist()]
    if isinstance(v, (np.bool_, bool)):
        return bool(v)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.floating):
        f = float(v)
        return None if not np.isfinite(f) else f
    if isinstance(v, float):
        return None if not np.isfinite(v) else v
    if isinstance(v, Path):
        return str(v)
    return v


def evo_candidate(kind, **channels):
    """Open a record for one candidate and return its serial (None when off).

    ``kind`` says how the candidate was seeded — a covisibility group's probe,
    the rotation core, or a rotation-only layer — so the survey can break the
    corpus out by seeding pathway."""
    if not evo_on():
        return None
    s = _EVO["serial"]
    _EVO["serial"] += 1
    _EVO["cands"][s] = {
        "serial": s,
        "kind": kind,
        "dropped_reason": None,
        "hypothesis_index": None,
        "stages": {},
        **_jsonable(channels),
    }
    _EVO["order"].append(s)
    return s


def evo_note(serial, **channels):
    """Add evidence channels to a candidate's record."""
    if serial is None or not evo_on():
        return
    _EVO["cands"][serial].update(_jsonable(channels))


def evo_reason(serial, reason):
    """Record why a candidate did not reach the product."""
    if serial is None or not evo_on():
        return
    _EVO["cands"][serial]["dropped_reason"] = reason


def evo_clear(serial):
    """Withdraw a drop reason: the candidate was returned after all."""
    evo_reason(serial, None)


def evo_link(serial, idx):
    """Bind a candidate to the hypothesis index it committed as."""
    if serial is None or not evo_on():
        return
    _EVO["cands"][serial]["hypothesis_index"] = int(idx)


def stage_metrics(obs_c, obs_i, u, rvec, tvec, pts, posed, f, cam=None):
    """One stage's reprojection census over the observations it holds.

    Measured on the working set's own arrays rather than on the written
    artifact: the numbers are the same and this costs one projection pass.
    Both inlier bars are reported (2 px is what the pipeline scores on, 4 px
    what its trims use) alongside the residual quantiles, because which of them
    predicts quality is exactly what the survey has to find out."""
    cam = make_cam(float(f)) if cam is None else cam
    posed = np.asarray(posed, bool)
    finite = np.isfinite(pts[:, 0])
    live = posed[obs_i] & finite[obs_c]
    seen = np.bincount(obs_c[posed[obs_i]], minlength=len(pts))
    out = {
        "n_posed": int(posed.sum()),
        "n_points": int(finite.sum()),
        "n_points_multiview": int((finite & (seen >= 2)).sum()),
        "n_obs": int(live.sum()),
        "median_px": None,
        "mean_px": None,
        "p90_px": None,
        "inlier_2px": None,
        "inlier_4px": None,
    }
    if not live.any():
        return out
    rows = np.nonzero(live)[0]
    xc = (
        Rotation.from_rotvec(rvec[obs_i[rows]]).apply(pts[obs_c[rows]])
        + tvec[obs_i[rows]]
    )
    proj = np.asarray(cam.ray_to_pixel_batch(np.ascontiguousarray(xc)))
    res = np.linalg.norm(proj - u[rows], axis=1)
    fin = np.isfinite(res)
    if not fin.any():
        return out
    r = res[fin]
    out.update(
        median_px=float(np.median(r)),
        mean_px=float(np.mean(r)),
        p90_px=float(np.percentile(r, 90)),
        inlier_2px=float((r < 2.0).mean()),
        inlier_4px=float((r < 4.0).mean()),
    )
    return out


def evo_lens_cam(lens):
    """The camera one stage's geometry was solved under, when it carries a
    spline lens; None means the base map, which is what a zero spline is."""
    if lens is None:
        return None
    return bootstrap_module().make_cam_bspline(
        float(lens["f_chart"]),
        np.asarray(lens["coeffs"], dtype=np.float64),
        float(lens["d_max"]),
    )


def evo_stage(
    serial, stage, data, keep, f, rvec, tvec, pts, posed, wk=None, lens=None, **channels
):
    """Write one candidate's stage: the release-grade ``.sfmr`` and its row.

    ``wk`` is the working set the stage's arrays are stated in, for the
    reprojection census; ``lens`` is the spline the geometry was solved under,
    installed for the write exactly as a release installs it."""
    if serial is None or not evo_on():
        return None
    row = dict(_jsonable(channels))
    row["f"] = float(f)
    try:
        if wk is not None:
            row.update(
                _jsonable(
                    stage_metrics(
                        wk[0],
                        wk[1],
                        wk[2],
                        rvec,
                        tvec,
                        pts,
                        posed,
                        f,
                        cam=evo_lens_cam(lens),
                    )
                )
            )
    except Exception as exc:  # noqa: BLE001 -- instrumentation never kills the run
        row["metrics_error"] = f"{type(exc).__name__}: {exc}"
    B = bootstrap_module()
    prior = B.camera_context()
    tag = f"cand{serial:03d}-{stage}"
    try:
        if lens is not None:
            B.set_camera_context(
                B.spline_model()[0],
                float(lens["f_chart"]),
                bspline=np.asarray(lens["coeffs"], dtype=np.float64),
                d_max=float(lens["d_max"]),
            )
        rv, tv, pd = _snap_full_frame(data, keep, rvec, tvec, posed, f)
        written = B.seed_snapshot(
            tag,
            data,
            f,
            rv,
            tv,
            pts,
            pd,
            extra_tool_options={"evo_candidate": str(serial), "evo_stage": stage},
            path=evo_dir() / f"{tag}.sfmr",
        )
        row["file"] = None if written is None else Path(written).name
    except Exception as exc:  # noqa: BLE001 -- instrumentation never kills the run
        row["file"] = None
        row["write_error"] = f"{type(exc).__name__}: {exc}"
        print(f"  [evo-dump {tag} FAILED: {type(exc).__name__}: {exc}]")
    finally:
        B.set_camera_context(
            prior["model"],
            prior["focal"],
            bspline=prior["bspline"],
            d_max=prior["d_max"],
        )
    _EVO["cands"][serial]["stages"][stage] = row
    return row


def evo_copy_stage(serial, stage, src, **channels):
    """Record a stage whose artifact the run already wrote (the rotation-only
    layers): copy it under the candidate's name rather than re-deriving it."""
    if serial is None or not evo_on():
        return None
    row = dict(_jsonable(channels))
    row["file"] = None
    try:
        if src is not None and Path(src).is_file():
            dst = evo_dir() / f"cand{serial:03d}-{stage}.sfmr"
            shutil.copy2(src, dst)
            row["file"] = dst.name
    except Exception as exc:  # noqa: BLE001 -- instrumentation never kills the run
        row["copy_error"] = f"{type(exc).__name__}: {exc}"
    _EVO["cands"][serial]["stages"][stage] = row
    return row


def evo_write(**capture):
    """Write ``evolution.json``: every candidate, every stage, every channel."""
    if not evo_on():
        return None
    doc = {
        "workspace": str(WS),
        "candidates": [_EVO["cands"][s] for s in _EVO["order"]],
        **_jsonable(capture),
    }
    out = evo_dir() / "evolution.json"
    out.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    n_files = sum(
        1 for c in _EVO["cands"].values() for r in c["stages"].values() if r.get("file")
    )
    print(
        f"\nevolution corpus: {len(_EVO['cands'])} candidates, {n_files} stage "
        f"artifacts -> {out.parent} [{elapsed():.1f}s]"
    )
    return out


# ── Two-view decomposition and pose primitives ───────────────────────────────


def _decompose_essential(e):
    """The four (R, t) candidates of an essential matrix (Hartley-Zisserman)."""
    u_svd, _s, vt = np.linalg.svd(e)
    if np.linalg.det(u_svd) < 0:
        u_svd = -u_svd
    if np.linalg.det(vt) < 0:
        vt = -vt
    w = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    r1, r2, t = u_svd @ w @ vt, u_svd @ w.T @ vt, u_svd[:, 2]
    return [(r1, t), (r1, -t), (r2, t), (r2, -t)]


def resect_verified(cam, uv, x_pts):
    """One image's pose from its 2D-3D candidates, refined and scored.

    Core's ``resect_pose`` at its defaults: RANSAC P3P
    (Lambda Twist, specs/core/geometry/absolute-pose.md) at a 4 px threshold
    with seed 0, a consensus of at least 12, then five trimmed refinement
    rounds on the consensus rows (keeping the best-fitting 60%) and a final
    refit on the < 3 px inliers.  Minimal 3-point sampling finds the consensus
    on an image dominated by junk matches (dino img 52: ~7-10% true 2D-3D
    pairs from a 4x physical scale gap), which a trimmed refinement alone does
    not.  ``uv`` are full pixels and ``x_pts`` finite points.  Returns
    (rvec, tvec, share of ALL the given rows within 3 px) for the canonical
    world->camera pose, or None when no consensus reaches 12."""
    out = resect_pose(
        cam,
        np.ascontiguousarray(uv, dtype=np.float64),
        np.ascontiguousarray(x_pts, dtype=np.float64),
    )
    if out is None:
        return None
    q = np.asarray(out["quaternion_wxyz"])
    rv = Rotation.from_quat(q[[1, 2, 3, 0]]).as_rotvec()
    return rv, np.asarray(out["translation"]), float(out["inlier_fraction"])


def _step_indexes(obs_c, obs_i):
    """The cluster and image indexes of an observation set as the contiguous
    ``uint32`` arrays core's growth steps take
    (specs/core/geometry/growth-steps.md).  The script holds
    them as ``int64``, so a loop converts them once, before its first step."""
    return (
        np.ascontiguousarray(obs_c, dtype=np.uint32),
        np.ascontiguousarray(obs_i, dtype=np.uint32),
    )


# ── Bundle adjustment ────────────────────────────────────────────────────────

# Free-focal BA admits both of the context's camera models, SFMTOOL_PINHOLE and
# SFMTOOL_FISHEYE, on either chart and at any knot count.  The focal is the
# central scale under the model's center-anchored gauge, so the kernel's
# analytic focal column `d(u, v)/df = (u - cx)/f` is EXACT for each
# (specs/core/geometry/bundle-adjustment.md).


def cluster_rank(obs_c, rank_o, n_cl):
    """The per-cluster rank the adjustment step orders its selection by, from
    the per-observation rank a working set carries (``adm_rank[obs_c]``).  A
    cluster with no observation in the working set has rank 0."""
    rank_c = np.zeros(n_cl)
    rank_c[obs_c] = rank_o
    return rank_c


def row_budget(posed, rank_c):
    """The selection arguments of every budgeted adjustment of the seed, and of
    the selection ``spline_release`` makes ahead of its two: the point subset
    over the ``posed`` images with the MAX_CL and OBS_PER_IMG caps, in the
    order of the per-cluster rank ``rank_c`` (``cluster_rank``)."""
    return {
        "max_points": MAX_CL,
        "max_observations_per_image": OBS_PER_IMG,
        "min_observations_per_image": 0,
        "min_track_length": 2,
        "order": "rank",
        "rank": rank_c,
        "images": np.asarray(posed, dtype=bool),
    }


def all_rows(posed):
    """The selection arguments of an adjustment with no row budget: every
    observation of a triangulated cluster in the ``posed`` images."""
    return {
        "min_observations_per_image": 0,
        "min_track_length": 1,
        "images": np.asarray(posed, dtype=bool),
    }


# The bound, in pixels, under which an adjusted observation counts as an
# inlier of the seed's scores.  One bound for every adjustment, so that the
# fractions of different candidates, focals and stages compare.
ADJUST_INLIER_PX = 2.0


def _count_inliers(out):
    """Count ``out``'s inliers again under ``ADJUST_INLIER_PX``, in place.

    The adjustment step counts inliers within five noise levels of its own
    adjusted state, a bound that widens with the misfit.  The seed compares the
    fractions of candidates that fit differently and reads them against fixed
    bars, so it counts the step's residual norms under one bound in pixels.  An
    observation the step was not given, and one whose point the passes set
    aside, has an infinite norm and is not an inlier."""
    res = np.asarray(out["residual_norms"], dtype=np.float64)
    out["inlier_count"] = int(np.count_nonzero(res < ADJUST_INLIER_PX))
    out["inlier_fraction"] = out["inlier_count"] / max(
        int(out["inlier_denominator"]), 1
    )
    return out


def _rotation_vectors(quaternions):
    """The rotation vectors of the ``(n, 4)`` WXYZ quaternions an adjustment
    returns."""
    return Rotation.from_quat(np.asarray(quaternions)[:, [1, 2, 3, 0]]).as_rotvec()


def adjust_point_subset(
    cam,
    obs_c,
    obs_i,
    u,
    rvec,
    tvec,
    pts,
    rows,
    opt_f,
    opt_distortion=False,
    plain=False,
    no_decisions=False,
    max_nfev=60,
):
    """Every bundle adjustment of the seed but the fixed-focal evaluations of a
    focal scan, which ``adjust_at_focals`` makes: core's adjustment step
    (``sfmtool.geometry.bundle_adjust_point_subset``, whose docstring describes
    the selection, the solve and the returned dict) on the script's
    rotation-vector poses, under ``cam``.  ``rows`` holds the step's selection
    arguments, ``row_budget(posed, rank_c)`` or ``all_rows(posed)``.

    The step adjusts in passes: between solves it measures the noise level,
    sets aside the observations and points that do not fit at it, and resects
    the images few of whose observations fit.  That cleans a state already
    near its answer.  ``plain`` asks instead for one solve over every selected
    row with nothing set aside (``seed_camera.PLAIN_SOLVE``), for a state whose
    cameras may still be misplaced: there the observations the passes would set
    aside are the ones that show the error.  ``no_decisions`` asks for the
    passes' solves with no decision between them
    (``seed_camera.SOLVES_WITHOUT_DECISIONS``): the loss scale falls from pass to
    pass, every solve is given every selected row, and the inliers are counted
    over all of them.  The loss scale and each solve's guard are still read in
    the noise level of the adjustment's own state, and the guard leaves a row
    that is 20 noise levels or more from the solve's start out of that solve.
    It is for an adjustment whose inlier fraction is compared with another's,
    a release round against the scan's winner: the decisions read their bounds
    in the noise level of the state they judge, so a state that fits its
    consensus more tightly sets aside more of the rest and counts fewer
    inliers.  It is also for the adjustment after a rung of the widen and for
    a pool set's probe, whose starts hold gross mismatches that one plain
    solve, with its wide loss scale, does not leave, and whose disagreeing
    observations must still stay in the solve.  ``max_nfev`` is the iteration
    budget of each solve.

    The step's ``inlier_count`` and ``inlier_fraction`` are replaced by the
    counts under ``ADJUST_INLIER_PX`` (``_count_inliers``).  Returns the step's
    dict with four entries added: ``rvec``, the adjusted
    rotations as rotation vectors; ``state``, the tuple ``(rvec, translations,
    points)``; and the solved camera's ``focal`` and ``bspline_coefficients``."""
    out = bundle_adjust_point_subset(
        cam,
        *_step_indexes(obs_c, obs_i),
        u,
        quaternions_wxyz(rvec),
        np.ascontiguousarray(tvec, dtype=np.float64),
        np.ascontiguousarray(pts, dtype=np.float64),
        **rows,
        opt_f=opt_f,
        opt_distortion=opt_distortion,
        free_points_cross=False,
        passes=(
            seed_camera.PLAIN_SOLVE
            if plain
            else seed_camera.SOLVES_WITHOUT_DECISIONS
            if no_decisions
            else None
        ),
        max_iters=max_nfev,
        min_obs=12,
    )
    _count_inliers(out)
    out["rvec"] = _rotation_vectors(out["quaternions_wxyz"])
    out["state"] = (out["rvec"], out["translations"], out["points"])
    out["focal"], out["bspline_coefficients"] = seed_camera.focal_and_spline(
        out["camera"]
    )
    if os.environ.get("SFMTOOL_BA_DEBUG", "0") == "1":
        n_rows = int(np.count_nonzero(out["observation_in_adjustment"]))
        print(
            f"    [BA opt_f={int(opt_f)} n_obs={n_rows} "
            f"f {cam.parameters['focal_length']:.2f} -> {out['focal']:.2f}, "
            f"inl<2 {out['inlier_count'] / max(n_rows, 1):.3f}]"
        )
    return out


def adjust_at_focals(focals, f_ref, obs_c, obs_i, u, rvec, tvec, n_cl, rows, max_nfev):
    """The fixed-focal evaluations of a focal scan: core's adjustment step at
    several focals (``sfmtool.geometry.bundle_adjust_point_subset_at_focals``;
    specs/core/geometry/point-subset-adjustment.md, "The adjustment step at
    several focals") on the script's rotation-vector poses.

    ``rvec`` and ``tvec`` are poses solved at the focal ``f_ref``.  For each
    focal of ``focals``, under the context camera at that focal, the step
    multiplies the translations by the focal over ``f_ref``, triangulates each
    of the ``n_cl`` clusters again from its observations in the posed images,
    and adjusts poses and points with the camera held, by the passes' solves
    with no decision between them (``seed_camera.SOLVES_WITHOUT_DECISIONS``), each
    of at most ``max_nfev`` iterations.  The scan ranks the focals by their
    inlier fractions, so every focal is given the same rows and counted over
    all of them.  The passes' decisions set aside what does not fit at the noise
    level each focal's own state measures: a focal whose consensus fits more
    tightly sets aside more of the other rows, its poses stop following them,
    and it counts fewer inliers than a focal that fits everything loosely.
    The loss scale and each solve's guard still read that noise level: the
    guard leaves a row 20 noise levels or more from a solve's start out of that
    solve, and the row is counted at the last solve's residual like any other.
    ``rows`` is
    ``row_budget(posed, rank_c)``, whose ``images`` entry is the posed mask.
    The focals are evaluated in parallel, and each result is what evaluating
    that focal alone gives.  No argument is changed.

    Returns, per focal in the order given, the tuple ``(inlier fraction,
    focal, rvec, translations, points)`` of the adjusted state, the fraction
    counted under ``ADJUST_INLIER_PX`` (``_count_inliers``)."""
    outs = bundle_adjust_point_subset_at_focals(
        [make_cam(f) for f in focals],
        make_cam(f_ref),
        *_step_indexes(obs_c, obs_i),
        u,
        quaternions_wxyz(rvec),
        np.ascontiguousarray(tvec, dtype=np.float64),
        int(n_cl),
        **rows,
        opt_f=False,
        opt_distortion=False,
        free_points_cross=False,
        passes=seed_camera.SOLVES_WITHOUT_DECISIONS,
        max_iters=max_nfev,
        min_obs=12,
    )
    return [
        (
            float(_count_inliers(out)["inlier_fraction"]),
            f,
            _rotation_vectors(out["quaternions_wxyz"]),
            out["translations"],
            out["points"],
        )
        for f, out in zip(focals, outs, strict=True)
    ]


def window_seed_adjust(f, obs_c, obs_i, u, rvec, tvec, pts, posed, plain=True):
    """The fixed-focal adjustment that settles a window seed, with no row
    budget.

    It is one plain solve over every row unless ``plain`` is false: a window
    seed's first poses come from a factorization or a ray pair and may be far
    off, and the passes would set aside the observations that show it.

    Returns ``(share of the adjusted rows with a residual under 2 px, rvec,
    tvec, pts)``."""
    out = adjust_point_subset(
        make_cam(f),
        obs_c,
        obs_i,
        u,
        rvec,
        tvec,
        pts,
        all_rows(posed),
        opt_f=False,
        plain=plain,
        max_nfev=30,
    )
    n_rows = int(np.count_nonzero(out["observation_in_adjustment"]))
    return (float(out["inlier_count"] / n_rows) if n_rows else 0.0, *out["state"])


def grow_to_cap(seed, f0, obs_c, obs_i, u, n_img, n_cl, cap, rank):
    """Seed perspective solves and P3P-grow each to ``cap`` images.

    Both reflection hypotheses of the metric upgrade fit a near-affine seed
    window almost equally well, so the top two seed candidates (by the seed
    mini-BA inlier fraction) BOTH grow — the mirror solution falls behind
    once wider-baseline views join.  Yields the grown states for the caller
    to rank.

    Minimal next-best-view loop: no force-accept or retry machinery — an
    image that fails resection or the inlier gate is blocked for good (the
    scan ranks candidates; it does not need completion).
    """
    cands = []
    for imgs, wd in seed:
        if wd is None:
            continue
        hyps, used, (sel, il, cl_ids, c2) = wd
        for rot0, scale, t_aff in hyps:
            rot_can, trans0 = perspective_init(rot0, scale, t_aff, used, f0)
            pts_w = triangulate(c2, il, u[sel], rot_can, trans0, used, len(cl_ids), f0)
            ok = ~np.isnan(pts_w[:, 0])[c2] & used[il]
            if ok.sum() < 30:
                continue
            rvec_w = Rotation.from_matrix(rot_can).as_rotvec()
            inl, rvec_w, trans_w, pts_w = window_seed_adjust(
                f0, c2, il, u[sel], rvec_w, trans0, pts_w, used
            )
            cands.append((inl, imgs, used, cl_ids, rvec_w, trans_w, pts_w))
    cands.sort(key=lambda t: -t[0])
    return [
        _grow_one(c, f0, obs_c, obs_i, u, n_img, n_cl, cap, rank) for c in cands[:2]
    ]


def core_parallax(rvec, tvec, pts, posed, obs_c, obs_i):
    """Median over triangulated points of the widest ray angle between the
    posed views observing them, in degrees.

    Each point's angles are measured from its first posed observation, which
    is the cluster's reference member whenever its frame is posed: the loader
    puts the reference first in every cluster (`repackage_selection`), so the
    reading does not depend on the order the file lists members in.

    A covisibility-picked seed can be a zero-baseline segment (a video's
    most-mutually-covisible frames are where the camera moved LEAST —
    DinoLedge's seed was a near-static clip at the end of the walk).  Such
    a core fits any focal at high inlier fraction while its depths are
    unusable, so growth and the focal scan need a parallax gate, not a
    reprojection one."""
    valid = ~np.isnan(pts[:, 0])[obs_c] & posed[obs_i]
    if not valid.any():
        return 0.0
    oc, oi = obs_c[valid], obs_i[valid]
    rot = Rotation.from_rotvec(rvec).as_matrix()
    centers = -np.einsum("nji,nj->ni", rot[oi], tvec[oi])
    d = pts[oc] - centers
    d /= np.linalg.norm(d, axis=1, keepdims=True) + 1e-12
    order = np.argsort(oc, kind="stable")
    oc_s, d_s = oc[order], d[order]
    uniq, starts = np.unique(oc_s, return_index=True)
    first = np.repeat(d_s[starts], np.diff(np.append(starts, len(oc_s))), axis=0)
    cosang = np.clip((d_s * first).sum(1), -1.0, 1.0)
    widest = np.minimum.reduceat(cosang, starts)
    return float(np.degrees(np.median(np.arccos(widest))))


def _grow_one(cand, f0, obs_c, obs_i, u, n_img, n_cl, cap, rank):
    _, imgs, used, cl_ids, rvw, tvw, p_w = cand

    rvec = np.zeros((n_img, 3))
    tvec = np.tile([0.0, 0.0, -f0], (n_img, 1))
    posed = np.zeros(n_img, bool)
    pts = np.full((n_cl, 3), np.nan)
    for k, i in enumerate(imgs):
        if used[k]:
            rvec[i], tvec[i], posed[i] = rvw[k], tvw[k], True
    pts[cl_ids] = p_w

    cam0 = make_cam(f0)
    obs_c32, obs_i32 = _step_indexes(obs_c, obs_i)
    rank_c = cluster_rank(obs_c, rank, n_cl)

    accepted, blocked, since_ba = [], np.zeros(n_img, bool), 0
    while posed.sum() < cap:
        cnt = count_observations_of_finite_points(
            obs_c32, obs_i32, pts, n_img, images=~posed & ~blocked
        )
        i = int(np.argmax(cnt))
        if cnt[i] < 6:
            break
        g = gather_image_correspondences(i, obs_c32, obs_i32, u, pts)
        found = resect_verified(cam0, g["uv"], g["points"])
        if found is None or (accepted and found[2] < 0.35 * float(np.median(accepted))):
            blocked[i] = True
            continue
        accepted.append(found[2])
        rvec[i], tvec[i], posed[i] = found[0], found[1], True
        # Triangulate the clusters that lack a point and now have two posed
        # views; the same call after the BA restores the points its row
        # budget left out, which come back NaN.
        pts = triangulate(obs_c, obs_i, u, rvec, tvec, posed, n_cl, f0, fill=pts)
        since_ba += 1
        if since_ba >= 3 and posed.sum() < cap:
            since_ba = 0
            # The posed set grew since the last adjustment, so the step
            # selects its rows again.
            out = adjust_point_subset(
                cam0,
                obs_c32,
                obs_i32,
                u,
                rvec,
                tvec,
                pts,
                row_budget(posed, rank_c),
                opt_f=False,
                # One plain solve: the images just resected sit on structure
                # from a narrow seed, and their misfit is what has to move the
                # earlier poses and points.
                plain=True,
                max_nfev=30,
            )
            rvec, tvec, pts = out["state"]
            pts = triangulate(obs_c, obs_i, u, rvec, tvec, posed, n_cl, f0, fill=pts)

    med_inl = float(np.median(accepted)) if accepted else 1.0
    return rvec, tvec, pts, posed, med_inl


def widen(
    rvec,
    tvec,
    pts,
    posed,
    f0,
    obs_c,
    obs_i,
    u,
    n_img,
    n_cl,
    rank,
    gate,
    allow=None,
    rungs=SHELL,
    order=None,
):
    """Ladder-widen a converged fixed-f state for focal observability.

    Structure triangulated from a near-affine core has depth errors too
    large for far views to resect against directly (a 12-image jump probe
    on the console orbit failed at every focal).  Instead each rung resects
    the FARTHEST currently-viable image (weakest covisibility link that
    passes the inlier gate), then re-triangulates and bundle-adjusts — the
    reachable arc grows with every rung, so a handful of rungs spans an
    orbit that incremental most-covisible growth needs dozens of images to
    cross.  The focal stays fixed; the caller releases it afterwards.

    ``allow`` restricts the candidate pool to a boolean image mask (the
    hypothesis loop's combination stage nominates the frames another committed
    hypothesis certified by posing them, plus the bridges it certified, and
    nothing else); ``rungs`` bounds the ladder.  ``order(pool, cnt, posed)``
    replaces the ladder's own farthest-first ordering of a rung's pool (the
    combination puts the donor frames nearest an ACCEPTED bridge first, which
    only its donor-gauge certificates can say).  All three default to the
    exploration's behavior — every unposed image, ``SHELL`` rungs,
    farthest-first.
    """
    cam0 = make_cam(f0)
    obs_c32, obs_i32 = _step_indexes(obs_c, obs_i)
    rank_c = cluster_rank(obs_c, rank, n_cl)

    rejected = np.zeros(n_img, bool)
    accepted = []
    for _rung in range(rungs):
        cnt = count_observations_of_finite_points(
            obs_c32, obs_i32, pts, n_img, images=~posed & ~rejected
        )
        pool = np.nonzero((cnt >= POOL_FLOOR) & ~posed)[0]
        if allow is not None:
            pool = pool[allow[pool]]
        # Weakest link = farthest first, falling back toward nearer views
        # until one resects (the farthest reachable image extends the arc,
        # and the reachable radius grows as rungs accumulate).  Log-spaced
        # sampling keeps the near end of the pool in reach — a rung whose
        # far candidates are all junk-connected must still make progress.
        pool = pool[np.argsort(cnt[pool])] if order is None else order(pool, cnt, posed)
        if len(pool) > 20:
            pool = pool[np.unique(np.geomspace(1, len(pool), 20).astype(int) - 1)]
        hit = None
        for j in pool:
            g = gather_image_correspondences(int(j), obs_c32, obs_i32, u, pts)
            found = resect_verified(cam0, g["uv"], g["points"])
            # Relative gate (like core growth): an absolute floor rejects
            # every candidate when the probe focal is far from true and the
            # whole fit sits at a low but consistent inlier level.
            if found is None or found[2] < gate:
                continue
            hit = (j, found[0], found[1])
            break
        if hit is None:
            break
        # Verified acceptance: a far P3P against depth-noisy points can
        # find a junk consensus that wrecks the BA (wide span, broken
        # geometry).  Accept, BA, then require the image to have SURVIVED
        # the adjustment; revert and blacklist it otherwise.  (A global
        # "did the old images keep their fit" check does NOT work here: a
        # legitimate far rung worsens the old fit by design — breaking the
        # bas-relief compensation is what it is for.)
        saved = (rvec.copy(), tvec.copy(), pts.copy(), posed.copy())
        j, rvec[j], tvec[j] = hit
        posed[j] = True
        pts = triangulate(obs_c, obs_i, u, rvec, tvec, posed, n_cl, f0, fill=pts)
        # Every rung adds an image, so the step selects its rows per rung.
        out = adjust_point_subset(
            cam0,
            obs_c32,
            obs_i32,
            u,
            rvec,
            tvec,
            pts,
            row_budget(posed, rank_c),
            opt_f=False,
            # The passes' solves with no decision between them.  A far rung is
            # there to break the structure's bas-relief compensation, so its
            # observations disagree with the state by design: the passes'
            # decisions would set them aside, or resect the image back onto
            # the structure it is meant to correct, and with no decision
            # every one of them stays in every solve and moves the poses.
            # One plain solve is not enough here.  Its loss scale is wide
            # enough that the gross mismatches of a widened window hold the
            # state where it started, and three times the iterations do not
            # change that; the loss scale that narrows from solve to solve
            # and the guard do (specs/core/geometry/
            # seed-hypothesis-loop-measurements.md, "The widen and the pool
            # as solves without decisions").
            no_decisions=True,
            max_nfev=30,
        )
        rvec, tvec, pts = out["state"]
        pts = triangulate(obs_c, obs_i, u, rvec, tvec, posed, n_cl, f0, fill=pts)
        g = gather_image_correspondences(int(j), obs_c32, obs_i32, u, pts)
        fraction = pose_inlier_fraction(
            cam0, quaternions_wxyz(rvec[j]), tvec[j], g["uv"], g["points"], 3.0
        )
        if fraction < gate:
            rvec, tvec, pts, posed = saved
            rejected[j] = True
        else:
            accepted.append(int(j))
    return rvec, tvec, pts, posed, accepted


# ── Photometric verification (embed-patches machinery) ──────────────────────


def localize_anchors(names, sub, rvec, tvec, f0, pts_a, tr_a, tr_img, tr_feat):
    """Congeal-localize anchor keypoints across an image subset.

    Builds a ``CameraViews`` over ``sub`` (image indexes, all posed), a
    feature-scaled mean-viewing-normal patch cloud over the anchor points
    via ``PatchCloud.from_tracks`` (keypoint scales read from the subset
    images' ``.sift`` files), and an in-memory pyramid set, then localizes
    every anchor in EVERY subset view (a patch tile is registered against
    the leave-one-out consensus of the other views' tiles).  Returns
    (anchor idx, full image idx, keypoint xy) arrays of the KEPT views —
    appearance-verified observations.  Cost: ~1-2 s for 400 anchors over
    ~15 4K frames, pyramids included.
    """
    import cv2

    from sfmtool.patches import CameraViews, ImagePyramidSet, PatchCloud
    from sfmtool.fileio import read_sift_partial
    from sfmtool.sift.file import get_sift_path_for_image

    sub_names = [names[int(g)] for g in sub]
    views = CameraViews([make_cam(f0)], quaternions_wxyz(rvec[sub]), tvec[sub])
    ws = WS.resolve()
    # Per-observation keypoint scale (the norm of the affine shape's first
    # column — the same value extent="feature_size" reads from the .sift
    # files in reconstruction mode).
    scales = np.full(len(tr_a), np.nan)
    for j, name in enumerate(sub_names):
        m = tr_img == j
        if not m.any():
            continue
        aff = read_sift_partial(
            get_sift_path_for_image(ws / name), int(tr_feat[m].max()) + 1
        )["affine_shapes"].astype(np.float64)
        scales[m] = np.hypot(aff[tr_feat[m], 0, 0], aff[tr_feat[m], 1, 0])
    # Patch size must track the FEATURE scale: a fixed pixel radius that is
    # fine on a 480 px frame is hopelessly small on 4K (a 12 px tile has no
    # discriminative texture and a patch-grid search budget of a few source
    # px, so localization can neither reach nor reject anything).
    cloud = PatchCloud.from_tracks(
        views,
        np.c_[pts_a, np.ones(len(pts_a))],
        tr_a.astype(np.uint32),
        tr_img.astype(np.uint32),
        keypoint_scales=scales,
        normal="mean_viewing",
        extent="feature_size",
        extent_value=2.5,
    )
    imgs = [
        np.ascontiguousarray(cv2.imread(str(ws / n), cv2.IMREAD_COLOR))
        for n in sub_names
    ]
    pyrset = ImagePyramidSet(views, imgs)
    all_views = list(range(len(sub_names)))
    results = cloud.localize_keypoints(
        views,
        pyrset,
        view_sets=dict.fromkeys(range(len(pts_a)), all_views),
        max_shift_px=60.0,
        search=12.0,
        min_relative_zncc=0.6,
        # The member gate off and one sampler for every view, which is what
        # these anchors were localized with before the binding's defaults
        # moved to a 2.5 grid px self-similarity bar and a per-view sampler.
        max_member_zncc_self_similarity_radius=0.0,
        sampler="bilinear_mip",
    )
    a_idx, i_idx, uv = [], [], []
    for r in results:
        pid = int(r["point_index"])
        views = np.asarray(r["views"])
        kps = np.asarray(r["keypoints"], dtype=np.float64)
        for k, v in enumerate(views):
            a_idx.append(pid)
            i_idx.append(int(sub[int(v)]))
            uv.append(kps[k])
    return (
        np.asarray(a_idx, dtype=np.int64),
        np.asarray(i_idx, dtype=np.int64),
        np.asarray(uv, dtype=np.float64).reshape(-1, 2),
    )


# ── Seed hypothesis loop ─────────────────────────────────────────────────────
#
# The seed stage develops a SET of structure hypotheses and commits every one
# of them.  A hypothesis is one full exploration (probe -> widen -> verify ->
# scan -> release) over an admitted cluster selection; the first admits the
# whole selection, each later one admits the COVERAGE COMPLEMENT of everything
# the committed hypotheses before it claimed.  The claim ORDERS that queue and
# never gates it.  See `specs/core/geometry/seed-hypothesis-loop.md`.
#
# A capture one hypothesis explains commits exactly one candidate: its
# complement is empty, or nothing was claimed at all, and the generator stops
# with h0 alone.

# The pose-noise scale two hypotheses must disagree by, over the frames they
# both pose, to be two WORLDS rather than one world seeded from two windows.
POSE_DISAGREE_DEG = 5.0

# How many FINITE candidates one capture may commit.  A resource cap, not a
# judgment: the generator has no opinion about which candidates are worth
# keeping, and this only bounds what a pathological capture can cost.  It awaits
# fleet evidence -- if captures routinely hit it, the cap is what is wrong, not
# the set.
CANDIDATE_BUDGET = 8


def image_rows(data):
    """Observation rows grouped by image: ``(order, bounds)`` such that
    ``order[bounds[g]:bounds[g + 1]]`` are image ``g``'s rows.  Memoized on the
    selection's own dict — the claim and the cluster test both walk every image
    of a large observation array, and a per-image mask scan is quadratic."""
    if "_img_rows" not in data:
        obs_i = data["obs_i"]
        order = np.argsort(obs_i, kind="stable")
        data["_img_rows"] = (
            order,
            np.searchsorted(obs_i[order], np.arange(data["n_img"] + 1)),
        )
    return data["_img_rows"]


def cell_size(xy):
    """One image's claim-grid cell: the MEDIAN NEAREST-NEIGHBOUR distance among
    the retained members' keypoints there.

    Coverage measured at the spacing the matcher actually sampled the scene at
    — fine on dense texture, coarse on sparse — with the capture's pixel scale
    divided out.  Returns 0 when the image resolves no spacing at all."""
    from scipy.spatial import cKDTree

    d = cKDTree(xy).query(xy, k=2)[0][:, 1]
    cell = float(np.median(d))
    if cell > 0:
        return cell
    # More than half the members coincide (duplicate detections on one
    # keypoint), so the median spacing is zero and the grid would degenerate to
    # the keypoints themselves.  The smallest spacing the image DOES resolve is
    # still a measurement of its sampling; when every member coincides there is
    # no spacing to measure and the image claims nothing.
    pos = d[d > 0]
    return float(pos.min()) if len(pos) else 0.0


def cell_codes(xy, cell, cols):
    """Grid cell index per keypoint, in one flat code per (row, column).

    Columns are clamped into the grid so the code stays injective; rows are
    not, so a keypoint past the last stamped row simply matches no claimed
    cell.  Stamping and testing share this function — a grid is only a claim
    if both sides read it the same way."""
    cx = np.clip((xy[:, 0] / cell).astype(np.int64), 0, cols - 1)
    cy = np.maximum((xy[:, 1] / cell).astype(np.int64), 0)
    return cy * cols + cx


def claim_grids(retained, data):
    """The claim ONE set of retained clusters stamps, image by image.

    The claim is an OCCUPANCY GRID per image, not a pixel bitmap: the cell size
    is that image's median nearest-neighbour keypoint spacing among the
    retained members (`cell_size`), and a cell holding at least one of them is
    claimed.  An image with fewer than two retained members has no spacing to
    measure and claims nothing.

    The claim is TRANSITIVE over cluster membership: a retained cluster is an
    explained 3D point, so its members stamp in EVERY image they appear in,
    posed or not.  The members come off the selection handle's own arrays,
    which cover the whole image table, so a hypothesis that poses a handful of
    a long capture's frames still claims its structure's footprint
    capture-wide.

    Returns ``({image index: (cell, cols, codes)}, census)`` -- one member's
    claim, standing on its own, so a consumer can hold the claims of a chosen
    set of members rather than only their running sum."""
    obs_c, obs_uv = data["obs_c"], data["obs_uv"]
    order, bounds = image_rows(data)
    grids = {}
    n_members = 0
    areas = []
    for g in range(data["n_img"]):
        rows = order[bounds[g] : bounds[g + 1]]
        sel = rows[retained[obs_c[rows]]]
        if len(sel) < 2:
            continue
        xy = obs_uv[sel]
        cell = cell_size(xy)
        if cell <= 0:
            continue
        w, h = data["dims"][g]
        cols = max(1, int(np.ceil(w / cell)))
        codes = np.unique(cell_codes(xy, cell, cols))
        grids[g] = (cell, cols, codes)
        n_members += len(sel)
        areas.append(len(codes) * cell * cell / (w * h))
    census = {
        "n_retained": int(retained.sum()),
        "n_members": int(n_members),
        "n_images": len(grids),
        "mean_area": float(np.mean(areas)) if areas else 0.0,
    }
    return grids, census


def member_claim(res, data):
    """One committed hypothesis's OWN claim, and the census of it.

    The retained structure is every cluster with a finite position in the
    released geometry's FULL triangulation (``claim_pts``, not the BA row
    budget's subset — the budget is a solver-cost control, and the
    observations it leaves out are read by the same geometry all the same).

    The retained mask is left on ``res`` so a consumer that later cuts frames
    out of the member can RESTATE the claim on what survives (`core_claim`)
    instead of standing on the footprint the whole member stamped."""
    retained = np.isfinite(res["claim_pts"][:, 0])
    res["claim_retained"] = retained
    return claim_grids(retained, data)


def core_claim(res, data, keep_frames, min_obs, drop_clusters=None):
    """The claim a member restates on what a cut LEFT it.

    The member's own retained clusters, re-counted on the surviving frames:
    a cluster the core no longer sees ``min_obs`` times is no longer an
    explained point, so it stops claiming.  Those are the first two steps of
    the core a trim states (`Member.restricted` in the battery), applied to the
    claim triangulation rather than to the released one, so the restatement
    lives in the same cluster space the original claim was stamped from.

    ``drop_clusters`` names the clusters a POINT CULL removed, in that same
    space: a culled point is not an explained point either, and it stops
    claiming for the same reason a starved one does."""
    retained = np.asarray(res["claim_retained"], bool).copy()
    if drop_clusters is not None and len(drop_clusters):
        drop = np.asarray(sorted(int(k) for k in drop_clusters), np.int64)
        drop = drop[(drop >= 0) & (drop < len(retained))]
        retained[drop] = False
    posed = np.zeros(data["n_img"], bool)
    keep = np.asarray(sorted(int(k) for k in keep_frames), np.int64)
    if len(keep):
        posed[keep] = True
    live = posed[data["obs_i"]]
    counts = np.bincount(data["obs_c"][live], minlength=data["n_cl"])
    retained &= counts >= int(min_obs)
    return claim_grids(retained, data)


def claims_union(member_grids):
    """The working claim map over a CHOSEN set of members.

    ``claims`` carries per data image index a LIST of grids — each hypothesis
    stamps into its own grid geometry, and the cluster test evaluates a member
    against every grid its image carries.  The test ORs over that list
    (`unclaimed_clusters`), so the map is order-free in what it answers; the
    members' own order is preserved all the same, because it is the order the
    set was committed in."""
    claims = {}
    for grids in member_grids:
        for g, grid in grids.items():
            claims.setdefault(g, []).append(grid)
    return claims


def claim_coverage(res, data, claims):
    """Stamp a committed hypothesis's claim into ``claims``.

    The member's own claim (`member_claim`), merged into the running map the
    next complement is formed from, and left on ``res`` under
    ``claim_grids`` so a consumer can re-form that map over a subset of the
    set."""
    t0 = time.perf_counter()
    grids, census = member_claim(res, data)
    res["claim_grids"] = grids
    for g, grid in grids.items():
        claims.setdefault(g, []).append(grid)
    print(
        f"coverage claim: {census['n_retained']} retained clusters, "
        f"{census['n_members']} members stamped over {census['n_images']} "
        f"images at "
        f"{100 * census['mean_area'] if census['n_images'] else 0.0:.1f}% mean "
        f"claimed area in {time.perf_counter() - t0:.1f}s; {len(claims)} images "
        f"now carry a claim [{elapsed():.1f}s]"
    )


def unclaimed_clusters(data, claims):
    """The clusters the accumulated claim leaves unexplained, plus the number
    of claimed members.

    A cluster is claimed when MORE THAN HALF of its members fall in claimed
    cells of their images, tested against every grid the member's image
    carries."""
    obs_c, obs_uv = data["obs_c"], data["obs_uv"]
    order, bounds = image_rows(data)
    claimed = np.zeros(len(obs_c), bool)
    for g, grids in claims.items():
        rows = order[bounds[g] : bounds[g + 1]]
        if not len(rows):
            continue
        xy = obs_uv[rows]
        hit = np.zeros(len(rows), bool)
        for cell, cols, codes in grids:
            code = cell_codes(xy, cell, cols)
            k = np.minimum(np.searchsorted(codes, code), len(codes) - 1)
            hit |= codes[k] == code
        claimed[rows] = hit
    n_cl = data["n_cl"]
    sizes = np.bincount(obs_c, minlength=n_cl).astype(np.float64)
    hits = np.bincount(obs_c, weights=claimed.astype(np.float64), minlength=n_cl)
    return np.nonzero(hits <= 0.5 * sizes)[0], int(claimed.sum())


def complement_selection(handle, survivors):
    """The next hypothesis's admission: ``handle`` minus the claimed clusters,
    as a cluster-id restriction of the stage's own selection handle.

    A complement is therefore an ordinary derived selection — it carries
    provenance, and the downstream stages read it exactly like the unrestricted
    admission.  No stage applies a claim predicate of its own."""
    nxt = handle.select_clusters(
        min_span=_LOAD_CTX["min_span"],
        restrict_cluster_ids=[int(c) for c in survivors],
    )
    return nxt, repackage_selection(nxt, _LOAD_CTX["names"], _LOAD_CTX["dims"])


def release_path(rung, idx):
    """Where a committed hypothesis's release is written: ``h<NN>.sfmr`` in
    the STAGING directory, so the product's file names carry no stamp and a
    crashed run cannot leave a half-written product where a reader looks."""
    return rung.stage / f"h{idx:02d}.sfmr"


def write_finite_release(idx, res, data, out):
    """A finite hypothesis's release: a RELEASE-GRADE reconstruction of its
    poses and its retained structure.

    Every committed hypothesis, the winner included, so the alternatives the
    loop developed stay inspectable after every run.  Release-grade is poses
    and points: no consensus bitmaps and no patch frames.  Instrumentation
    must never kill the run it instruments, so a failure is a one-line warning.

    The artifact is written under the CAPTURE'S OWN camera model, which is what
    the shared camera context carries: a fisheye capture's hypotheses densify
    and reproject through the equidistant context, never the pinhole default.

    Returns the path written, or None when there was no reconstruction to write
    (a hypothesis with no multi-view point) — the manifest records which."""
    B = bootstrap_module()
    # The hypothesis's own LENS installed for the write, and taken back out
    # after: the writer stamps whatever camera the context carries, and each
    # hypothesis carries its own.  A refusal installs the spline model with
    # zero coefficients, which is the base map bit for bit, so the artifact is
    # what it always was apart from the camera record.
    lens, prior = res.get("lens"), B.camera_context()
    try:
        if lens is not None:
            B.set_camera_context(
                B.spline_model()[0],
                float(lens["f_chart"]),
                bspline=lens["coeffs"],
                d_max=lens["d_max"],
            )
        written = write_finite_body(B, idx, res, data, out)
        # THE REFUSED ARM, beside the release it lost to.  The verdict is the
        # zero spline in the release; this is the lens that verdict rejected,
        # written as the full reconstruction acceptance would have shipped so a
        # human can open the two side by side and say whether the bar was
        # right.  A rung that keeps only its winners cannot have its bars
        # revised, and these bars are new.
        ref = (lens or {}).get("refused") or {}
        if ref.get("release_pts") is not None:
            arm_out = out.with_name(f"{out.stem}-spline-refused.sfmr")
            cam = ref["camera"]
            B.set_camera_context(
                cam["model"],
                float(ref["f_chart"]),
                bspline=np.asarray(cam["params"]["coefficients"], dtype=np.float64),
                d_max=float(lens["d_max"]),
            )
            rv, tv, pd = _snap_full_frame(
                data,
                res["keep"],
                ref["rvec"],
                ref["tvec"],
                res["posed"],
                float(ref["f_chart"]),
            )
            arm_res = dict(
                res,
                f=float(ref["f_chart"]),
                f_released=float(ref["f_chart"]),
                rvec_full=rv,
                tvec_full=tv,
                posed_full=pd,
                release_pts=ref["release_pts"],
                flags=[*res["flags"], f"spline_refused_{ref['reason']}"],
            )
            ref["file"] = getattr(
                write_finite_body(B, f"{idx}-spline-refused", arm_res, data, arm_out),
                "name",
                None,
            )
        return written
    finally:
        B.set_camera_context(
            prior["model"],
            prior["focal"],
            bspline=prior["bspline"],
            d_max=prior["d_max"],
        )


def write_finite_body(B, idx, res, data, out):
    """`write_finite_release` with the camera context already installed."""
    return B.seed_snapshot(
        f"hypothesis-{idx}",
        data,
        res["f"],
        res["rvec_full"],
        res["tvec_full"],
        # The structure in the space the SOLVE produced it (`release_data`
        # goes with it), which is the pass's own unless a group-local
        # re-admission gave this hypothesis a denser working set.
        res.get("release_pts", res["claim_pts"]),
        res["posed_full"],
        extra_tool_options={
            "hypothesis_index": str(idx),
            "focal_released_px": f"{res['f_released']:.3f}",
            "inlier_fraction": f"{res['inl']:.4f}",
            "confidence_flags": "|".join(res["flags"]) or "ok",
            "qualified": str(qualifies(res)),
        },
        path=out,
    )


def write_rotation_release(
    idx, data, f_rot, res_obs, keep, rvec, tvec, dirs, f_src, out
):
    """A rotation-only layer's release: the same release-grade writer, with the
    point block promoted to INFINITY afterwards.

    The writer stores Euclidean positions, so the directions go in as unit
    vectors at ``w = 1`` and the saved cloud is re-stated homogeneously with
    ``w = 0`` (the world rotation the writer applies is a rotation, so a unit
    direction reaches the canonical frame still a unit direction).  That is the
    whole difference between this artifact and a finite one: same poses, same
    tracks, same colors, and a cloud that claims bearing without depth."""
    B = bootstrap_module()
    try:
        recon = B.save_sfmr(
            data,
            f_rot,
            rvec,
            tvec,
            dirs,
            keep,
            res_obs,
            out,
            tool_options={
                "hypothesis_index": str(idx),
                "focal_released_px": f"{f_rot:.3f}",
                "structure_model": "rotation_only",
                "focal_source": f_src,
                "confidence_flags": "rotation_only",
                "qualified": "False",
            },
            quiet=True,
        )
        xyzw = np.asarray(recon.positions_xyzw, dtype=np.float64).copy()
        norm = np.linalg.norm(xyzw[:, :3], axis=1, keepdims=True)
        xyzw[:, :3] /= np.maximum(norm, 1e-12)
        xyzw[:, 3] = 0.0
        recon.clone_with_changes(positions=np.ascontiguousarray(xyzw)).save(str(out))
        print(f"  [hypothesis-{idx} release: {len(xyzw)} points, all at infinity]")
        return out
    except Exception as exc:  # noqa: BLE001 -- instrumentation never kills the run
        print(f"  [rotation-only release FAILED: {type(exc).__name__}: {exc}]")
        return None


def write_relaxed_release(idx, res, tool_options, out):
    """A relaxed member's release: the same release-grade writer, under the
    lens the relaxation settled on, with the at-infinity rows promoted
    afterwards.

    A relaxed member is a MIXED cloud -- finite positions where its baselines
    priced a depth, unit bearings where they could not -- so unlike a
    rotation-only release only part of the point block is re-stated at
    ``w = 0``.  ``alive`` maps a written row back to the cluster it came from,
    which is what says which part.

    The lens is installed in the camera context for the write and taken back
    out in ``finally``: the writer stamps whatever camera the context carries,
    and the next hypothesis must not write under this one's."""
    B = bootstrap_module()
    lens, prior = res.get("lens"), B.camera_context()
    try:
        if lens is not None:
            B.set_camera_context(
                lens["model"],
                float(lens["f_chart"]),
                bspline=np.asarray(lens["coeffs"], dtype=np.float64),
                d_max=float(lens["d_max"]),
            )
        # The CHART focal, which is what the installed model is parameterized
        # by; the equivalent focal the manifest reports is a reading of the
        # composite map, not a parameter of it.
        f_write = float(res["f_released"] if lens is None else lens["f_chart"])
        recon, alive, _posed_img = B.save_sfmr(
            res["data"],
            f_write,
            res["rvec_full"],
            res["tvec_full"],
            res["release_pts"],
            res["keep"],
            res["res_obs"],
            out,
            return_alive=True,
            tool_options=tool_options,
            quiet=True,
            operation="seed-relaxed",
        )
        inf = np.asarray(res["at_inf"], dtype=bool)[alive]
        if inf.any():
            xyzw = np.asarray(recon.positions_xyzw, dtype=np.float64).copy()
            norm = np.linalg.norm(xyzw[inf, :3], axis=1, keepdims=True)
            xyzw[inf, :3] /= np.maximum(norm, 1e-12)
            xyzw[inf, 3] = 0.0
            recon.clone_with_changes(positions=np.ascontiguousarray(xyzw)).save(
                str(out)
            )
        print(
            f"  [hypothesis-{idx} release: {len(alive)} points, "
            f"{int(inf.sum())} at infinity]"
        )
        return out
    except Exception as exc:  # noqa: BLE001 -- instrumentation never kills the run
        print(f"  [relaxed release FAILED: {type(exc).__name__}: {exc}]")
        return None
    finally:
        B.set_camera_context(
            prior["model"],
            prior["focal"],
            bspline=prior["bspline"],
            d_max=prior["d_max"],
        )


def commit_hypothesis(rung, idx, res, write, model="finite", f_source=None, extra=None):
    """THE seam every committed hypothesis passes through: finite winners,
    ladder runner-ups and rotation-only layers alike.

    It allocates the release path, calls ``write(out)`` to produce the
    artifact, and records the manifest entry.  One seam means one place where a
    hypothesis becomes part of the product, so a model that joins the set later
    inherits the naming, the provenance and the schema instead of restating
    them.

    The entry carries what rung 2 needs from this hypothesis alone: its model
    and (for the far layers) its scope and the sibling it pairs with, its
    camera, its metrics and flags, the admission its solve ran on, and the
    PROVENANCE of its geometry -- the frames it was seeded from and the frames
    it actually posed.  ``f`` stays beside the camera block for one
    transition."""
    out = release_path(rung, idx)
    release = write(out)
    points = None
    if release is not None:
        try:
            from sfmtool.reconstruction import SfmrReconstruction

            points = int(SfmrReconstruction.load(str(release)).point_count)
        except Exception as exc:  # noqa: BLE001 — a manifest field, never the run
            print(f"  [rung1: could not read {Path(release).name}: {exc}]")
    # THE CAMERA the hypothesis shipped, and the two focals that describe it.
    # `f` is the EQUIVALENT focal -- the best base-model fit of the composite
    # map over the observed field -- because that is the quantity comparable
    # across hypotheses and against the capture-level vote once coefficients
    # exist.  `f_chart` is the raw chart focal the model carries; under the
    # center-anchored gauge it trades against the coefficients, so two lenses
    # with the same optics can report different chart focals and comparing
    # those compares parameterizations.  They are equal, and `f_chart` absent,
    # whenever the spline is all zeros.
    lens = res.get("lens")
    f = float(res["f_released"] if lens is None else lens["f_eq"])
    if lens is None:
        # No lens rung adopted anything, so the hypothesis shipped the context's
        # own model at zero knots -- its chart's base map, described by the focal
        # alone.
        camera = {
            "model": bootstrap_module().spline_model()[0],
            "params": {"focal_length": f},
        }
    else:
        cam_model, d_key, _ = bootstrap_module().spline_model()
        camera = {
            "model": cam_model,
            "params": {
                "focal_length": float(lens["f_chart"]),
                d_key: float(lens["d_max"]),
                "coefficients": [float(c) for c in lens["coeffs"]],
            },
            "focal_length_is": "chart focal; the entry's `f` is the equivalent",
            "accepted": bool(lens["accepted"]),
        }
    posed = res.get("posed_full")
    posed = res["posed"] if posed is None else posed
    seed = res.get("seed_frames")
    entry = {
        "idx": int(idx),
        "model": model,
        "f": f,
        # The lens this hypothesis was released under, whole.
        "camera": camera,
        "inlier_pct": 100.0 * float(res["inl"]),
        "posed": int(np.asarray(posed).sum()),
        "reach": float(res["reach"]),
        "flags": list(res["flags"]),
        "qualified": bool(qualifies(res)),
        "points": points,
        "release_file": None if release is None else Path(release).name,
        # PROVENANCE: which frames this geometry came from and which it reached.
        "seed_frames": None if seed is None else [int(k) for k in seed],
        "posed_frames": [int(k) for k in np.nonzero(np.asarray(posed))[0]],
    }
    # THE LADDER RECORD, advisory throughout: where the score put this
    # candidate, how many duplicate finalists collapsed into it, and the two
    # evidence channels the retired indictments used to gate on.  They are
    # corroboration for whatever reads the set, not verdicts taken here.
    entry["ladder_rank"] = int(res.get("ladder_rank", 0))
    if res.get("collapsed"):
        entry["ladder_collapsed"] = int(res["collapsed"])
    if res.get("rotation_disagreement_deg") is not None:
        entry["rotation_disagreement_deg"] = float(res["rotation_disagreement_deg"])
    if res.get("far_beyond_at_ladder") is not None:
        entry["far_beyond_at_ladder"] = int(res["far_beyond_at_ladder"])
    # The arm the keep-best refused, and why: the camera it would have shipped,
    # the file it was written to, and the numbers the verdict was taken on.  A
    # reader can open that file against the release and judge the bar.
    ref = (lens or {}).get("refused")
    if ref is not None:
        entry["spline_refused"] = {
            k: v
            for k, v in ref.items()
            if k not in ("rvec", "tvec", "pts", "release_pts")
        }
    if lens is not None and lens["f_chart"] != f:
        # Only where the two differ, which is only where coefficients live.
        entry["f_chart"] = float(lens["f_chart"])
    if f_source is not None:
        entry["f_source"] = f_source
    # What the SOLVE's own admission was, when it was not the global one: the
    # global block describes the capture's cut, this describes the set this
    # hypothesis actually worked with.
    if res.get("local_admission"):
        entry["local_admission"] = res["local_admission"]
    entry.update(extra or {})
    rung.hypotheses.append(entry)
    return release


# ── The candidate-evaluation battery ────────────────────────────────────────
#
# THE SET IS THE PRODUCT, and a set without evidence about its members is a
# list.  When the loop has committed everything it is going to commit, every
# member is measured once, here, and the readings ride in the member's own
# manifest entry: a later selection pass ranks, refuses and trims on stored
# evidence instead of re-opening artifacts and re-deriving it.
#
# The battery lives in `seed_candidate_eval`, which sees only finished arrays
# and its own fixed seeds.  It NEVER perturbs the run: it draws from no RNG the
# reconstruction path consumes, mutates nothing it is handed, and writes only
# manifest and evolution fields, so a released `.sfmr` is byte-identical
# whether it ran or not.


def relax_on():
    """Whether the RELAXATION rung runs this session (``SFMTOOL_RELAX``).

    The question is the package's own; it is asked through here so the
    hypothesis loop can hold the far layers for the rung without importing the
    rest of it."""
    import seed_relax

    return seed_relax.relax_on()


def capture_floors(blocks):
    """The capture's own conditioning floors, off the members already measured.

    The battery's hold-out gates are quantiles of the CAPTURE's own per-frame
    readings pooled over its members, so a second call measuring more members
    would re-derive them on a different population and move the readings of the
    members already measured.  The relaxed members are therefore measured with
    these passed in -- conditioning respected, never re-derived, which is
    exactly what ``evaluate``'s ``floors`` argument is for."""
    out = {
        "inlier_floor": None,
        "rot_inlier_floor": None,
        "rot_support_spread_bar": None,
    }
    for b in blocks.values():
        sr = b.get("self_resection") or {}
        rr = b.get("rot_self_resection") or {}
        if out["inlier_floor"] is None and sr.get("inlier_floor") is not None:
            out["inlier_floor"] = float(sr["inlier_floor"])
        if out["rot_inlier_floor"] is None and rr.get("inlier_floor") is not None:
            out["rot_inlier_floor"] = float(rr["inlier_floor"])
        if (
            out["rot_support_spread_bar"] is None
            and rr.get("support_spread_bar_deg") is not None
        ):
            out["rot_support_spread_bar"] = float(rr["support_spread_bar_deg"])
    return out


@timed("relax_far_layers")
def relax_far_layers(rung, data_full, layers=None, opts=None):
    """THE RELAXATION RUNG: a finite sibling for every rotation-only member.

    A rotation-only member claims bearing without range, and the observations
    its model REFUSED are the near points that carry its baselines.  The rung
    turns those rows into camera centres and finite depths, fills the result in
    from the source clusters the member's admission never held, reads a lens on
    it, and commits it as a member BESIDE the original
    (``specs/core/geometry/seed-relaxation.md``).

    It runs here, as rung 1's last exploration phase, because this is the only
    place that holds both halves of what it needs: the far layers' own arrays,
    which ``attach_evaluation`` clears as soon as it has read them, and the
    pre-restriction selection handle the fill-in reads its clusters from.  The
    relaxed member enters the set through the one seam every hypothesis passes
    through, so it inherits the naming, the release path and the schema.

    Nothing about the member it read changes: the rotation-only entry, its
    release file and its channels stand, and it gains only a back-pointer to
    the sibling -- or, where the chain refused, the reason.

    ``layers`` names which far-field members to relax, defaulting to every one
    the rung holds; a driver that builds far layers a round at a time relaxes
    that round's own, and ``opts`` the chain's options, defaulting to the
    environment's."""
    import seed_candidate_eval as EV
    import seed_relax
    from seed_relax import release as RELEASE, timing as RELAX_TIMING

    # The chain reports each of its stages, and each adjustment inside them, to
    # whoever asks; this run's collector is who asks.
    RELAX_TIMING.install(add_timing)
    opts = seed_relax.options() if opts is None else opts
    by_idx = {int(h["idx"]): h for h in rung.hypotheses}
    idx = len(rung.hypotheses)
    t0 = elapsed()
    n_ok = n_ref = 0
    for layer in list(rung.far_layers if layers is None else layers):
        src = by_idx.get(int(layer["idx"]), {})
        ld = layer["data"]
        scope = src.get("scope", "capture")
        print(
            f"\n=== hypothesis {idx}: the relaxation of h{layer['idx']} "
            f"({scope}, {int(np.asarray(layer['posed']).sum())} posed frames) ==="
        )
        # A FRESH member: the chain extends the one it is handed with the
        # clusters the fill-in admits, and the battery's own far-layer member
        # is built later from these same arrays.
        m = EV.Member(
            int(layer["idx"]),
            "rotation_only",
            data_full["names"],
            make_cam(float(layer["f"])),
            float(layer["f"]),
            layer["rvec"],
            layer["tvec"],
            layer["posed"],
            layer["dirs"],
            (ld["obs_c"], ld["obs_i"], ld["obs_uv"], ld.get("obs_f")),
            shapes=ld.get("obs_shape"),
            keep=layer["keep"],
        )
        try:
            result = seed_relax.run(m, rung.handle, opts)
        except Exception as exc:  # noqa: BLE001 -- a rung never kills the run
            print(f"  [relaxation FAILED: {type(exc).__name__}: {exc}]")
            result = seed_relax.pipeline.RelaxResult(
                refused=f"{type(exc).__name__}: {exc}"
            )
        block = _jsonable(RELEASE.relaxation_block(result))
        if not result.ok:
            src["relaxation"] = block
            n_ref += 1
            print(
                f"hypothesis {idx} (relaxed): the chain refused "
                f"({result.refused}); nothing committed [{elapsed():.1f}s]"
            )
            continue
        frames = np.sort(np.asarray([int(j) for j in result.state["frames"]], np.int64))
        res = RELEASE.relaxed_res(
            result, ld, capture_reach(frames), f_source=src.get("f_source")
        )
        tool_opts = RELEASE.tool_options(
            result,
            idx,
            paired_with=int(layer["idx"]),
            scope=scope,
            f_source=src.get("f_source"),
        )
        res["release_file"] = commit_hypothesis(
            rung,
            idx,
            res,
            lambda out, i=idx, r=res, t=tool_opts: write_relaxed_release(i, r, t, out),
            model="relaxed",
            f_source=src.get("f_source"),
            extra={
                "paired_with": int(layer["idx"]),
                "scope": scope,
                "relaxation": block,
            },
        )
        src["relaxed_as"] = int(idx)
        rung.relaxed_layers.append({"idx": int(idx), "res": res, "result": result})
        c = result.census
        print(
            f"hypothesis {idx} committed: f {res['f_released']:.1f} px "
            f"(relaxed from h{layer['idx']}), inlier<2px {100 * res['inl']:.1f}%, "
            f"{res['kept']} posed, reach {100 * res['reach']:.0f}% "
            f"(capture-level), flags relaxed, qualified False"
        )
        print(
            f"  relaxed ({scope}, paired with h{layer['idx']}): "
            f"{c['n_finite_final']} finite of {c['n_points_final']} points "
            f"(+{(c.get('fill') or {}).get('n_added', 0)} clusters filled in), "
            f"early release {c.get('early_release')}, late release "
            + ("applied" if (c.get("late_release") or {}).get("applied") else "held")
            + f", reproj med {c.get('reproj_final_med_px')} px "
            f"[{elapsed():.1f}s]"
        )
        idx += 1
        n_ok += 1
    print(
        f"\nseed relaxation: {n_ok} relaxed members committed, {n_ref} refused "
        f"[{elapsed():.1f}s, +{elapsed() - t0:.1f}s]"
    )


def member_camera(res):
    """The camera a committed hypothesis was released under.

    The same one `write_finite_release` installs for the artifact: the
    hypothesis's own lens where it carries coefficients, the context's own model
    at zero knots otherwise.  A refusal ships a zero spline, which is the chart's
    base map bit for bit."""
    lens = res.get("lens")
    return make_cam(float(res["f_released"])) if lens is None else evo_lens_cam(lens)


def member_focal_eq(res):
    """The hypothesis's EQUIVALENT focal — what the manifest reports as `f`."""
    lens = res.get("lens")
    return float(res["f_released"] if lens is None else lens["f_eq"])


def peer_records(hyps):
    """Peer corroboration: each member against every sibling on shared frames.

    Gauge-free by construction (relative rotations only) and the one channel
    that says anything about a member's RELATION to its rivals — how far the
    two stand apart where they overlap, and how much of each other's posed sets
    they cover.  Cheap: the set is capped at the candidate budget.

    Keyed by MANIFEST index, which is the name every other record uses for a
    member; a driver that commits other models between passes leaves the finite
    candidates at positions that are no longer their index."""
    out = {int(h["idx"]): [] for h in hyps}
    for a, b in itertools.combinations(range(len(hyps)), 2):
        n_sh, deg = rotation_disagreement(hyps[a], hyps[b])
        pa = np.asarray(hyps[a]["posed_full"])
        pb = np.asarray(hyps[b]["posed_full"])
        jac = float((pa & pb).sum()) / max(int((pa | pb).sum()), 1)
        for x, y in ((a, b), (b, a)):
            out[int(hyps[x]["idx"])].append(
                {
                    "vs_hypothesis": int(hyps[y]["idx"]),
                    "vs_serial": hyps[y].get("evo"),
                    "shared_frames": int(n_sh),
                    "rot_disagreement_deg": deg,
                    "posed_jaccard": jac,
                    "distinct": bool(deg is not None and deg > POSE_DISAGREE_DEG),
                }
            )
    agg = {}
    for k, rows in out.items():
        deg = [r["rot_disagreement_deg"] for r in rows if r["rot_disagreement_deg"]]
        agg[k] = {
            "n_peers": len(rows),
            "rot_disagreement_min": min(deg) if deg else None,
            "rot_disagreement_max": max(deg) if deg else None,
            "n_distinct": sum(1 for r in rows if r["distinct"]),
            "peers": rows,
        }
    return agg


def eval_image_source():
    """Read one of the capture's images as grayscale, by its relative path.

    The photometric witness is the one channel that consults the pixels rather
    than the arrays; everything else the battery reads is already in memory.
    A capture whose images cannot be opened records the channel unmeasurable."""
    try:
        import cv2
    except ImportError:
        return None
    ws = WS.resolve()

    def load(name):
        img = cv2.imread(str(ws / name), cv2.IMREAD_GRAYSCALE)
        return None if img is None else img.astype(np.float32)

    return load


def write_member_arrays(stage, members):
    """Ship each measured member's own arrays beside the release set.

    The battery's channels are aggregates; a selection pass that cuts frames
    out of a member has to measure what is left, and an aggregate taken before
    the cut cannot answer that.  So the arrays the battery was handed ride
    along in one compressed sidecar -- keypoints, shapes, structure, poses,
    membership -- and a later pass states the surviving core as a member and
    measures it.  Written beside the product, never into a release: no
    `.sfmr` gains a byte from this."""
    import zlib

    import seed_candidate_eval as EV

    blob = {}
    meta = {}
    for m in members:
        d = EV.member_arrays(m)
        key = f"m{d['idx']:04d}"
        meta[key] = {
            "idx": d["idx"],
            "model": d["model"],
            "camera": d["camera"],
            "f_eq": d["f_eq"],
        }
        blob[f"{key}__rvec"] = np.asarray(d["rvec"], np.float64)
        blob[f"{key}__tvec"] = np.asarray(d["tvec"], np.float64)
        blob[f"{key}__posed"] = np.asarray(d["posed"], bool)
        if d["pts"] is not None:
            blob[f"{key}__pts"] = np.asarray(d["pts"], np.float64)
        blob[f"{key}__obs_c"] = np.asarray(d["obs_c"], np.int32)
        blob[f"{key}__obs_i"] = np.asarray(d["obs_i"], np.int32)
        blob[f"{key}__obs_uv"] = np.asarray(d["obs_uv"], np.float64)
        if d["obs_f"] is not None:
            blob[f"{key}__obs_f"] = np.asarray(d["obs_f"], np.int32)
        if d["obs_shape"] is not None:
            blob[f"{key}__obs_shape"] = np.asarray(d["obs_shape"], np.float32)
        blob[f"{key}__keep"] = np.asarray(d["keep"], bool)
    names = list(members[0].names) if members else []
    blob["_meta"] = np.frombuffer(
        zlib.compress(json.dumps({"names": names, "members": meta}).encode("utf-8"), 6),
        dtype=np.uint8,
    )
    np.savez_compressed(Path(stage) / "member_arrays.npz", **blob)


@timed("eval_pair_obs")
def eval_pair_obs(rung, data_full):
    """THE WITNESS'S EVIDENCE: the capture's full pair graph where the coarse
    cut dropped part of it, the solve's own admission where it did not.

    Read once per run and released from the rung as it is read, so the arrays
    the vote kept alive for the battery do not outlive the one reader they were
    kept for.  A driver that measures in rounds holds the value it got."""
    pair_obs = tuple(rung.eval_obs) or (
        data_full["obs_c"],
        data_full["obs_i"],
        data_full["obs_uv"],
    )
    rung.eval_obs = ()
    return pair_obs


@timed("measure_members")
def measure_members(
    rung,
    hyps,
    data_full,
    f_vote,
    pair_obs,
    layers=None,
    relaxed_layers=None,
    floors=None,
):
    """Measure the given members on the battery's channels.

    ``hyps`` are the FINITE candidates to measure, ``layers`` the far-field
    ones and ``relaxed_layers`` the relaxed siblings; the last two default to
    everything the rung is holding.  A driver measuring one round at a time
    passes the round's own slices and its own ``floors``, so the capture's
    conditioning is respected rather than re-derived on each round's smaller
    population (the same reason the relaxed members are measured in a second
    call below).

    Returns ``(blocks, members)`` -- the channels by member index, and the
    battery's own member views in measurement order, which is what the arrays
    sidecar ships."""
    import seed_candidate_eval as EV

    layers = rung.far_layers if layers is None else layers
    relaxed_layers = rung.relaxed_layers if relaxed_layers is None else relaxed_layers
    members = []
    for res in hyps:
        d = res.get("release_data") or res["data"]
        members.append(
            EV.Member(
                int(res["idx"]),
                "finite",
                data_full["names"],
                member_camera(res),
                member_focal_eq(res),
                res["rvec_full"],
                res["tvec_full"],
                res["posed_full"],
                res.get("release_pts"),
                (d["obs_c"], d["obs_i"], d["obs_uv"], d.get("obs_f")),
                shapes=d.get("obs_shape"),
            )
        )
    # THE FAR-FIELD LAYERS, measured on their own model.  A rotation-only
    # member is a candidate like any other -- on a panorama capture it is
    # the RIGHT one -- so it is judged, not waved through.
    for layer in layers:
        ld = layer["data"]
        members.append(
            EV.Member(
                layer["idx"],
                "rotation_only",
                data_full["names"],
                make_cam(layer["f"]),
                layer["f"],
                layer["rvec"],
                layer["tvec"],
                layer["posed"],
                layer["dirs"],
                (ld["obs_c"], ld["obs_i"], ld["obs_uv"], ld.get("obs_f")),
                shapes=ld.get("obs_shape"),
                keep=layer["keep"],
            )
        )
    # THE RELAXED MEMBERS, on the FINITE channels.  A relaxed member has
    # depth where its baselines priced one, so the questions a rotation
    # cannot answer are exactly the ones it now can; its remaining bearings
    # are stated as no finite position, so a channel that reads structure
    # reads only what the member actually placed.
    relaxed = []
    for rl in relaxed_layers:
        r = rl["res"]
        d = r["data"]
        pts = np.asarray(r["release_pts"], dtype=np.float64).copy()
        pts[np.asarray(r["at_inf"], dtype=bool)] = np.nan
        relaxed.append(
            EV.Member(
                rl["idx"],
                "finite",
                data_full["names"],
                member_camera(r),
                member_focal_eq(r),
                r["rvec_full"],
                r["tvec_full"],
                r["posed_full"],
                pts,
                (d["obs_c"], d["obs_i"], d["obs_uv"], d.get("obs_f")),
                shapes=d.get("obs_shape"),
                keep=r["keep"],
            )
        )
    by_idx = EV.evaluate(
        members, f_vote, pair_obs=pair_obs, images=eval_image_source(), floors=floors
    )
    # Measured in a SECOND call, on the floors the first one drew.  The
    # hold-out gates are quantiles of the capture's own pooled per-frame
    # readings, so measuring the relaxed members in the same call would
    # re-draw those floors and move every member already measured; the
    # relaxed members are a later population of the same capture, and they
    # are conditioned on it rather than allowed to redefine it.
    if relaxed:
        by_idx.update(
            EV.evaluate(
                relaxed,
                f_vote,
                pair_obs=pair_obs,
                images=eval_image_source(),
                floors=floors or capture_floors(by_idx),
            )
        )
    return by_idx, members + relaxed


@timed("attach_blocks")
def attach_blocks(rung, by_idx, f_vote, peers=None):
    """Attach the measured channels to each member's manifest entry.

    An entry the battery did not measure gets the reading its model supports
    and non-measurements for the rest.  ``peers`` is the peer-corroboration
    block per member, which is a reading of the WHOLE set and so is attached
    only once the set is final."""
    import seed_candidate_eval as EV

    for h in rung.hypotheses:
        idx = int(h["idx"])
        block = by_idx.get(idx)
        if block is None:
            # A far-field layer: the geometry channels ask questions a model
            # with no depth cannot answer, and the focal one it can.
            block = {"enabled": True, "model": h.get("model", "rotation_only")}
            block["focal_vote"] = EV.focal_vote_channel(h.get("f"), f_vote)
            for name in EV.GEOMETRY_CHANNELS + EV.ROTATION_CHANNELS:
                block[name] = {
                    "measurable": False,
                    "unmeasurable_reason": "layer_not_measured",
                }
        if peers is not None and idx in peers:
            block["peer_corroboration"] = peers[idx]
        h["evaluation"] = _jsonable(block)


@timed("finish_evaluation")
def finish_evaluation(rung, hyps, by_idx, peers, f_vote, t0):
    """The block that can only be taken over the FINAL set: the channels
    attached with peer corroboration, the corpus records, and the census.

    The rung's far-field and relaxed layer arrays are released here, so a
    driver that measures in rounds must reach this exactly once, after the last
    round."""
    attach_blocks(rung, by_idx, f_vote, peers)
    # The same channels into the corpus, under the candidate they belong to.
    if evo_on():
        for res in hyps:
            c = _EVO["cands"].get(res.get("evo"))
            k = int(res["idx"])
            if c is not None and k in by_idx:
                blk = dict(by_idx[k])
                blk["peer_corroboration"] = peers[k]
                c["evaluation"] = _jsonable(blk)
                c["peers"] = _jsonable(peers[k]["peers"])
    rung.far_layers = []
    rung.relaxed_layers = []
    n_ok = sum(
        1
        for h in rung.hypotheses
        if (h.get("evaluation") or {}).get("self_resection", {}).get("n_measured")
    )
    n_rot = sum(
        1
        for h in rung.hypotheses
        if (h.get("evaluation") or {}).get("rot_self_resection", {}).get("n_measured")
    )
    print(
        f"candidate evaluation: {len(rung.hypotheses)} members measured "
        f"({n_ok} finite with a hold-out reading, {n_rot} rotation-only) "
        f"[{elapsed():.1f}s, +{elapsed() - t0:.1f}s]"
    )


def attach_evaluation(rung, hyps, data_full, f_vote):
    """Measure every committed member and attach the channels to its records.

    The default driver's whole evidence phase, in one call: the set is final,
    so it is measured in one pass and finished in one.

    The manifest entry gains an ``evaluation`` block with the per-frame and
    per-held-out-image detail nested under it; the evolution record gains the
    same block, so the corpus and the product carry one story.  Instrumentation
    never kills the run it instruments: a failure is a one-line warning and an
    ``error`` field."""
    t0 = elapsed()
    pair_obs = eval_pair_obs(rung, data_full)
    peers = peer_records(hyps)
    try:
        by_idx, measured = measure_members(rung, hyps, data_full, f_vote, pair_obs)
        # The arrays the battery was handed, beside the product: what a
        # selection pass needs to measure a core it cut rather than to
        # re-aggregate readings taken before the cut.
        write_member_arrays(rung.stage, measured)
    except Exception as exc:  # noqa: BLE001 — evaluation never kills the run
        print(f"  [candidate evaluation FAILED: {type(exc).__name__}: {exc}]")
        for h in rung.hypotheses:
            h["evaluation"] = {
                "enabled": True,
                "error": f"{type(exc).__name__}: {exc}",
            }
        return
    finish_evaluation(rung, hyps, by_idx, peers, f_vote, t0)


def write_candidate_solves(rung, win, f_vote, n_votes, extra=None):
    """Swap the rung's product into place at ``sfmr/candidate_solves/``.

    THE DIRECTORY IS THE PRODUCT: a manifest naming every committed hypothesis
    and one release per entry, self-contained, with no other file to read and no
    stamp in any path.  The stamp is a field inside the manifest, so a new run
    replaces the whole directory rather than accumulating beside it.

    ATOMIC by construction: the releases were written into a staging sibling as
    they were committed, the manifest joins them there, and only then is the
    destination removed and the staging directory renamed onto it.  A reader
    therefore sees the previous product, or nothing, or this one -- never a
    partial set, and never a manifest naming a release that is not there.

    ``extra`` are manifest fields a driver adds about how the set was
    produced.  The default driver adds none."""
    manifest = {
        "stamp": rung.stamp,
        "top_n": rung.n,
        "n_clusters_total": rung.n_clusters_total,
        "n_clusters_kept": rung.n_clusters_kept,
        "min_kept_radius_px": rung.min_kept_radius_px,
        # The vote block is the REFEREE's reading, so it reports the admission
        # the referee actually measured: the full one, which the two
        # `measured_on_*` fields name.
        "vote": {
            "f": None if f_vote is None else float(f_vote),
            "n_votes": None if n_votes is None else int(n_votes),
            "parallax_poverty": float(rung.intrinsics["parallax_poverty"]),
            "measured_on_clusters": rung.vote_clusters,
            "measured_on_observations": rung.vote_observations,
        },
        "hypotheses": rung.hypotheses,
        # ADVISORY.  The ladder ranks, it does not decide: this names the entry
        # the rank put first, and nothing downstream is entitled to read it as
        # the answer.  The set is the product.
        "ladder_first": int(win),
        "elapsed_s": round(elapsed(), 3),
        # WHERE THAT TIME WENT, by phase: the buckets `timed` accumulated over
        # this run, widest first.  They nest and they do not cover everything,
        # so they are read as a breakdown and never summed (see `_TIMINGS`).
        "timings_s": timings_block(),
    }
    manifest.update(extra or {})
    (rung.stage / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    dest = WS / "sfmr" / "candidate_solves"
    if dest.exists():
        shutil.rmtree(dest)
    rung.stage.replace(dest)
    return dest


def finite_priced_rows(rvec, tvec, pts, posed, f, obs_c, obs_i, u, rows):
    """Which of ``rows`` a FINITE geometry prices within 2 px.

    The cross-layer materiality number is built on this: a far-field row the
    finite solve also explains is a shared observation, and one it does not is
    evidence the near layer had no way to hold.  All of ``pts``, ``obs_c`` and
    the pose arrays must be stated in one cluster and image space."""
    out = np.zeros(len(rows), bool)
    if pts is None or not len(rows):
        return out
    ok = posed[obs_i[rows]] & np.isfinite(pts[obs_c[rows], 0])
    if not ok.any():
        return out
    r = np.nonzero(ok)[0]
    sel = rows[r]
    xc = (
        Rotation.from_rotvec(rvec[obs_i[sel]]).apply(pts[obs_c[sel]]) + tvec[obs_i[sel]]
    )
    proj = make_cam(float(f)).ray_to_pixel_batch(np.ascontiguousarray(xc))
    res = np.linalg.norm(proj - u[sel], axis=1)
    out[r] = np.isfinite(res) & (res < 2.0)
    return out


def sibling_priced_rows(sib, data, rows):
    """`finite_priced_rows` for a committed hypothesis's released geometry.

    ``data`` must be the selection the sibling solved on, so the two read one
    cluster space; a sibling with no retained structure prices nothing."""
    return finite_priced_rows(
        sib["rvec_full"],
        sib["tvec_full"],
        sib.get("release_pts"),
        sib["posed_full"],
        sib["f"],
        data["obs_c"],
        data["obs_i"],
        data["obs_uv"],
        rows,
    )


def rotation_only_hypothesis(
    rung,
    idx,
    data,
    f_rot,
    f_source,
    scope="capture",
    images=None,
    paired_with=None,
    sib=None,
):
    """Commit a ROTATION-ONLY (far-field) reading as hypothesis ``idx``, or
    return None when the rotation fit has nothing to say.

    Two scopes, one mechanism.  ``capture`` reads the whole admission and asks
    what the capture's far field is; ``group`` is restricted to one finite
    hypothesis's own frames (``images``) and its own working set (``data``),
    and asks the same question of that seed's neighbourhood.  Every set of
    images has a near-field reading and a far-field one, and rung 1's job is to
    commit both cheaply rather than to choose.

    A group layer is fit INDEPENDENTLY, from the pair evidence alone -- never
    derived from its sibling's rotations.  That independence is the whole of
    its later value: a far layer whose rotations disagree with the finite
    solve's is evidence against that finite basin, and a layer inherited from
    the basin it is meant to referee could never say so.

    The model is that the camera turned and did not travel: one rotation per
    frame, every camera center at the same point, and one point per admitted
    cluster the model EXPLAINS, stored at INFINITY as the mean world-frame
    direction of its posed rays.  No baseline is fabricated and no depth is
    claimed.

    This is not a rival reading of the whole capture so much as a reading of the
    part of it the finite hypotheses cannot price.  Anything far enough away has
    no measurable baseline no matter how far the camera walked -- horizon,
    skyline, distant ridge -- and a triangulating pass must either drop it or
    stamp it at a fictitious depth (BadlandPanorama's releases put a shell at
    depth ~6900 from ~0.2 deg of implied parallax).  A rotation-only pass prices
    exactly that layer, and prices it as bearing without range, which is what it
    is.  Membership is therefore SELF-SELECTING and must stay so: the points are
    the clusters the rotation model explains at the same 2 px bar the finite
    hypotheses are scored on, and the clusters it cannot explain are the near
    objects, which are the finite hypotheses' to hold.  The two layers share a
    rotation frame and the release's own track identity, so a later rung can
    correlate them rather than choose between them.

    The reading is core's rotation-only start (`far_field_fit`): far-field
    ray-rotation edges averaged into one rotation per frame over the largest
    component, with no metric half.  That half is why neither `rotation_core`
    nor its ray twin can serve here: both fix a gauge on an epipolar pair,
    triangulate, and grow translations, and where the near field is thin or
    absent they return None rather than the rotations they already hold.  A
    model with no baseline has no scale to fix, so it needs no gauge pair.

    The focal is the capture-level vote's, not a scan's: the rotation model
    carries no depth for a focal scan to trade against, so the referee's number
    is the honest one and the manifest says where it came from.

    Metrics are the finite hypotheses': the same 2 px reprojection inlier
    fraction (over the member observations of the posed frames, under this
    model), the posed count, and coverage reach on the capture-level graph."""
    obs_c, obs_i, u = data["obs_c"], data["obs_i"], data["obs_uv"]
    n_img, n_cl = data["n_img"], data["n_cl"]
    # The pair budget is stated against the frames the fit may reach: the whole
    # image table for the capture layer, whose skeleton spanning n frames needs
    # n - 1 surviving edges (BadlandPanorama's top 120 pairs reached 7 of 370),
    # and the group's frames that carry evidence for a group layer.
    frames = None if images is None else np.asarray(images, dtype=np.int64)
    image_count = n_img if images is None else len(np.intersect1d(frames, obs_i))
    far = far_field_fit(obs_c, obs_i, u, n_img, n_cl, f_rot, image_count, frames)
    print(
        f"rotation-only skeleton ({scope}): {far['budget']} pair budget at a "
        f"floor of {far['floor']} shared clusters, {far['n_edges']} rotation "
        f"edges, {far['n_posed']} frames posed [{elapsed():.1f}s]"
    )
    if far["posed"] is None:
        print(
            f"hypothesis {idx} (rotation-only, {scope}): the rotation fit posed "
            f"{far['n_posed']} frames (< 3); not committed [{elapsed():.1f}s]"
        )
        return None
    # Poses: the averaged rotations, every camera center at the common origin.
    # A rotation-only model has no baseline, so none is invented.
    rvec, posed, dirs, res_obs = far["rvec"], far["posed"], far["dirs"], far["res"]
    tvec = np.zeros((n_img, 3))
    rows = np.nonzero(posed[obs_i])[0]
    res_live = res_obs[rows]
    # MEMBERSHIP IS THE MODEL'S OWN INLIER SET, at the same 2 px bar every
    # hypothesis is scored on.  A finite pass trims at 4 px because it has just
    # optimized the structure it is trimming; nothing is optimized here, and a
    # looser bar would let near objects -- which are the finite hypotheses' to
    # hold, and which a rotation cannot place -- into the far-field layer.
    keep = res_obs < 2.0
    n_alive = int((np.bincount(obs_c[keep], minlength=n_cl) >= 2).sum())
    if not n_alive:
        print(
            f"hypothesis {idx} (rotation-only, {scope}): no cluster is explained "
            f"in two posed frames; not committed [{elapsed():.1f}s]"
        )
        return None

    # Each direction is the mean of its posed rays, so no observation fits it
    # by construction and every row of the fraction is a measurement.
    inl = float((res_live < 2.0).sum() / max(len(res_live), 1))
    reach = capture_reach(np.nonzero(posed)[0])
    # CROSS-LAYER MATERIALITY: how much of what this layer prices its finite
    # sibling could not.  It is the number that says whether the far layer is
    # new evidence or a second reading of the same observations, and it is
    # reported rather than thresholded -- rung 1 commits the pair and lets the
    # measurement speak.
    extra = {"scope": scope}
    if paired_with is not None:
        extra["paired_with"] = int(paired_with)
    if sib is not None:
        extra["obs_beyond_sibling"] = int(
            ((res_live < 2.0) & ~sibling_priced_rows(sib, data, rows)).sum()
        )
    res = {
        "f_released": float(f_rot),
        "inl": inl,
        "posed": posed,
        "reach": float(reach),
        "flags": ["rotation_only"],
        "kept": int(posed.sum()),
        # No focal scan runs on this model (it has no depth to trade against
        # focal), so it declares no scan spread, and `qualifies` reads a
        # member with no scan as unqualified, as the rotation-only member is.
        "spread": None,
        # The frames this layer was restricted to, when it was: a group layer's
        # provenance is its sibling's frame set.
        "seed_frames": None if images is None else images,
        # Evidence channels the evolution corpus reads off the layer: its size
        # and the far field it prices that its finite sibling does not.
        "n_points_infinity": int(n_alive),
        "far_rows": int(len(rows)),
        "obs_beyond_sibling": extra.get("obs_beyond_sibling"),
    }
    # THE LAYER'S OWN ARRAYS, for the evaluation battery.  A rotation-only
    # member is measured on its own model -- hold-out rotation resection, a
    # rotation-only witness, the full-form warp, the parallax it left behind --
    # and the battery needs the same arrays this fit produced.  Held on the
    # rung, never written: `commit_hypothesis` builds the manifest entry from
    # named fields, so nothing here reaches the product.  The RELAXATION rung
    # reads the same arrays.
    rung.far_layers.append(
        {
            "idx": int(idx),
            "data": data,
            "f": float(f_rot),
            "rvec": rvec,
            "tvec": tvec,
            "posed": posed,
            "dirs": dirs,
            "keep": keep,
        }
    )
    res["release_file"] = commit_hypothesis(
        rung,
        idx,
        res,
        lambda out: write_rotation_release(
            idx, data, f_rot, res_obs, keep, rvec, tvec, dirs, f_source, out
        ),
        model="rotation_only",
        f_source=f_source,
        extra=extra,
    )
    print(
        f"hypothesis {idx} committed: f {f_rot:.1f} px ({f_source}), "
        f"inlier<2px {100 * inl:.1f}%, {int(posed.sum())} posed, "
        f"reach {100 * reach:.0f}% (capture-level), "
        f"flags rotation_only, qualified False"
    )
    print(
        f"  rotation-only ({scope}"
        + ("" if paired_with is None else f", paired with h{paired_with}")
        + f"): {n_alive} points at infinity, {len(rows)} member observations"
        + (
            ""
            if "obs_beyond_sibling" not in extra
            else f"; {extra['obs_beyond_sibling']} priced observations its "
            f"sibling does not"
        )
        + f" [{elapsed():.1f}s]"
    )
    return res


def qualifies(res):
    """Whether a committed hypothesis clears the structure-trust gates the rank
    reads: the commit bar's posed count, a focal scan having run on it, a
    release inside the corrected vote band, and no edge-scan /
    near-static-seed verdict.

    A member that declares no scan spread (``None``: the rotation-only,
    merged, pooled and relaxed members) had no focal scan, so it does not
    qualify.  The size of the spread is not read.

    Coverage reach is not one of the gates.  Reach says how much of the
    capture a solve connects to, which is what the exploration's commit bar
    and outcome order read; it is not evidence that the solve is right.  The
    finite candidates' reach readings spread over the whole range, so no bar
    on it falls in a gap between them."""
    if res["kept"] < COMMIT_MIN_KEPT or res["spread"] is None:
        return False
    blocking = {
        "vote_divergence",
        "edge_scan",
        "near_static_seed",
        "ladder_runner_up",
    }
    return not (blocking & set(res["flags"]))


def relative_rotation_disagreement(rv_a, pd_a, rv_b, pd_b):
    """``(shared posed images, median relative-rotation disagreement in
    degrees)`` between two rotation sets stated in one image frame, the
    disagreement None when they share fewer than two posed images.

    Compared through RELATIVE rotations only, which is what makes the
    comparison GAUGE-FREE without an alignment step: each solve fixes its own
    world frame, so absolute rotations are incommensurable, while the rotation
    between two frames both posed is a statement about the same geometry and is
    invariant to any global rotation applied to either side."""
    shared = np.nonzero(pd_a & pd_b)[0]
    if len(shared) < 2:
        return len(shared), None
    ra = Rotation.from_rotvec(rv_a[shared]).as_matrix()
    rb = Rotation.from_rotvec(rv_b[shared]).as_matrix()
    i, j = np.triu_indices(len(shared), 1)
    rel_a = np.einsum("nij,nkj->nik", ra[j], ra[i])
    rel_b = np.einsum("nij,nkj->nik", rb[j], rb[i])
    delta = Rotation.from_matrix(np.einsum("nji,njk->nik", rel_a, rel_b))
    return len(shared), float(np.degrees(np.median(delta.magnitude())))


def rotation_disagreement(a, b):
    """``(shared posed images, median relative-rotation disagreement in
    degrees)`` between two hypotheses.

    The poses are lifted into the loader's image frame, which every hypothesis
    in a chain shares, so the masks index the same images."""
    return relative_rotation_disagreement(
        a["rvec_full"], a["posed_full"], b["rvec_full"], b["posed_full"]
    )


# The ladder's pool floor: the observation count a frame needs against a
# structure before a resection into it is attempted at all (`widen`).
POOL_FLOOR = 30


# ── Main ─────────────────────────────────────────────────────────────────────


@timed("explore")
def explore(hyp, args):
    """One exploration pass over one admitted selection: EVERY distinct
    candidate its ladder generated, rank-ordered.

    Empty when the admission produced no reconstruction at all (only possible
    past the first pass -- the first keeps the fatal behavior, since a capture
    whose full admission cannot seed has no seed stage at all).  A candidate
    that posed no image is dropped: that is the exploration's starved fallback,
    not a reconstruction."""
    got = run_pipeline(*args, hyp=hyp, required=hyp == 0)
    if not got:
        return []
    out = [r for r in got if int(r["posed"].sum())]
    for r in got:
        if not int(r["posed"].sum()):
            evo_reason(r.get("evo"), "no_posed_image")
    if not out:
        print(f"pass {hyp}: no candidate posed an image")
    return out


@dataclasses.dataclass
class CaptureContext:
    """What one capture IS, read once, before any hypothesis exists.

    The cluster admission, the pairwise focal vote and the capture-level
    covisibility graph are properties of the capture rather than of a pass:
    every hypothesis reads them and none re-derives them.  Holding them in one
    value is what lets candidate production be a resumable source -- a driver
    builds the context, pulls passes for as long as it wants more candidates,
    and reads the same fields the tail phases read.

    The moving fields (``data``, ``handle``, the observation arrays, ``n_cl``,
    ``npass``, ``hyps``, ``claims``) are the exploration's own state, rebound by
    ``candidate_source`` as it forms each coverage complement.  ``data_full``
    never moves: the far-field layers and the evaluation battery are readings of
    the WHOLE capture, not of whatever the last complement left."""

    #: The full admission the loader returned, held past every complement.
    data_full: dict
    #: The admission the next pass explores; each complement rebinds it.
    data: dict
    #: The pipeline carrier the loader built.
    rung: object
    #: The selection handle every complement admission is derived from.
    handle: object
    #: The ``.matches`` file the admission was loaded from, for a stage that
    #: needs the capture's pair rows and not just the member's observations.
    matches_path: object
    #: The current admission's observation arrays (cluster, image, uv).
    obs_c: object
    obs_i: object
    u: object
    n_img: int
    n_cl: int
    #: Core images per scan try.
    cap: int
    #: The focal stage 1 probes at, with the scan grid around it.
    f_probe: float
    #: The referee's focal, ``None`` when the pair graph was too sparse.
    f_vote: object
    f_grid: object
    #: The vote as ``(focal, n_votes)``, or ``None``.
    vote: object
    #: THE CANDIDATE SET: every distinct finalist of every pass, in commit
    #: order.  The source appends to it; a driver reads it.
    hyps: list = dataclasses.field(default_factory=list)
    #: The accumulated coverage claims, keyed by image.
    claims: dict = dataclasses.field(default_factory=dict)
    #: Passes explored so far.
    npass: int = 0


def capture_context():
    """Everything read ONCE per capture, before the first hypothesis: the
    cluster admission, the pairwise focal vote with its fisheye routing, and
    the capture-level covisibility graph.

    Sets the module-level camera dimensions, which every stage below reads,
    and starts the run's own timing breakdown: this is the first thing either
    driver builds, so it is where the buckets begin."""
    clear_timings()
    data, rung = load_clusters()
    # The FULL admission, held past the loop's complement rebinds: the
    # rotation-only hypothesis below is a reading of the whole capture, not of
    # whatever the last complement left.
    data_full = data
    obs_c, obs_i, u = data["obs_c"], data["obs_i"], data["obs_uv"]
    n_img, n_cl = data["n_img"], data["n_cl"]
    seed_camera._CAM_WH = tuple(data["dims"][0])
    print(
        f"{WS}: {n_img} images, {n_cl} clusters "
        f"(<= {MAX_CL} per BA window), "
        f"{len(obs_c)} observations [{elapsed():.1f}s]"
    )

    # Probe growth at a nominal focal: the core is near-affine, so growth
    # succeeds across a wide f range and its only job here is to build the
    # core geometry and resolve the reflection hypothesis (the two grown
    # candidates' inlier fractions).  The focal itself is chosen later, on
    # geometry wide enough to observe it.
    #
    # Seed groups are tried in covisibility order with a PARALLAX gate: a
    # video's most-mutually-covisible frames are where the camera moved
    # least, and a near-static core fits any focal at high inlier fraction
    # while its depths are unusable (DinoLedge seeded on a static clip).
    if os.environ.get("SFMTOOL_F0"):  # debug: skip the vote stage
        vote = (float(os.environ["SFMTOOL_F0"]), 0)
    else:
        # Vote on the FULL admission, solve on the restricted one: the referee
        # keeps the whole capture's pair graph even when the rung hands the
        # solve a few thousand clusters (`vote_admission`).
        vote_c, vote_i, vote_u = rung.vote_admission(obs_c, obs_i, u)
        if vote_c is not obs_c:
            print(
                f"focal vote measured on the full admission "
                f"({rung.vote_clusters} clusters, {len(vote_c)} "
                f"observations), not the restricted {n_cl}"
            )
            rung.vote_observations = int(len(vote_c))
        est = estimate_intrinsics(vote_c, vote_i, vote_u)
        rung.intrinsics = est
        # The routing is the pipeline's own step, taken in the open: a
        # confirmed equidistant verdict installs the fisheye camera context
        # and swaps the parallax diagnostics to the winning column's.
        route_camera_model(est)
        vote = (
            None
            if est["focal_px"] is None
            else (float(est["focal_px"]), int(est["n_pool"]))
        )
        # The referee has spoken; the arrays are not needed again, and a big
        # capture's full admission is not worth carrying through the loop.
        # THE ONE EXCEPTION is the evaluation battery's two-view witness, which
        # needs the capture's whole pair graph rather than the coarse cut the
        # solve explores: a held-out image and a member image share a few tens
        # of top-N clusters and hundreds of full-admission ones, and an
        # epipolar estimate on the former is not an estimate.  Released the
        # moment the battery has read them.
        rung.eval_obs = rung.vote_obs
        rung.vote_obs = ()
    if vote is not None:
        f_vote, n_votes = vote
        # The estimate is used RAW, with the scan grid log-symmetric about
        # it -- the same treatment the fisheye verdict gets.  The +10% bias
        # correction (and the upward-skewed grid that carried it) dated from
        # the campaign whose Bougnoux votes ran -1..-10%; the reliability
        # mining removed that bias at the source, and the 2026-09-04 fleet
        # A/B measured the correction OVERCORRECTING (+9..13% estimates over
        # near-truth releases).  Raw-vote arm: accepted-focal error median
        # 3.7% -> 2.7% vs references, human-reviewed.
        f_probe = float(f_vote)
        print(
            f"pairwise focal vote: f ~ {f_vote:.1f} ({n_votes} votes) "
            f"[{elapsed():.1f}s]"
        )
    else:
        f_vote = None
        f_probe = 0.9 * max(seed_camera._CAM_WH)
        print(f"no focal vote (sparse pairs); probing at {f_probe:.1f}")
    if fisheye_stage1():
        # Under a confirmed, opted-in fisheye verdict stage 1 probes at the
        # verdict's EQUIDISTANT focal.  The pinhole vote parameterizes
        # r = f*tan(theta) and has no meaning for a theta = r/f map; probing
        # there is what made the Phase-1 gated runs mixed geometry.  The scan
        # grid is the same log-symmetric one, about the verdict and clipped
        # inside the FOV-derived band.
        f_probe = float(rung.intrinsics["fisheye"]["focal_px"])
        lo, hi = fisheye_focal_band()
        print(
            f"fisheye seed: probing at the verdict's equidistant focal "
            f"{f_probe:.1f} px inside the FOV band [{lo:.1f}, {hi:.1f}]"
        )
    # The scan window: the lattice rungs nearest the structure-free focal (the
    # pinhole vote, the equidistant verdict, or the nominal probe without a
    # vote).  The rungs are the capture's; only the window follows the vote.
    f_grid = lattice_window(f_probe)
    print(f"focal scan window [{', '.join(f'{v:.1f}' for v in f_grid)}] px")
    cap = min(n_img, SCAN_CAP)

    # The capture-level covisibility graph, built ONCE from the full admission
    # (as the vote above is measured once over the full pair graph), so every
    # hypothesis's coverage reach is measured against the same capture.
    capture_covisibility(obs_c, obs_i, n_img, n_cl)

    return CaptureContext(
        data_full=data_full,
        data=data,
        rung=rung,
        # The cluster SELECTION the exploration solves on; every complement
        # admission is derived from it.
        handle=_SEL_MATCHES,
        matches_path=_LOAD_CTX.get("matches_path"),
        obs_c=obs_c,
        obs_i=obs_i,
        u=u,
        n_img=n_img,
        n_cl=n_cl,
        cap=cap,
        f_probe=f_probe,
        f_vote=f_vote,
        f_grid=f_grid,
        vote=vote,
    )


def candidate_source(ctx, budget=None):
    """Candidate production as a resumable generator: ONE PASS per pull.

    Each pull explores one admitted selection; every distinct finalist of that
    pass commits, and the committed candidates' coverage claims order the
    complement admission the next pass explores
    (`specs/core/geometry/seed-hypothesis-loop.md`).  The capture-level vote is
    measured once over the full admission's pair graph and read by every
    hypothesis -- it is the independent referee each release is measured
    against, so no hypothesis re-derives it from its own restricted pair graph.

    What a pull yields is the pass's committed members, in commit order; the
    same dicts accumulate in ``ctx.hyps``, which is the set.  The coverage
    complement is formed at the HEAD of the next pull rather than at the tail of
    this one, so a driver that stops pulling never pays for an admission it will
    not explore, while a driver that drains the source sees the order it always
    had: explore, commit, claims, complement, explore.

    ``budget`` caps the accumulated set -- the source stops at the top of a pass
    once ``ctx.hyps`` holds that many candidates, and a pass that crosses the cap
    mid-batch releases no further member (the uncommitted remainder is recorded
    ``budget_overflow``).  ``None`` is an UNCAPPED source: the consumer decides
    when it has enough.

    The source ends when the complement is not a new admission, when a pass
    produces no reconstruction, or at the budget."""
    hyps, claims = ctx.hyps, ctx.claims
    data, handle = ctx.data, ctx.handle
    obs_c, obs_i, u = ctx.obs_c, ctx.obs_i, ctx.u
    n_img, n_cl, cap = ctx.n_img, ctx.n_cl, ctx.cap
    f_probe, f_vote, f_grid = ctx.f_probe, ctx.f_vote, ctx.f_grid
    rung = ctx.rung
    npass = ctx.npass
    # ONE generator: each PASS explores one admitted selection and commits
    # every distinct finalist its ladder produced.
    label = "pass"
    while True:
        if npass:
            # THE COMPLEMENT of everything claimed so far, formed here rather
            # than at the tail of the pass that stamped those claims: it is the
            # next pass's admission, and nothing but a pull needs it.
            survivors, n_claimed = unclaimed_clusters(data, claims)
            n_cl = data["n_cl"]
            print(
                f"coverage complement: {n_claimed}/{len(data['obs_c'])} members in "
                f"claimed cells; clusters {n_cl} -> {len(survivors)} "
                f"({100 * len(survivors) / max(n_cl, 1):.1f}% retained) "
                f"[{elapsed():.1f}s]"
            )
            if not len(survivors) or len(survivors) == n_cl:
                # Nothing left, or nothing claimed at all — either way the
                # complement is not a new admission and the generator is done.
                print("the complement is not a new admission; the generator stops")
                break
            handle, data = complement_selection(handle, survivors)
            obs_c, obs_i, u = data["obs_c"], data["obs_i"], data["obs_uv"]
            n_cl = data["n_cl"]
            ctx.handle, ctx.data = handle, data
            ctx.obs_c, ctx.obs_i, ctx.u = obs_c, obs_i, u
            ctx.n_cl = n_cl
        if budget is not None and len(hyps) >= budget:
            print(
                f"\ncandidate budget reached ({budget} finite "
                f"candidates); the generator stops [{elapsed():.1f}s]"
            )
            break
        if npass:
            print(f"\n=== {label} {npass}: exploring the coverage complement ===")
        args = (obs_c, obs_i, u, data, n_img, n_cl, cap, f_probe, f_vote, f_grid, rung)
        if npass == 0:
            got = explore(npass, args)
        else:
            # A complement admission is a THIN, unvetted working set: too few
            # clusters to factorize, a window that degenerates mid-solve.  Any
            # way it fails to produce ends the generator — a failed later pass
            # must never cost the capture the candidates it already has.
            try:
                got = explore(npass, args)
            except Exception as exc:  # noqa: BLE001 — see above
                print(f"{label} {npass} failed: {type(exc).__name__}: {exc}")
                got = []
        if not got:
            print(
                f"{label} {npass}: the complement produced no reconstruction; "
                f"the capture's cluster evidence is exhausted [{elapsed():.1f}s]"
            )
            break
        npass += 1
        # EVERY candidate this pass generated commits.  The ladder's rank rides
        # along as metadata and decides nothing; what used to be a winner and a
        # runner-up is just the first two entries of a list.
        n0 = len(hyps)
        first = None
        for n_got, res in enumerate(got):
            if budget is not None and len(hyps) >= budget:
                print(
                    f"candidate budget reached; {len(got) - len(hyps)} further "
                    f"candidates from this pass are not released"
                )
                for r in got[n_got:]:
                    evo_reason(r.get("evo"), "budget_overflow")
                break
            # THE MANIFEST INDEX, which is a member's name everywhere it is
            # recorded.  It is the length of the COMMITTED set rather than of
            # the finite one, because a driver may commit other models between
            # passes; when nothing does, the two are the same number.
            idx = len(rung.hypotheses)
            res["idx"] = idx
            res["handle"] = handle
            # The release lifted into the LOADER's image frame — the one frame
            # every candidate in the chain shares.  It is what the artifact
            # writes and what the distinctness test compares.
            res["rvec_full"], res["tvec_full"], res["posed_full"] = _snap_full_frame(
                data, res["keep"], res["rvec"], res["tvec"], res["posed"], res["f"]
            )
            res["data"] = data
            hyps.append(res)
            first = first or res
            print(
                f"candidate {idx} committed (ladder rank {res['ladder_rank']}): "
                f"f {res['f_released']:.1f} px, "
                f"inlier<2px {100 * res['inl']:.1f}%, {int(res['posed'].sum())} posed, "
                f"reach {100 * res['reach']:.0f}% (capture-level; own admission "
                f"{100 * res['reach_pass']:.0f}%), "
                f"flags {','.join(res['flags']) or 'ok'}, "
                f"qualified {qualifies(res)}"
            )
            evo_link(res.get("evo"), idx)
            evo_note(
                res.get("evo"),
                committed=True,
                f_released=res["f_released"],
                f_report=res["f_report"],
                f_structure=res["f"],
                f_vote=res["f_vote"],
                f_indep=res["f_indep"],
                f_center=res["f_center"],
                f_band=res["f_band"],
                vote_divergence_log=(
                    None
                    if not res["f_center"]
                    else float(np.log(res["f_released"] / res["f_center"]))
                ),
                inlier_2px=res["inl"],
                posed=int(res["posed"].sum()),
                posed_frames=[int(k) for k in np.nonzero(res["posed_full"])[0]],
                reach=res["reach"],
                reach_pass=res["reach_pass"],
                spread=res["spread"],
                flags=list(res["flags"]),
                qualified=bool(qualifies(res)),
                ladder_rank=res.get("ladder_rank", 0),
                ladder_collapsed=res.get("collapsed", 0),
                claim_clusters=(
                    None
                    if res.get("claim_pts") is None
                    else int(np.isfinite(res["claim_pts"][:, 0]).sum())
                ),
                claim_clusters_total=int(data["n_cl"]),
                release_clusters=(
                    None
                    if res.get("release_pts") is None
                    else int(np.isfinite(res["release_pts"][:, 0]).sum())
                ),
                local_admission=res.get("local_admission"),
            )
            d_rel = res.get("release_data") or data
            rel = commit_hypothesis(
                rung,
                idx,
                res,
                lambda out, i=idx, r=res, dd=d_rel: write_finite_release(i, r, dd, out),
            )
            evo_note(
                res.get("evo"),
                release_file=None if rel is None else Path(rel).name,
            )
        if first is None:
            break
        # THE CLAIM ORDERS THE QUEUE, it does not gate it.  Every candidate this
        # pass produced stamps its footprint, so the next admission starts where
        # the least has been explained; nothing about the claim can stop the
        # generator, and a complement that looks immaterial is explored anyway.
        # Sharp selection was wrong in every direction we tried it, and a
        # winner's claim used to gate exploration, so a wrong winner did not
        # merely mis-rank the set -- it impoverished it (20240618_001255975~2
        # lost its +1.3% member to a claim stamped by the wrong candidate).
        for res in got:
            if res.get("claim_pts") is not None:
                claim_coverage(res, data, claims)
            res.pop("claim_pts", None)
        ctx.npass = npass
        # The pass, as the consumer sees it: what committed, in commit order.
        yield hyps[n0:]


def far_field_focal(f_probe, f_vote):
    """``(focal, source)`` the rotation-only layers are fit at.

    The vote's focal, in the SOLVE's own parameterization: the pinhole pool for
    a pinhole run, the equidistant verdict under a fisheye context.  The
    rotation model has no depth for a scan to trade against focal, so the
    referee's number is the honest one here."""
    if fisheye_stage1() or f_vote is None:
        return f_probe, ("vote" if fisheye_stage1() else "probe")
    return f_vote, "vote"


@timed("far_field_layers")
def far_field_layers(rung, pairs, data_full, f_rot, f_src, far_idx):
    """A far-field sibling for each ``(index, hypothesis)`` in ``pairs``.

    A group layer is fit INDEPENDENTLY of its sibling's rotations: its later
    value is as a referee of that finite basin, and a layer inherited from the
    basin it referees could never indict it.  The layers are independent of
    each other too, so a driver may build the siblings of one batch of
    candidates without waiting for the rest of the set.

    Returns the next free hypothesis index."""
    for k, h in pairs:
        print(
            f"\n=== hypothesis {far_idx}: the far-field layer of h{k} "
            f"({int(h['posed'].sum())} posed frames) ==="
        )
        built = rotation_only_hypothesis(
            rung,
            far_idx,
            h.get("release_data") or data_full,
            float(f_rot),
            f_src,
            scope="group",
            images=h["keep"],
            paired_with=k,
            sib=h,
        )
        if built is not None:
            evo_copy_stage(
                h.get("evo"),
                "far-field",
                built.get("release_file"),
                hypothesis_index=far_idx,
                scope="group",
                f=float(f_rot),
                f_source=f_src,
                n_posed=int(built["posed"].sum()),
                n_points=built["n_points_infinity"],
                inlier_2px=built["inl"],
                reach=built["reach"],
                far_rows=built["far_rows"],
                obs_beyond_sibling=built["obs_beyond_sibling"],
                obs_beyond_sibling_frac=(
                    None
                    if not built["far_rows"] or built["obs_beyond_sibling"] is None
                    else built["obs_beyond_sibling"] / built["far_rows"]
                ),
            )
        far_idx += built is not None
    return far_idx


@timed("capture_far_layer")
def capture_far_layer(rung, far_idx, data_full, f_rot, f_src):
    """The capture's OWN far-field layer, over the whole admission.

    A reading of no single candidate, so it is run once, when the set is
    final."""
    print(
        f"\n=== hypothesis {far_idx}: the capture's far-field layer "
        f"(parallax-poverty {rung.intrinsics['parallax_poverty']:.2f}) ==="
    )
    cap_far = rotation_only_hypothesis(rung, far_idx, data_full, float(f_rot), f_src)
    if cap_far is not None and evo_on():
        # The capture's own far field is a reading of no single candidate,
        # so it gets a record of its own rather than a stage of someone's.
        s_cap = evo_candidate(
            "capture_rotation",
            scope="capture",
            parallax_poverty=float(rung.intrinsics["parallax_poverty"]),
        )
        evo_link(s_cap, far_idx)
        evo_copy_stage(
            s_cap,
            "capture-hrot",
            cap_far.get("release_file"),
            scope="capture",
            f=float(f_rot),
            f_source=f_src,
            n_posed=int(cap_far["posed"].sum()),
            n_points=cap_far["n_points_infinity"],
            inlier_2px=cap_far["inl"],
            reach=cap_far["reach"],
            far_rows=cap_far["far_rows"],
        )
    return cap_far


@timed("relax_cover")
def grow_cover(rung, data_full, hyps, f_rot, f_src):
    """Relaxed members grown outward from the pick (``seed_cover``).

    Each step takes the frontier neighbourhood of the merged set on the
    covisibility of the PRE-cut selection (the coarse cut is a budget for the
    solve, and on a capture of hundreds of images it leaves a few tens of
    observations per image), fits a rotation-only layer on its group-local
    re-admission, relaxes it up to the fill-in and gates it against the merged
    set.  A member that passes carries its other images over.  Growth stops
    when no frontier is left, after ``MAX_FAILS_IN_A_ROW`` gate failures in a
    row, when an accepted member adds fewer than ``MIN_NEW_IMAGES`` images, or
    at ``max_neighbourhoods``.

    The members are taken back off the rung's layer lists, so the evaluation
    battery measures exactly the set it measures without the cover.  Returns
    the growth state ``merge_cover`` reads."""
    import dataclasses as _dc

    import seed_relax
    from sfmtool.matching import ClusterCovisibility
    from sfmtool.reconstruction import SfmrReconstruction

    win = next((k for k, h in enumerate(hyps) if qualifies(h)), 0)
    by_idx = {int(h["idx"]): h for h in rung.hypotheses}
    if not by_idx[win].get("release_file"):
        print("cover: the pick has no release; nothing grown")
        return None
    pick_path = rung.stage / by_idx[win]["release_file"]
    counts = np.asarray(ClusterCovisibility.from_matches(rung.handle).counts)
    n_img = len(counts)
    assert n_img == data_full["n_img"], "cover graph and image table differ"
    at = {str(n).replace("\\", "/"): k for k, n in enumerate(rung.names)}
    names, C, R = seed_cover.poses(SfmrReconstruction.load(str(pick_path)))
    owner = [-1] * len(names)
    opts = _dc.replace(seed_relax.options(), stop_before_fill=True)
    n_far, n_rel = len(rung.far_layers), len(rung.relaxed_layers)
    cap = seed_cover.max_neighbourhoods(n_img)
    tried, attempts, accepted, files = set(), [], [], {}
    fails, why = 0, f"cap of {cap} neighbourhoods"
    for _ in range(cap):
        merged = np.zeros(n_img, bool)
        merged[[at[n] for n in names if n in at]] = True
        nb = seed_cover.frontier_neighbourhood(counts, merged, tried)
        if nb is None:
            why = "no frontier image left"
            break
        centre, g = nb
        tried.add(centre)
        print(
            f"\n=== cover: neighbourhood {len(attempts)} at image {centre}, "
            f"{len(g)} images, {int(merged[g].sum())} merged ==="
        )
        idx = len(rung.hypotheses)
        d = rung.local_admission(g) or data_full
        att = {"centre": int(centre), "images": [int(i) for i in g], "layer": None}
        attempts.append(att)
        if rotation_only_hypothesis(
            rung, idx, d, float(f_rot), f_src, scope="cover", images=g
        ):
            att["layer"] = idx
            rung.hypotheses[-1]["cover"] = {
                "centre": int(centre),
                "images": att["images"],
            }
            n0 = len(rung.relaxed_layers)
            relax_far_layers(rung, data_full, layers=[rung.far_layers[-1]], opts=opts)
            if len(rung.relaxed_layers) > n0:
                ridx = int(rung.relaxed_layers[-1]["idx"])
                rh = rung.hypotheses[-1]
                att["relaxed"] = ridx
                if rh.get("release_file"):
                    files[ridx] = rung.stage / rh["release_file"]
                    member = seed_cover.poses(SfmrReconstruction.load(str(files[ridx])))
                    a = seed_cover.gate(names, C, R, member)
                    att["gate"] = None if a is None else _gate_record(a)
                    if a is not None and seed_cover.passes(a):
                        n_before = len(names)
                        names, C, R = seed_cover.carry_over(names, C, R, member, a)
                        owner += [ridx] * (len(names) - n_before)
                        accepted.append((ridx, a))
                        att["accepted"] = True
                        fails = 0
                        print(
                            f"cover: h{ridx} accepted (shared {a['n_shared']}, "
                            f"rot {a['rot_med_deg']:.2f} deg, cen "
                            f"{100 * a['cen_med_frac']:.1f}%), +{len(names) - n_before} "
                            f"images -> {len(names)}"
                        )
                        if len(names) - n_before < seed_cover.MIN_NEW_IMAGES:
                            why = "an accepted member added too few images"
                            break
                        continue
        # A region that did not pass is not tried again from inside it.
        tried.update(int(i) for i in g if not merged[i])
        fails += 1
        print(f"cover: neighbourhood {len(attempts) - 1} not accepted")
        if fails >= seed_cover.MAX_FAILS_IN_A_ROW:
            why = f"{fails} neighbourhoods in a row failed"
            break
    print(
        f"cover: {len(attempts)} neighbourhoods tried, {len(accepted)} accepted, "
        f"{len(names)} images merged; stopped: {why} [{elapsed():.1f}s]"
    )
    del rung.far_layers[n_far:]
    del rung.relaxed_layers[n_rel:]
    return {
        "win": win,
        "pick_path": pick_path,
        "names": names,
        "C": C,
        "R": R,
        "owner": owner,
        "accepted": accepted,
        "files": files,
        "attempts": attempts,
        "stopped": why,
        "cap": cap,
    }


def _gate_record(a):
    return {k: v for k, v in a.items() if k not in ("Q", "t")}


@timed("merge_cover")
def merge_cover(rung, cover):
    """Adjust the grown set jointly (``seed_cover.joint_merge``) and commit it
    as a ``merged`` member.  It is not qualified and the rank never reads it."""
    by_idx = {int(h["idx"]): h for h in rung.hypotheses}
    win, names = cover["win"], cover["names"]
    idx = len(rung.hypotheses)
    tool_options = {
        "hypothesis_index": str(idx),
        "structure_model": "merged",
        "merged_from": str(int(win)),
        "qualified": "False",
    }
    record = {}

    def write(out):
        try:
            record.update(
                seed_cover.joint_merge(
                    cover["pick_path"],
                    cover["files"],
                    cover["accepted"],
                    names,
                    cover["C"],
                    cover["R"],
                    cover["owner"],
                    out,
                    tool_options,
                )
            )
            return out
        except Exception as exc:  # noqa: BLE001 -- a prototype never kills the run
            print(f"  [merged release FAILED: {type(exc).__name__}: {exc}]")
            return None

    pick_h = by_idx[int(win)]
    res = {
        "f_released": float(pick_h["f"]),
        "inl": float(pick_h["inlier_pct"]) / 100.0,
        "posed": np.zeros(len(rung.names), bool),
        "reach": 0.0,
        "flags": ["merged"],
        "kept": len(names),
        "spread": None,
    }
    commit_hypothesis(rung, idx, res, write, model="merged")
    kept = set(record.get("kept", []))
    at = {str(n).replace("\\", "/"): k for k, n in enumerate(rung.names)}
    # The images the written file holds: those of the pick and the kept
    # members, less the single images the joint check dropped.
    dropped = set(record.get("dropped_images", []))
    shipped = [
        n
        for n, o in zip(names, cover["owner"])
        if (o == -1 or o in kept) and n not in dropped
    ]
    posed = np.zeros(len(rung.names), bool)
    posed[[at[n] for n in shipped if n in at]] = True
    rung.hypotheses[-1].update(
        posed=int(posed.sum()),
        posed_frames=[int(k) for k in np.nonzero(posed)[0]],
        reach=capture_reach(np.nonzero(posed)[0]),
        merged_from=int(win),
        n_images_gated=len(names),
        n_images=len(shipped),
        n_images_pick=sum(1 for o in cover["owner"] if o == -1),
        accepted=[{"idx": int(i), **_gate_record(a)} for i, a in cover["accepted"]],
        attempts=cover["attempts"],
        stopped=cover["stopped"],
        cap=cover["cap"],
        joint=record,
    )
    print(
        f"hypothesis {idx} committed: merged from h{win}, "
        f"{len(cover['accepted'])} members gated, {len(kept)} kept after the joint "
        f"adjustment, {rung.hypotheses[-1]['n_images_pick']} -> {len(shipped)} images, "
        f"flags merged, qualified False [{elapsed():.1f}s]"
    )


def pool_near(rung, k, g, d, f0):
    """The near-field candidate of pool set ``k`` (images ``g``), committed as
    a ``pool_near`` member, or None with the reason.

    The seed's own probe, kept inside the set: the set's group-local
    re-admission restricted to the set's images, the first three seed groups
    of its covisibility probed (factorize, grow, adjust), the best probe with
    parallax of at least ``NEAR_STATIC_DEG`` widened, and nothing outside the
    set offered to the widen."""
    g = np.asarray(g, np.int64)
    loc = np.full(len(d["names"]), -1, np.int64)
    loc[g] = np.arange(len(g))
    m = loc[d["obs_i"]] >= 0
    o_c, o_i, o_u = d["obs_c"][m], loc[d["obs_i"][m]], d["obs_uv"][m]
    rank = d["adm_rank"][o_c]
    nw, ncl = len(g), int(d["n_cl"])
    covis = build_covisibility(o_c, o_i, nw, ncl)
    groups = [
        np.asarray(x.images) for x in itertools.islice(covis.seed_image_groups(), 3)
    ]
    cap, rank_c, best = min(nw, SCAN_CAP), cluster_rank(o_c, rank, ncl), None
    par_max = 0.0
    for grp in groups:
        if fisheye_stage1():
            grown = grow_to_cap_rays([grp], f0, o_c, o_i, o_u, nw, ncl, cap, rank)
        else:
            wd = factorize_window(o_c, o_i, o_u, grp)
            grown = grow_to_cap([(grp, wd)], f0, o_c, o_i, o_u, nw, ncl, cap, rank)
        for rvec, tvec, pts, posed, med_inl in grown:
            out = adjust_point_subset(
                make_cam(f0),
                o_c,
                o_i,
                o_u,
                rvec,
                tvec,
                pts,
                row_budget(posed, rank_c),
                opt_f=False,
                # The passes' solves with no decision between them, where
                # the capture's own probes take one plain solve.  A pool
                # set's probe becomes the root of the pooled member, and
                # after one plain solve its gross mismatches still hold the
                # state, so the root fails; the narrowing loss scale and the
                # guard let the solves leave them, and nothing is set aside,
                # so the probe is still scored over every selected row.
                no_decisions=True,
                max_nfev=30,
            )
            rvec, tvec, pts = out["state"]
            inl = float(out["inlier_fraction"])
            par = core_parallax(rvec, tvec, pts, posed, o_c, o_i)
            par_max = max(par_max, par)
            if par >= NEAR_STATIC_DEG and (best is None or inl > best[0]):
                best = (inl, par, rvec, tvec, pts, posed, med_inl)
    if best is None:
        return None, f"no probe with parallax (best {par_max:.2f} deg)"
    inl, par, rvec, tvec, pts, posed, med_inl = best
    rvec, tvec, pts, posed, _ = widen(
        rvec, tvec, pts, posed, f0, o_c, o_i, o_u, nw, ncl, rank, gate=0.35 * med_inl
    )
    if posed.sum() < 3:
        return None, "widen posed fewer than 3"
    # The focal released in a last adjustment over the widened set, rather
    # than kept at the vote's: an unscanned vote focal bends the rotations.
    out = adjust_point_subset(
        make_cam(f0),
        o_c,
        o_i,
        o_u,
        rvec,
        tvec,
        pts,
        row_budget(posed, rank_c),
        opt_f=True,
    )
    f_rel = float(out["focal"])
    if 0.5 <= f_rel / f0 <= 2.0:
        rvec, tvec, pts = out["state"]
    else:
        f_rel = float(f0)
    inl = (
        stage_metrics(o_c, o_i, o_u, rvec, tvec, pts, posed, f_rel)["inlier_2px"] or 0.0
    )
    n = len(d["names"])
    rv, tv, pd = np.zeros((n, 3)), np.zeros((n, 3)), np.zeros(n, bool)
    rv[g], tv[g], pd[g] = rvec, tvec, posed
    dd = dict(d, obs_c=o_c, obs_i=d["obs_i"][m], obs_uv=o_u, obs_f=d["obs_f"][m])
    idx = len(rung.hypotheses)
    res = {
        "f_released": f_rel,
        "inl": float(inl),
        "posed": pd,
        "reach": capture_reach(np.nonzero(pd)[0]),
        "flags": ["pool_near"],
        "kept": int(pd.sum()),
        "spread": None,
        "seed_frames": [int(i) for i in g],
    }
    B = bootstrap_module()
    res["release_file"] = commit_hypothesis(
        rung,
        idx,
        res,
        lambda out: B.seed_snapshot(
            f"pool-{idx}",
            dd,
            f_rel,
            rv,
            tv,
            pts,
            pd,
            out,
            extra_tool_options={
                "hypothesis_index": str(idx),
                "structure_model": "pool_near",
                "qualified": "False",
            },
        ),
        model="pool_near",
        extra={
            "pool_set": int(k),
            "parallax_deg": float(par),
            "f_start": float(f0),
        },
    )
    print(
        f"hypothesis {idx} committed: pool near-field of set {k}, "
        f"{int(pd.sum())}/{nw} posed, f {f0:.1f} -> {f_rel:.1f} px, inlier<2px "
        f"{100 * inl:.1f}%, parallax "
        f"{par:.2f} deg [{elapsed():.1f}s]"
    )
    return (idx if res["release_file"] else None), None


@timed("seed_pool")
def pool_phase(rung, data_full, hyps, f_probe, f_rot, f_src):
    """THE POOL (prototype, ``SFMTOOL_SEED_POOL=1``): both fields solved on
    the same small covisibility sets, cross-checked wherever they overlap,
    and every consistent group (``seed_pool.groups``, at most
    ``seed_pool.MAX_GROUPS``) written as a ``pooled`` member of its own.
    The groups share no candidate, and their scores do not say which of them
    is right, so the set holds each group's answer.

    The pool's far layers are taken back off the rung's layer lists, so the
    evaluation battery measures exactly the set it measures without the
    pool, and nothing here reaches the rank.  Returns the manifest record."""
    import dataclasses as _dc

    import seed_relax
    from sfmtool.fileio import read_sfmr
    from sfmtool.matching import ClusterCovisibility
    from sfmtool.reconstruction import SfmrReconstruction

    t0 = elapsed()
    covis = ClusterCovisibility.from_matches(rung.handle)
    counts = np.asarray(covis.counts)
    assert len(counts) == data_full["n_img"], "pool graph and image table differ"
    long_side = float(max(data_full["dims"][0]))
    disp = np.asarray(covis.pair_displacement_magnitude())
    sets, n_linked = seed_pool.walk_sets(covis, counts, long_side)
    covered = np.unique(np.concatenate(sets)) if sets else np.zeros(0, np.int64)
    print(
        f"\n=== pool: {len(sets)} sets of <= {seed_pool.SET_SIZE} images cover "
        f"{len(covered)} of {n_linked} linked images ({len(counts)} in all) ==="
    )
    opts = _dc.replace(seed_relax.options(), stop_before_fill=True)
    n_far, n_rel = len(rung.far_layers), len(rung.relaxed_layers)
    by_file, set_recs, far_cov = [], [], set()
    for k, g in enumerate(sets):
        ts = elapsed()
        rec = {"set": k, "images": [int(i) for i in g]}
        print(f"\n=== pool set {k}: {len(g)} images ===")
        d = rung.local_admission(g)
        near, why = (None, "no local admission") if d is None else (None, None)
        if d is not None:
            try:
                near, why = pool_near(rung, k, g, d, f_probe)
            except Exception as exc:  # noqa: BLE001 -- a prototype never kills the run
                near, why = None, f"{type(exc).__name__}: {exc}"
        rec.update(near=near, near_refused=why, t_near_s=round(elapsed() - ts, 2))
        if near is not None:
            by_file.append((near, "near", k))
        tf = elapsed()
        # The far field's own set: compact, around what the near candidate
        # posed when that is compact, around the walk's centre otherwise.
        anchors, kind = seed_pool.far_anchors(
            disp,
            long_side,
            None if near is None else rung.hypotheses[near]["posed_frames"],
            int(g[0]),
        )
        gf = seed_pool.far_set(counts, anchors)
        rec["far_anchored_on"] = kind
        far_cov.update(int(i) for i in gf)
        rec["far_images"] = [int(i) for i in gf]
        d_far = rung.local_admission(gf)
        idx = len(rung.hypotheses)
        rec["far"] = None
        if rotation_only_hypothesis(
            rung, idx, d_far or data_full, float(f_rot), f_src, scope="pool", images=gf
        ):
            rec["rotation_only"] = idx
            n0 = len(rung.relaxed_layers)
            relax_far_layers(rung, data_full, layers=[rung.far_layers[-1]], opts=opts)
            if len(rung.relaxed_layers) > n0 and rung.hypotheses[-1].get(
                "release_file"
            ):
                rec["far"] = int(rung.relaxed_layers[-1]["idx"])
                by_file.append((rec["far"], "far", k))
        rec["t_far_s"] = round(elapsed() - tf, 2)
        rec["t_s"] = round(elapsed() - ts, 2)
        set_recs.append(rec)
        print(
            f"pool set {k}: near h{near} far h{rec['far']} "
            f"({rec['t_near_s']:.1f}s near, {rec['t_far_s']:.1f}s far)"
        )
    del rung.far_layers[n_far:]
    del rung.relaxed_layers[n_rel:]

    H = {int(h["idx"]): h for h in rung.hypotheses}
    path = {i: rung.stage / H[i]["release_file"] for i, _, _ in by_file}
    cands = [
        {
            "idx": i,
            "field": fld,
            "set": k,
            "poses": seed_cover.poses(SfmrReconstruction.load(str(path[i]))),
            "parallax_deg": seed_pool.own_parallax(read_sfmr(str(path[i]))),
        }
        for i, fld, k in by_file
    ]
    for c in cands:
        c["metric"] = c["parallax_deg"] >= seed_pool.MIN_PARALLAX_DEG
    E = seed_pool.edges(cands)
    G = seed_pool.groups(cands, E)
    best = G[0] if G else None
    verdicts = {}
    for h in hyps:
        hf = H[int(h["idx"])].get("release_file")
        if hf:
            p = seed_cover.poses(SfmrReconstruction.load(str(rung.stage / hf)))
            par = seed_pool.own_parallax(read_sfmr(str(rung.stage / hf)))
            v = seed_pool.verdict(
                best, cands, p, metric=par >= seed_pool.MIN_PARALLAX_DEG
            )
            verdicts[str(int(h["idx"]))] = dict(v, parallax_deg=par)
    record = {
        "set_size": seed_pool.SET_SIZE,
        "max_sets": seed_pool.MAX_SETS,
        "min_parallax_deg": seed_pool.MIN_PARALLAX_DEG,
        "rotation_only_weight": seed_pool.ROTATION_ONLY_WEIGHT,
        "n_images": int(len(counts)),
        "n_linked": n_linked,
        "n_covered": int(len(covered)),
        "n_far_covered": len(far_cov),
        "weights": seed_pool.WEIGHTS,
        "sets": set_recs,
        "candidates": [
            {k: c[k] for k in ("idx", "field", "set", "parallax_deg", "metric")}
            for c in cands
        ],
        "edges": [
            {"a": cands[i]["idx"], "b": cands[j]["idx"], **seed_pool.record(a)}
            for (i, j), a in E.items()
        ],
        "groups": [
            {
                "members": [cands[i]["idx"] for i in g["members"]],
                "n_images": len(g["names"]),
                "support": g["support"],
            }
            for g in G
        ],
        "verdicts": verdicts,
        # The ``pooled`` members' indices, in the order of ``groups``.
        "pooled": [],
    }
    print(
        f"pool: {len(cands)} candidates "
        f"({sum(c['field'] == 'near' for c in cands)} near, "
        f"{sum(c['field'] == 'far' for c in cands)} far), {len(E)} overlapping "
        f"pairs, {sum(a['agree'] for a in E.values())} agree "
        f"({sum(a['agree'] and a['rotation_only'] for a in E.values())} on rotation "
        f"alone), {sum(not c['metric'] for c in cands)} candidates below "
        f"{seed_pool.MIN_PARALLAX_DEG} deg of parallax; {len(G)} groups"
        + (
            ""
            if best is None
            else f", best {len(best['names'])} images, support {best['support']}"
        )
        + f"; verdicts {[(k, v['verdict']) for k, v in verdicts.items()]}"
    )
    for g in G:
        record["pooled"].append(pool_merge(rung, cands, g, path))
    record["t_s"] = round(elapsed() - t0, 2)
    return record


def pool_merge(rung, cands, group, path):
    """Adjust one group jointly (``seed_cover.joint_merge``, its root in
    the pick's place) and commit it as a ``pooled`` member."""
    root = cands[group["members"][0]]["idx"]
    root_far = cands[group["members"][0]]["field"] == "far"
    idx = len(rung.hypotheses)
    owner = [-1 if o == -1 else cands[o]["idx"] for o in group["owner"]]
    accepted = [(cands[i]["idx"], a) for i, a in group["accepted"]]
    tool_options = {
        "hypothesis_index": str(idx),
        "structure_model": "pooled",
        "merged_from": str(root),
        "qualified": "False",
    }
    joint = {}

    def write(out):
        try:
            joint.update(
                seed_cover.joint_merge(
                    path[root],
                    {cands[i]["idx"]: path[cands[i]["idx"]] for i in group["members"]},
                    accepted,
                    group["names"],
                    group["C"],
                    group["R"],
                    owner,
                    out,
                    tool_options,
                    # A far root carries the vote's unscanned focal, so the
                    # joint adjustment releases it; a near root's focal was
                    # released in its own last adjustment and is held.
                    opt_f=root_far,
                )
            )
            # The manifest's focal is the one the release was written under.
            res["f_released"] = float(joint["focal"])
            return out
        except Exception as exc:  # noqa: BLE001 -- a prototype never kills the run
            print(f"  [pooled release FAILED: {type(exc).__name__}: {exc}]")
            return None

    res = {
        "f_released": float(rung.hypotheses[root]["f"]),
        "inl": 0.0,
        "posed": np.zeros(len(rung.names), bool),
        "reach": 0.0,
        "flags": ["pooled"],
        "kept": len(group["names"]),
        "spread": None,
    }
    commit_hypothesis(rung, idx, res, write, model="pooled")
    kept = set(joint.get("kept", []))
    # The images the written file holds: those of the root and the kept
    # members, less the single images the joint check dropped.
    dropped = set(joint.get("dropped_images", []))
    shipped = [
        n
        for n, o in zip(group["names"], owner)
        if (o == -1 or o in kept) and n not in dropped
    ]
    at = {str(n).replace("\\", "/"): k for k, n in enumerate(rung.names)}
    posed = sorted(at[n] for n in shipped if n in at)
    rung.hypotheses[-1].update(
        posed=len(posed),
        posed_frames=posed,
        reach=capture_reach(np.asarray(posed, np.int64)) if posed else 0.0,
        merged_from=int(root),
        members=[cands[i]["idx"] for i in group["members"]],
        accepted=[{"idx": i, **seed_pool.record(a)} for i, a in accepted],
        n_images_gated=len(group["names"]),
        n_images=len(shipped),
        joint=joint,
        # How far to trust the group: its agreeing edges among its members,
        # weighted and counted by field pair (``seed_pool.support``).  A group
        # with no near/far edge rests on one field's agreement with itself.
        support=group["support"],
    )
    print(
        f"hypothesis {idx} committed: pooled from h{root}, {len(group['members'])} "
        f"members, {len(shipped)} images after the joint adjustment, flags pooled, "
        f"qualified False [{elapsed():.1f}s]"
    )
    return idx


def write_evolution(ctx, rung, win, n_qual, budget=CANDIDATE_BUDGET, **extra):
    """The run's evolution record: what the capture was, what the referee said,
    and where the rank put the set."""
    data_full = ctx.data_full
    evo_write(
        stamp=rung.stamp,
        top_n=rung.n,
        n_images=int(data_full["n_img"]),
        n_clusters=int(data_full["n_cl"]),
        n_clusters_total=rung.n_clusters_total,
        n_clusters_kept=rung.n_clusters_kept,
        min_kept_radius_px=rung.min_kept_radius_px,
        image_names=[Path(str(s)).name for s in data_full["names"]],
        image_dims=[[int(w), int(h)] for w, h in data_full["dims"]],
        candidate_budget=budget,
        ladder_first=int(win),
        n_qualified=int(n_qual),
        vote_f=None if ctx.f_vote is None else float(ctx.f_vote),
        vote_n=None if ctx.vote is None else int(ctx.vote[1]),
        vote_parallax_poverty=float(rung.intrinsics["parallax_poverty"]),
        vote_rotation_votes=int(rung.intrinsics["n_rotation"]),
        vote_spread_log=float(rung.intrinsics["pool_spread"]),
        fisheye_verdict=(
            None
            if rung.intrinsics["fisheye"] is None
            else {
                k: v
                for k, v in rung.intrinsics["fisheye"].items()
                if isinstance(v, (int, float, str))
            }
        ),
        fisheye_stage1=bool(fisheye_stage1()),
        probe_focal=float(ctx.f_probe),
        elapsed_s=round(elapsed(), 3),
        **extra,
    )


def main():
    """The default driver: build the capture context, drain the candidate source
    under the standing budget, then run the tail phases over the accumulated set
    -- the far-field layers, the relaxation rung, the rank, the evaluation
    battery and the product write."""
    ctx = capture_context()
    for _batch in candidate_source(ctx, CANDIDATE_BUDGET):
        # This driver judges nothing between pulls: it takes every pass the
        # source will give it, exactly as the single loop did.
        pass
    data_full, rung, hyps = ctx.data_full, ctx.rung, ctx.hyps
    f_probe, f_vote, vote = ctx.f_probe, ctx.f_vote, ctx.vote
    # THE FAR-FIELD LAYERS.  The exploration above is finite by construction:
    # every pass triangulates, so whatever a set of images holds beyond the
    # reach of its own baseline is either dropped or stamped at a fictitious
    # depth (BadlandPanorama, parallax-poverty 0.998: a shell at depth ~6900
    # from ~0.2 deg of implied parallax, and not one point at infinity).  The
    # rotation-only reading is already in the run as the vote's second family
    # and as a seeding pathway; here it becomes a COMMITTED member, so the
    # observations the finite passes cannot price are priced by the model that
    # can -- bearing without range.
    #
    # EVERY SET OF IMAGES HAS BOTH READINGS.  Each committed finite hypothesis
    # gets a far-field sibling on its own frames and its own working set, and
    # the capture gets one over the whole admission.  Neither is a rival of the
    # near layer: on most captures the finite hypotheses hold the near objects
    # and these hold the horizon, in a shared rotation frame, and a later rung
    # merges them.  Rung 1's job is to commit both cheaply, not to choose.
    #
    # Unconditional, because the far field is a LAYER OF MOST SCENES rather
    # than a degenerate-capture fallback.  A trigger on parallax poverty made
    # every low-poverty capture silent about its far field, when the honest
    # answer there is a small layer, and a small layer measured is a fleet-wide
    # far-field mass census that a skipped one is not.
    #
    # A group layer is fit INDEPENDENTLY of its sibling's rotations: its later
    # value is as a referee of that finite basin, and a layer inherited from the
    # basin it referees could never indict it.
    #
    # All of them land after the complement is exhausted and before the rank;
    # none stamps a coverage claim, donates or receives frames, or enters the
    # ranking (qualification stays a finite-structure verdict).  They join the
    # set AFTER the finite hypotheses, which are exactly what they were.
    # Every finite candidate, in commit order, for the far layers to pair with.
    layered = list(enumerate(hyps))
    f_rot, f_src = far_field_focal(f_probe, f_vote)
    far_idx = far_field_layers(rung, layered, data_full, f_rot, f_src, len(layered))
    capture_far_layer(rung, far_idx, data_full, f_rot, f_src)

    # THE RELAXATION RUNG.  Every rotation-only member the phase above
    # committed is relaxed into a finite sibling and committed beside it: the
    # rows its model refused carry the baselines its model has no place for, so
    # the same evidence prices camera centres and depths.  It lands here, as
    # rung 1's LAST exploration phase, because it needs the far layers' arrays
    # (which the battery clears), and because a member measured before the
    # relaxation would be measured on rotations the relaxation moves.
    #
    # THE COVER (prototype, ``SFMTOOL_RELAX_COVER=1``): rotation-only members
    # grown outward from the pick over the covisibility graph, relaxed up to
    # the fill-in and gated against the pick, take the relaxation's place; the
    # layers above stay committed but are not relaxed.  The joint adjustment
    # of the grown set runs after the evaluation battery, which never sees the
    # cover's members.
    cover = None
    if seed_cover.cover_on():
        cover = grow_cover(rung, data_full, hyps, f_rot, f_src)
    elif relax_on():
        relax_far_layers(rung, data_full)
    # THE POOL (prototype, ``SFMTOOL_SEED_POOL=1``): small sets solved in both
    # fields and cross-checked; it commits members and one ``pooled`` merge
    # per group beside the set and reaches neither the rank nor the battery.
    pool = None
    if seed_pool.pool_on():
        pool = pool_phase(rung, data_full, hyps, f_probe, f_rot, f_src)

    # THE RANK.  The recorded order of the set: qualified first, commit order
    # otherwise.  It is ADVISORY and decides nothing -- ranking, refusal and
    # trimming read the stored evaluation evidence in a later pass, and the set
    # is what ships.
    win = next(
        (k for k, h in enumerate(hyps) if qualifies(h)),
        0,
    )
    n_qual = sum(1 for h in hyps if qualifies(h))
    if len(hyps) > 1:
        print(
            f"rank: {len(hyps)} hypotheses committed, {n_qual} qualified; "
            f"hypothesis {win} ships first"
            + ("" if n_qual else " (no qualifier; the first hypothesis ships)")
        )
    # THE PRODUCT.  Everything above this line is the exploration: the focal
    # vote, the probe/widen/verify/release passes, the hypothesis loop, the
    # far-field layers, the relaxation and the rank.  The stage ends here BY
    # DEFINITION: exploration is over when the basin structure is on disk.  It
    # ships `sfmr/candidate_solves/`, and that directory IS the product: the
    # whole set, its manifest, nothing else to read, no stamp in any path.
    #
    # THE EVIDENCE, before the product goes out: every committed member
    # measured by the evaluation battery, attached to its own manifest
    # entry (and to its corpus record), so what ranks and refuses the set
    # later does not have to re-derive any of it.  Peer corroboration --
    # how far each candidate stands from its rivals where they overlap --
    # rides in the same block.
    attach_evaluation(rung, hyps, data_full, f_vote)
    if cover is not None:
        merge_cover(rung, cover)
    path = write_candidate_solves(
        rung,
        win,
        f_vote,
        None if vote is None else vote[1],
        extra=None if pool is None else {"pool": pool},
    )
    n_rel = sum(1 for h in rung.hypotheses if h["release_file"] is not None)
    print(
        f"\nRUNG 1 COMPLETE (top {rung.n} clusters): "
        f"{len(rung.hypotheses)} hypotheses committed, {n_qual} qualified, "
        f"{n_rel} released, {rung.memo_hits} probes memoized; "
        f"the rank puts h{win} first "
        f"(the set is the product, nothing is discarded); "
        f"{path.relative_to(WS).as_posix()} [{elapsed():.1f}s]"
    )
    write_evolution(ctx, rung, win, n_qual)


def run_pipeline(
    obs_c,
    obs_i,
    u,
    data,
    n_img,
    n_cl,
    cap,
    f_probe,
    f_vote,
    f_grid,
    rung,
    hyp=0,
    required=True,
):
    """One full seed-exploration -> focal-scan -> release pass.

    Returns every distinct candidate the pass's ladder generated, rank-ordered:
    each is a released estimate (poses, focal, released inlier fraction, flags,
    and the working set it was measured on) for ``main`` to commit.

    ``hyp`` is the hypothesis index the pass belongs to; it only tags the
    stage-1 census lines, so hypothesis 0's checkpoints keep the names they
    always had.
    ``required`` is the exploration's contract: the first hypothesis MUST
    produce a reconstruction (a capture whose full admission cannot seed has no
    seed stage), while a complement that explores nothing simply returns None
    and ends the loop.
    """
    _CENSUS["tag"] = "nosel" + (f"-h{hyp}" if hyp else "")
    _CENSUS["n_attempt"] = 0
    # The pass index, bound here because ``hyp`` is rebound by a loop inside
    # ``attempt`` and the evolution records are stated per pass.
    pass_idx = int(hyp)
    # The capture's vote diagnostics, read off the rung once for the seed-class
    # heuristics in the closures below.
    vote_poverty = float(rung.intrinsics["parallax_poverty"])
    vote_rot_n = int(rung.intrinsics["n_rotation"])

    # The structure-free focal measurement COMMENSURABLE with what this pass
    # solves -- the comparator the scan tiebreak, the divergence guard and the
    # flagged fallback all read.  Pinhole: the pairwise vote.  Equidistant: the
    # verdict's own focal.  Both are used RAW (no measured directional bias
    # survives in either family), and the pinhole vote is NOT a fallback under
    # a fisheye context; the two parameterize different maps.
    if fisheye_stage1():
        fisheye = rung.intrinsics["fisheye"]
        f_indep = float(fisheye["focal_px"])
        vote_iqr = float(fisheye.get("pool_spread") or 0.0)
    else:
        f_indep = f_vote
        vote_iqr = rung.intrinsics["pool_spread"]
    # The structure-free measurement AND ITS PRECISION, for the finalization's
    # vote-vs-structure arbitration (see `_finalize_seed`'s contradiction test).
    # `f_center` is the measurement in the solve's parameterization; `f_band`
    # is a multiplicative half-width in log-focal.
    f_center = None if f_indep is None else float(f_indep)
    f_band = None if f_center is None else max(vote_iqr, VOTE_BAND_FLOOR_LOG)

    def attempt(wk, nw, keep, rc_only=False, allow_rc=True):
        """One working set through probe -> widen -> photometric verify,
        arbitrating SEED CHUNKS by their widened outcome.

        rc_only runs just the rotation-core hypothesis (the parallax-poor
        fast path: covis factorization chunks are what starve there, and
        the native-level ones are the most expensive stage of the whole
        pipeline).  allow_rc=False skips rotation-core entirely (thinned
        working sets have had their redundancy — the H-edge fuel —
        deliberately removed).

        Ladder-widen for focal observability: a sliver of a long orbit fits
        ANY focal at high inlier fraction (bas-relief compensation), so both
        the focal scan and the release only mean something on a wide arc.
        The photometric pass localizes anchors (valid points, >= 3 posed
        views, best stored warp-consistency first) in every posed view; an
        image that keeps too little photometric support is a junk rung the
        geometric gates missed — un-pose it before the focal scan.  The
        verified keypoints themselves stay OUT of the estimation: the
        localization renders through the current geometry, so they carry a
        bias toward the probe focal (seoul's scan moved from 336 to 432 when
        fed them) — appearance VERIFIES, geometry decides.

        A chunk whose core probes with parallax can still starve the widen
        ladder (the widen gate scales with the core's own consensus, so a
        tight core can reject every rung another chunk's core accepts) —
        so a starved widen tries the next seed chunk before the caller
        escalates thinning.
        """
        o_c, o_i, o_u, o_f, nms, rank = wk
        # The set the CURRENT try solves on.  It is the attempt's own working
        # set everywhere except inside a group-local re-admission (stage B),
        # which swaps in a denser set derived for that group's images; every
        # stage below reads it from here so the swap is one assignment rather
        # than a parameter threaded through the probe, the widen and the
        # verify.  `wk` itself stays the GLOBAL (stage-A) working set, which is
        # what the coverage claim and the complement are stated in.
        cur = {
            "wk": wk,
            "n_cl": n_cl,
            "data": data,
            "seed": None,
            "nbr_key": None,
            # The evolution serial of the candidate the current try is
            # developing, so the stages downstream of a probe attribute
            # themselves to it without threading it through every call.
            "evo": None,
        }
        # This level's image restriction, as a key: it is the other half of a
        # working set's identity beside the re-admitted neighbourhood.
        keep_key = tuple(int(x) for x in keep)

        def use_workset(w=None, ncl=None, d=None, seed=None):
            """Point the current try at a working set (the attempt's own when
            called with nothing)."""
            cur["wk"] = wk if w is None else w
            cur["n_cl"] = n_cl if ncl is None else ncl
            cur["data"] = data if d is None else d
            cur["evo"] = None
            # The seed group this try grew from, in the DATA image frame: the
            # committed hypothesis records where its geometry came from.
            cur["seed"] = seed

        def finish(cand, near_static=False):
            _, par, rvec, tvec, pts, posed, med_inl = cand
            # The current try's set (the attempt's own, or a group-local one).
            o_c, o_i, o_u, o_f, nms, rank = cur["wk"]
            n_cl_w, data_w = cur["n_cl"], cur["data"]
            att_n = _CENSUS["n_attempt"]
            _CENSUS["n_attempt"] += 1
            stage1_census(f"01-probe-{_CENSUS['tag']}-{att_n:02d}", data_w, keep, posed)
            print(f"probe done (parallax {par:.2f} deg) [{elapsed():.1f}s]; widening")
            rvec, tvec, pts, posed, _accepted = widen(
                rvec,
                tvec,
                pts,
                posed,
                f_probe,
                o_c,
                o_i,
                o_u,
                nw,
                n_cl_w,
                rank,
                gate=0.35 * med_inl,
            )
            print(f"widened to {int(posed.sum())}/{nw} images [{elapsed():.1f}s]")
            evo_stage(
                cur["evo"],
                "post-widen",
                data_w,
                keep,
                f_probe,
                rvec,
                tvec,
                pts,
                posed,
                wk=cur["wk"],
                widen_gate=0.35 * med_inl,
                probe_med_inl=med_inl,
            )
            stage1_census(f"02-widen-{_CENSUS['tag']}-{att_n:02d}", data_w, keep, posed)
            # PHOTOMETRIC VERIFY.  The anchors are localized in every posed
            # view and a frame that keeps too little support is un-posed: an
            # image the geometric gates admitted on depth-noisy structure is
            # a junk rung the focal scan must not read.  The verified
            # keypoints themselves stay OUT of the estimation -- the
            # localization renders through the current geometry, so they
            # carry a bias toward the probe focal.  Appearance VERIFIES,
            # geometry decides.  It is also the rung's largest cost bucket,
            # which is why it is a mode rather than a constant.
            if rung.verify == "full":
                pv = np.bincount(o_c[posed[o_i]], minlength=n_cl_w)
                cand_a = np.nonzero(~np.isnan(pts[:, 0]) & (pv >= 3))[0]
                cand_a = cand_a[np.argsort(data_w["cl_quality"][cand_a], kind="stable")]
                anchors = cand_a[:N_ANCHORS]
                a_of_cl = np.full(n_cl_w, -1, np.int64)
                a_of_cl[anchors] = np.arange(len(anchors))
                sub = np.nonzero(posed)[0]
                rows = np.nonzero((a_of_cl[o_c] >= 0) & posed[o_i])[0]
                ai = a_of_cl[o_c[rows]]
                order = np.argsort(ai, kind="stable")
                rows, ai = rows[order], ai[order]
                sub_of_full = np.full(nw, -1, np.int64)
                sub_of_full[sub] = np.arange(len(sub))
                ph_a, a_i, ph_uv = localize_anchors(
                    nms,
                    sub,
                    rvec,
                    tvec,
                    f_probe,
                    pts[anchors],
                    ai,
                    sub_of_full[o_i[rows]],
                    o_f[rows],
                )
                kept_per_img = np.bincount(a_i, minlength=nw)
                floor = max(15, 0.2 * np.median(kept_per_img[sub]))
                for j in sub:
                    if kept_per_img[j] < floor:
                        posed[j] = False
                        print(
                            f"  un-posing image {j}: {kept_per_img[j]} verified obs "
                            f"(floor {floor:.0f})"
                        )
                print(
                    f"photometric verify kept {int(posed.sum())}/{len(sub)} images "
                    f"[{elapsed():.1f}s]"
                )
                evo_stage(
                    cur["evo"],
                    "post-verify",
                    data_w,
                    keep,
                    f_probe,
                    rvec,
                    tvec,
                    pts,
                    posed,
                    wk=cur["wk"],
                    verify_floor=float(floor),
                )
            stage1_census(
                f"03-verify-{_CENSUS['tag']}-{att_n:02d}", data_w, keep, posed
            )
            pi = np.nonzero(posed)[0]
            # The outcome's median reprojection residual at the probe focal,
            # over the rows it holds: the last continuous term of
            # `outcome_key`, which ranks outcomes that tie on reach and kept
            # frames.
            med_res = stage_metrics(o_c, o_i, o_u, rvec, tvec, pts, posed, f_probe)[
                "median_px"
            ]
            return {
                "wk": cur["wk"],
                # The attempt's GLOBAL working set, kept beside the solved one:
                # the coverage claim and the complement are stated in stage A's
                # cluster space whatever the solve ran on.  The same object
                # when no re-admission happened.
                "wk_global": wk,
                "n_cl": n_cl_w,
                "data": data_w,
                "nw": nw,
                "keep": keep,
                "rvec": rvec,
                "tvec": tvec,
                "pts": pts,
                "posed": posed,
                "kept": int(posed.sum()),
                "med_res": None if med_res is None else float(med_res),
                # Exploration reach (this pass's graph) and QUALIFICATION reach
                # (the capture's).  The exploration compares working sets of
                # one admission; the rank compares hypotheses across
                # admissions, and only the capture-level graph is common to
                # them.
                "reach": float(reach_of(keep[pi])),
                "reach_capture": float(capture_reach_of(keep[pi])),
                # Whether this outcome's SEED was one the near-static gate
                # rejected and the attempt finished anyway once nothing else
                # survived.  The gate's verdict travels with the outcome, so
                # the ladder can rank on it and the release can flag it.
                "near_static_seed": bool(near_static),
                "seed_frames": cur["seed"],
                # The evolution record this outcome develops.
                "evo": cur["evo"],
            }

        covis = build_covisibility(o_c, o_i, nw, n_cl)
        groups = [g.images for g in itertools.islice(covis.seed_image_groups(), 8)]
        best = None  # best starved widened outcome across chunks
        # Deferred PROBES carry the working set they were probed on: under a
        # group-local re-admission two chunks are two cluster spaces, and a
        # probe's pts/posed arrays only mean anything in their own.  (Deferred
        # OUTCOMES already carry theirs on the outcome dict.)
        low_par = None  # max-parallax probe fallback if no chunk clears 1 deg
        gated = []  # probes rejected as unmeasurable (last-resort fallback)
        # Best probe inlier fraction of every group probed in this attempt.
        probe_max = 0.0
        tried_rc = False

        def workset():
            return (cur["wk"], cur["n_cl"], cur["data"])

        def finish_on(held, near_static=False):
            cand, ws, serial = held
            use_workset(*ws)
            cur["evo"] = serial
            return finish(cand, near_static=near_static)

        def committable(outcome):
            """The commit bar: posed count and coverage reach, identical to
            the level loop's break bar."""
            return outcome["kept"] >= COMMIT_MIN_KEPT and outcome["reach"] >= 0.60

        def defer(outcome, nxt):
            """Below-bar outcome: report it and keep it as a fallback.

            The fallback outcomes are ordered by ``outcome_key``, the same
            key that orders healthy outcomes, so the order the groups were
            tried in does not decide which one is kept."""
            nonlocal best
            print(f"widen starved; trying {nxt}")
            evo_reason(outcome.get("evo"), "deferred_starved_widen")
            if best is None or outcome_key(outcome) < outcome_key(best):
                best = outcome

        def try_rotation_core():
            rc = (
                rotation_core_rays(o_c, o_i, o_u, nw, n_cl, f_probe)
                if fisheye_stage1()
                else rotation_core(o_c, o_i, o_u, nw, n_cl, f_probe)
            )
            if rc is None:
                return None
            print(
                f"rotation core: poses {int(rc[5].sum())}/{nw}, "
                f"inlier<2px {100 * rc[0]:5.1f}%, parallax {rc[1]:.2f} deg "
                f"[{elapsed():.1f}s]"
            )
            return rc

        def open_evo(cand, kind, **channels):
            """Open the evolution record of a probe outcome and dump its
            post-probe state.  Returns the serial (None off the corpus)."""
            if not evo_on():
                return None
            serial = evo_candidate(
                kind,
                pass_index=pass_idx,
                level=level,
                probe_inlier_2px=float(cand[0]),
                probe_parallax_deg=float(cand[1]),
                probe_posed=int(cand[5].sum()),
                probe_med_inl=float(cand[6]),
                near_static_seed_probe=bool(cand[1] < NEAR_STATIC_DEG),
                working_n_clusters=int(cur["n_cl"]),
                working_n_obs=int(len(cur["wk"][0])),
                working_n_images=int(nw),
                local_admission=(cur["data"] or {}).get("local_admission"),
                seed_frames=cur["seed"],
                **channels,
            )
            cur["evo"] = serial
            evo_stage(
                serial,
                "post-probe",
                cur["data"],
                keep,
                f_probe,
                cand[2],
                cand[3],
                cand[4],
                cand[5],
                wk=cur["wk"],
            )
            return serial

        # On parallax-poor captures the far-field rotation skeleton is the
        # seed that works — try it before the covis factorization chunks.
        # It reads the attempt's OWN (stage-A) set: it is a capture-wide
        # far-field fit, not a seed group.
        if allow_rc and (rc_only or vote_poverty >= 0.55):
            tried_rc = True
            use_workset()
            cand = try_rotation_core()
            if cand is not None:
                serial = open_evo(cand, "rotation_core")
                if cand[1] >= NEAR_STATIC_DEG:
                    outcome = finish(cand)
                    if committable(outcome):
                        return outcome
                    defer(outcome, "covis seed groups")
                elif low_par is None or cand[1] > low_par[0][1]:
                    evo_reason(serial, "near_static_seed_skipped")
                    low_par = (cand, workset(), serial)
                else:
                    evo_reason(serial, "near_static_seed_skipped")
        if rc_only:
            if best is not None:
                return best
            # The near-static fallback: a seed the gate rejected, finished
            # because nothing else survived.  It carries the verdict forward.
            return finish_on(low_par, near_static=True) if low_par is not None else None

        def group_workset(group_list):
            """Point the current try at the working set for ``group_list``'s
            images, re-admitted locally (stage B), or leave it at the
            attempt's own when the re-admission produces nothing.

            The image set is the groups' frames PLUS everything covisible with
            them in the attempt's own graph.  A group of five frames on its own
            would rank coarseness off five viewpoints and leave the widen
            ladder nothing beyond them; its covisible neighbourhood is the part
            of the capture this seed can actually grow into, and it is what the
            ladder resects against rung by rung.

            The re-admitted clusters keep their FULL member lists, so a frame
            outside the neighbourhood still contributes wherever it sees one --
            the neighbourhood bounds what the ranking is measured on, not what
            the solve may reach."""
            imgs = np.unique(np.concatenate([np.asarray(g) for g in group_list]))
            seen = np.unique(o_c[np.isin(o_i, imgs)])
            nbr = np.unique(np.concatenate([imgs, o_i[np.isin(o_c, seen)]]))
            # The re-admission's ONLY input, so it is the working set's identity:
            # `local_admission` is a pure function of this image set given the
            # rung, and the restriction below is a pure function of `keep`.
            nbr_key = tuple(int(x) for x in keep[nbr])
            cur["nbr_key"] = None
            hit = rung.workset_memo.get((nbr_key, keep_key))
            if hit is not None:
                w, n_cl_w, d = hit
                cur["nbr_key"] = nbr_key
                use_workset(w, n_cl_w, d, seed=keep[imgs])
                return w
            d = rung.local_admission(keep[nbr])
            if d is None:
                return None
            # Down to this level's image frame, exactly as the level loop
            # narrows the global set (`keep` maps working -> data image).
            imap = np.full(len(d["names"]), -1, np.int64)
            imap[keep] = np.arange(len(keep))
            m = imap[d["obs_i"]] >= 0
            w = (
                d["obs_c"][m],
                imap[d["obs_i"][m]],
                d["obs_uv"][m],
                d["obs_f"][m],
                nms,
                d["adm_rank"][d["obs_c"][m]],
            )
            la = d["local_admission"]
            print(
                f"group-local admission: {len(nbr)} images "
                f"({len(imgs)} seed + covisible), {la['n_clusters']} clusters "
                f"(min radius {la['min_radius_px']:.1f} px), {int(m.sum())} "
                f"members vs {int(np.isin(o_i, nbr).sum())} global "
                f"[{elapsed():.1f}s]"
            )
            cur["nbr_key"] = nbr_key
            rung.workset_memo[(nbr_key, keep_key)] = (w, d["n_cl"], d)
            use_workset(w, d["n_cl"], d, seed=keep[imgs])
            return w

        def try_group_list(group_list):
            """Probe -> widen -> verify EVERY seed group, one group per working
            set; return the best HEALTHY outcome or None.

            The groups are probed first and gated against the best probe
            consensus over all of them, so a group's gate does not depend on
            which groups happened to be probed before it.  Every group the gate
            passes is then finished, and among the outcomes that clear the
            commit bar the one ``outcome_key`` ranks first is returned: which
            group was tried first decides nothing.  Each sub-healthy result
            folds into the enclosing ``best`` / ``low_par``
            fallbacks the attempt arbitrates at its end, by the same key.

            Under a group-local re-admission the chunk is ONE group: the whole
            point is a working set derived for the images being seeded, and two
            groups in one chunk would split N_local between them."""
            nonlocal best, low_par, probe_max
            probed = []
            for group in group_list:
                grp = [group]
                gk = tuple(
                    int(x)
                    for x in keep[
                        np.unique(np.concatenate([np.asarray(g) for g in grp]))
                    ]
                )
                use_workset(seed=np.asarray(gk, dtype=np.int64))
                local = group_workset(grp)
                o_c, o_i, o_u, _o_f, _nms, rank = cur["wk"]
                n_cl = cur["n_cl"]
                if local is None:
                    print("group-local admission: nothing to re-admit; global set")
                # A probe is memoizable exactly when its working set has an
                # identity in the key: the re-admission ran (so the arrays are a
                # function of the neighbourhood and `keep` rather than of the
                # pass's own admission, which the complement changes under it).
                p_key = (
                    None
                    if cur["nbr_key"] is None
                    else (gk, cur["nbr_key"], keep_key, float(f_probe))
                )
                memo = None if p_key is None else rung.probe_memo.get(p_key)
                if memo is not None:
                    rung.memo_hits += 1
                    cand = copy_probe(memo)
                    print(
                        f"seed group {[int(k) for k in gk]}: probe memoized "
                        f"(inlier<2px {100 * cand[0]:5.1f}%, parallax "
                        f"{cand[1]:.2f} deg) [{elapsed():.1f}s]"
                    )
                elif fisheye_stage1():
                    # Ray-space two-view init replaces the affine
                    # factorization outright (Phase 2): weak-perspective
                    # factorization assumes a locally-linear image map, which
                    # is exactly what an equidistant fisheye is not.
                    grown_list = grow_to_cap_rays(
                        [np.asarray(g) for g in grp],
                        f_probe,
                        o_c,
                        o_i,
                        o_u,
                        nw,
                        n_cl,
                        cap,
                        rank,
                    )
                else:
                    seed = []
                    for group in grp:
                        imgs = np.asarray(group)
                        wd = factorize_window(o_c, o_i, o_u, imgs)
                        seed.append((imgs, wd))
                        state = (
                            "sparse"
                            if wd is None
                            else f"{len(wd[2][2])} span-2 clusters"
                        )
                        print(
                            f"seed group {[int(k) for k in imgs]}: {state} "
                            f"[{elapsed():.1f}s]"
                        )
                    grown_list = grow_to_cap(
                        seed,
                        f_probe,
                        o_c,
                        o_i,
                        o_u,
                        nw,
                        n_cl,
                        cap,
                        rank,
                    )
                if memo is None:
                    cand = None
                    rank_c = cluster_rank(o_c, rank, n_cl)
                    for hyp, grown in enumerate(grown_list):
                        rvec, tvec, pts, posed, med_inl = grown
                        out = adjust_point_subset(
                            make_cam(f_probe),
                            o_c,
                            o_i,
                            o_u,
                            rvec,
                            tvec,
                            pts,
                            row_budget(posed, rank_c),
                            opt_f=False,
                            # One plain solve: a probe is a grown seed at the
                            # probe focal, before any scan, and either mirror
                            # hypothesis may be the wrong one.  Its score is
                            # the share of every row the solve fits, which
                            # needs no observation set aside first.
                            plain=True,
                            max_nfev=30,
                        )
                        rvec, tvec, pts = out["state"]
                        inl = float(out["inlier_fraction"])
                        par = core_parallax(rvec, tvec, pts, posed, o_c, o_i)
                        print(
                            f"probe hyp {hyp}: poses {int(posed.sum())}/{nw}, "
                            f"inlier<2px {100 * inl:5.1f}%, parallax {par:.2f} deg "
                            f"[{elapsed():.1f}s]"
                        )
                        if cand is None or inl > cand[0]:
                            cand = (inl, par, rvec, tvec, pts, posed, med_inl)
                    if p_key is not None and cand is not None:
                        rung.probe_memo[p_key] = copy_probe(cand)
                if cand is None:
                    continue
                probed.append(
                    (gk, cand, workset(), cur["seed"], cur["nbr_key"], p_key, memo)
                )
            if not probed:
                return None
            # The measurability gate's reference: the best probe over EVERY
            # group of this attempt, not over the groups probed so far.
            probe_max = max(probe_max, max(r[1][0] for r in probed))
            healthy = []
            for gk, cand, ws, seed, nbr_key, p_key, memo in probed:
                use_workset(*ws, seed=seed)
                cur["nbr_key"] = nbr_key
                gate = max(PROBE_GATE_ABS, PROBE_GATE_REL * probe_max)
                serial = open_evo(
                    cand,
                    "covis_group",
                    seed_group=[int(x) for x in gk],
                    probe_gate=float(gate),
                    probe_max_this_attempt=float(probe_max),
                    probe_memoized=memo is not None,
                )
                if cand[0] < gate:
                    print(
                        f"probe consensus {100 * cand[0]:5.1f}% below the "
                        f"measurability gate {100 * gate:5.1f}% (parallax "
                        f"{cand[1]:.2f} deg); trying next groups"
                    )
                    evo_reason(serial, "probe_gated")
                    gated.append((cand, workset(), serial))
                    continue
                if cand[1] < NEAR_STATIC_DEG:
                    print(
                        "core parallax too low (near-static seed); trying next groups"
                    )
                    evo_reason(serial, "near_static_seed_skipped")
                    if low_par is None or cand[1] > low_par[0][1]:
                        low_par = (cand, workset(), serial)
                    continue
                # The WIDEN and the VERIFY are the other four fifths of a
                # repeated group's cost, and they are the same function of the
                # same key: `finish` reads the memoized probe, the memoized
                # working set and this level's frames, and nothing else that a
                # complement changes.  Two fields do come off the PASS -- the
                # exploration reach is measured on the pass's own covisibility
                # graph, and `wk_global` is the pass's stage-A arrays -- so they
                # are recomputed on the hit rather than replayed.
                held = None if p_key is None else rung.finish_memo.get(p_key)
                if held is not None:
                    rung.memo_hits += 1
                    outcome = dict(held)
                    for k in ("rvec", "tvec", "pts", "posed"):
                        outcome[k] = held[k].copy()
                    outcome["wk_global"] = wk
                    outcome["evo"] = serial
                    pi = np.nonzero(outcome["posed"])[0]
                    outcome["reach"] = float(reach_of(keep[pi]))
                    outcome["reach_capture"] = float(capture_reach_of(keep[pi]))
                    evo_stage(
                        serial,
                        "post-widen",
                        outcome["data"],
                        outcome["keep"],
                        f_probe,
                        outcome["rvec"],
                        outcome["tvec"],
                        outcome["pts"],
                        outcome["posed"],
                        wk=outcome["wk"],
                        widen_memoized=True,
                    )
                    print(
                        f"widen and verify memoized: {outcome['kept']}/{nw} "
                        f"images, reach {100 * outcome['reach']:.0f}% "
                        f"[{elapsed():.1f}s]"
                    )
                else:
                    outcome = finish(cand)
                    if p_key is not None:
                        rung.finish_memo[p_key] = {
                            k: (v.copy() if isinstance(v, np.ndarray) else v)
                            for k, v in outcome.items()
                        }
                if committable(outcome):
                    healthy.append(outcome)
                    continue
                defer(outcome, "next seed groups")
            if not healthy:
                return None
            ranked = sorted(healthy, key=outcome_key)
            if len(ranked) > 1:
                # An outcome with no triangulated posed observation has no
                # median residual (None); outcome_key ranks it last on that term.
                med = ranked[0]["med_res"]
                med_txt = "n/a" if med is None else f"{med:.2f} px"
                print(
                    f"{len(ranked)} seed groups clear the commit bar; committing "
                    f"{[int(k) for k in ranked[0]['seed_frames']]} (reach "
                    f"{100 * ranked[0]['reach']:.0f}%, kept {ranked[0]['kept']}, "
                    f"median residual {med_txt})"
                )
            for o in ranked[1:]:
                evo_reason(o.get("evo"), "outranked_in_attempt")
            return ranked[0]

        outcome = try_group_list(groups)
        if outcome is not None:
            return outcome
        if allow_rc and not tried_rc and best is None:
            use_workset()
            cand = try_rotation_core()
            if cand is not None:
                serial = open_evo(cand, "rotation_core")
                if cand[1] >= NEAR_STATIC_DEG:
                    outcome = finish(cand)
                    if committable(outcome):
                        return outcome
                    defer(outcome, "the attempt fallbacks")
                elif low_par is None or cand[1] > low_par[0][1]:
                    evo_reason(serial, "near_static_seed_skipped")
                    low_par = (cand, workset(), serial)
                else:
                    evo_reason(serial, "near_static_seed_skipped")
        if best is not None:
            return best
        if low_par is not None:
            # The near-static fallback: a seed the gate rejected, finished
            # because nothing else survived.  It carries the verdict forward.
            return finish_on(low_par, near_static=True)
        if gated:
            # Last resort only: an unmeasurable probe still beats no seed at
            # all, but it loses to any widened outcome and to the parallax
            # fallback (20240614_224422531: deferring to a 98.4%/0.45 deg
            # low_par window moved the final from +8.3% to -7.1%).
            held = max(gated, key=lambda c: c[0][0])
            print(
                f"no measurable window; falling back to the best gated probe "
                f"({100 * held[0][0]:.1f}%, parallax {held[0][1]:.2f} deg)"
            )
            return finish_on(held)
        return None

    # Adaptive covisibility thinning: casual video often moves too slowly
    # for adjacent-image parallax (GT medians 0.08-0.93 deg per step across
    # the phone-video fleet), and a parallax-starved seed strands the whole
    # ladder at a sliver of the capture.  The working set is thinned by
    # COVISIBILITY, not frame order (the bootstrap is order-free end to
    # end): a greedy sweep keeps an image only when its shared-cluster
    # count with every already-kept image is below tau, so dense redundant
    # viewpoint blobs thin out while coverage survives — on video this
    # reproduces frame striding (covisibility decays with frame distance),
    # on unordered sets it thins burst-duplicates striding cannot see.
    # Each tau level runs the full probe/widen/verify attempt; a HEALTHY
    # outcome commits immediately, otherwise tau drops 3x (all on the SAME
    # clusters file — no re-matching) and the best-covering attempt wins.
    # Probe parallax alone cannot arbitrate this: cc bootstraps fine from a
    # 1.26-deg probe while the parallax-starved phone videos die from
    # identical numbers — the downstream outcome is the only reliable
    # signal.  The pairwise vote above stays at the full native set on
    # purpose: thinned pair graphs degraded it badly (telephoto case: -10%
    # native, -52% at a x16-equivalent thinning).
    # Covisibility-banded thinning (ClusterCovisibility.thin_to) and reach
    # (>= 8 shared clusters) are native kernels — order-free redundancy
    # thinning and the sliver-vs-wide reach signal live in the core covis
    # object, no Python re-derivation of the counts matrix.
    #
    # Two graphs, deliberately: the pass's OWN covisibility drives the thinning
    # (`thin_to`) and the exploration's reach signals — the ladder is choosing
    # among working sets of the admission it is solving — while the
    # CAPTURE-level graph, the full admission's, is what the arbitration's
    # gates and the narrow-reach flag read.  On the first hypothesis the two
    # ARE the same graph (the pass admission is the full one), so it is built
    # once and shared.
    covis_capture = _COVIS_CAPTURE["v"]
    covis_full = (
        covis_capture
        if obs_c is _COVIS_CAPTURE["obs_c"]
        else build_covisibility(obs_c, obs_i, n_img, n_cl)
    )
    n0 = n_img

    def reach_of(orig_posed):
        return covis_full.reach(np.ascontiguousarray(orig_posed, np.uint32), 8)

    def capture_reach_of(orig_posed):
        """Coverage reach on the CAPTURE-level graph -- what qualification, the
        commit bar the rank reads, and the narrow-reach flag mean by reach.
        Identical to ``reach_of`` on the first hypothesis."""
        if covis_full is covis_capture:
            return reach_of(orig_posed)
        return capture_reach(orig_posed)

    # Coverage reach saturates as a quality signal (graph coverage cannot
    # separate a focal-blind video sliver from a sparse-but-wide photo
    # solve: dl-sliver 53% vs south-building-healthy 61%), so the health
    # bar below is an EXPLORATION threshold, not a verdict — below it we
    # keep trying thinner working sets.  Attempts are ordered by the scan
    # spread first: the coarse fixed-f scan of a solve that reads focal
    # peaks (dl thinned: 67->85->67), a bas-relief solve fits every
    # candidate equally (204251146: 71.8-72.8% across the grid).  The spread
    # only orders the attempts, no bar is set on it; coverage breaks ties.
    def coverage(att):
        return att["kept"] * min(att["reach"], 0.60)

    def scan_spread(att):
        """Spread (max - min inlier fraction) of the coarse fixed-f scan
        over the attempt's geometry, which orders the ladder's attempts.

        Measured in the attempt's OWN working set: an outcome carries the
        cluster space it was solved in (a group-local re-admission is not the
        pass's), so the cluster count and the per-observation rank the BA row
        budget reads both come off the outcome rather than the pass.

        The inlier fraction at each focal of ``f_grid`` is kept on the outcome
        as ``scan_inliers``: the coarse pass of ``release_from`` is this scan,
        and reads it from there."""
        o_c, o_i, o_u, rank_o = att["wk"][0], att["wk"][1], att["wk"][2], att["wk"][5]
        posed = att["posed"]
        n_cl_w = att["n_cl"]
        # The posed set is fixed across the grid, so every candidate's inlier
        # fraction is over the same denominator.
        rows = row_budget(posed, cluster_rank(o_c, rank_o, n_cl_w))
        scan = adjust_at_focals(
            f_grid, f_probe, o_c, o_i, o_u, att["rvec"], att["tvec"], n_cl_w, rows, 25
        )
        inls = [c[0] for c in scan]
        att["scan_inliers"] = inls
        # The grid's own peak, kept on the outcome: the ladder's evidence needs
        # a focal for an attempt that has not released one yet, and this is the
        # attempt's best fixed-f answer measured on its own geometry.
        att["f_peak"] = float(f_grid[int(np.argmax(inls))])
        return max(inls) - min(inls)

    def score(att):
        return (att["spread"], coverage(att))

    def outcome_key(o):
        """Order of one attempt's finished outcomes, best first (a sort key).

        Exploration reach first (the share of the pass's images the posed set
        is covisibility-connected to), then kept frames, then the median
        reprojection residual at the probe focal, lower first; a tie on all
        three goes to the seed group whose image names, sorted, come first.
        Every term is a property of the outcome, so the order the seed groups
        were tried in decides nothing (specs/core/geometry/seed-hypothesis-loop.md,
        Choice among seed groups)."""
        med = o.get("med_res")
        sf = o.get("seed_frames")
        names = (
            ()
            if sf is None
            else tuple(sorted(str(data["names"][int(k)]) for k in np.asarray(sf)))
        )
        return (
            -float(o["reach"]),
            -int(o["kept"]),
            np.inf if med is None or not np.isfinite(med) else float(med),
            names,
        )

    # The focal the ladder's far fits are measured at: the capture-level vote,
    # in the solve's own parameterization.  Fixed for the whole pass, so two
    # attempts are always compared through the same lens.
    f_far = f_probe if (fisheye_stage1() or f_vote is None) else float(f_vote)

    def attempt_evidence(att):
        """The attempt's own INDEPENDENT far-field fit, and what it says about
        the attempt: how far the attempt's camera motion is from the rotation
        the pair evidence supports, and how much of the far field the attempt
        leaves its own far layer to price.

        Memoized on the outcome, and computed only for attempts the ladder
        actually compares -- a pass with one attempt makes no ranking decision
        and pays nothing.  The fit is the far layer's own (`far_field_fit`) on
        the attempt's working set and frames, so what ranks the attempt here is
        the same object that will later be committed beside it."""
        if "evidence" in att:
            return att["evidence"]
        o_c, o_i, o_u = att["wk"][0], att["wk"][1], att["wk"][2]
        nw, n_cl_w = att["nw"], att["n_cl"]
        ev = {"dis": None, "shared": 0, "beyond": None, "far_rows": 0}
        att["evidence"] = ev
        n_live = int(len(np.unique(o_i)))
        far = far_field_fit(o_c, o_i, o_u, nw, n_cl_w, f_far, n_live)
        if far["posed"] is None:
            return ev
        ev["shared"], ev["dis"] = relative_rotation_disagreement(
            att["rvec"], att["posed"], far["rvec"], far["posed"]
        )
        # Absorption: of the far layer's own priced rows, how many the
        # attempt's finite structure does not also price.  Measured at the
        # attempt's probe focal, which is the geometry it actually holds.
        rows = np.nonzero(far["posed"][o_i])[0]
        far_in = far["res"][rows] < 2.0
        priced = finite_priced_rows(
            att["rvec"],
            att["tvec"],
            att["pts"],
            att["posed"],
            f_probe,
            o_c,
            o_i,
            o_u,
            rows,
        )
        ev["far_rows"] = int(far_in.sum())
        ev["beyond"] = int((far_in & ~priced).sum())
        return ev

    def att_pose_frame(a):
        """An attempt's rotations and posed mask in the DATA image frame, so
        two attempts from different thinning levels can be compared."""
        rv, _tv, pd = _snap_full_frame(
            data, a["keep"], a["rvec"], a["tvec"], a["posed"], f_probe
        )
        return rv, pd

    def finalists(atts):
        """THE LADDER'S CANDIDATES: every distinct finalist, score-ranked.

        The ladder used to end in a verdict, and every verdict we tried was
        wrong somewhere -- the parallax class demoted the good attempt on
        20250712_195736354, the rotation conjunct promoted the bad one on
        20240618_001255975~2, and the bare score prefers whatever scan spread
        degenerate geometry produces.  A stage this cheap does not have to
        choose: it can hand the next rung several readings and the evidence
        each was judged on, and let corroboration do what a threshold cannot.

        So the ladder generates.  Every finalist commits, the score becomes an
        ADVISORY rank, and the three retired verdicts (the near-static class,
        the rotation-disagreement indictment and the absorption indictment)
        stay on each candidate as recorded evidence rather than as gates.

        The one thing still removed is a DUPLICATE: two finalists that pose
        overlapping frames and agree about the geometry there are one answer
        found twice (`relative_rotation_disagreement` within
        `POSE_DISAGREE_DEG`), and the better-scored copy stands for both.
        That is dedup, not judgment -- it collapses identical answers and never
        chooses between different ones."""
        ranked = sorted(atts, key=score, reverse=True)
        for a in ranked:
            ev = attempt_evidence(a)
            a["evidence_summary"] = ev
            evo_note(
                a.get("evo"),
                rotation_disagreement_deg=ev["dis"],
                rotation_shared_frames=ev["shared"],
                far_beyond=ev["beyond"],
                far_rows=ev["far_rows"],
                far_beyond_frac=(
                    None
                    if not ev["far_rows"] or ev["beyond"] is None
                    else ev["beyond"] / ev["far_rows"]
                ),
            )
            dis = "n/a" if ev["dis"] is None else f"{ev['dis']:.2f} deg"
            print(
                f"  ladder candidate: level {a['level']} kept {a['kept']} "
                f"spread {100 * a['spread']:.1f}pp, rotation disagreement {dis} "
                f"over {ev['shared']} shared frames, far-beyond {ev['beyond']}"
                + (", near-static seed" if a.get("near_static_seed") else "")
            )
        out, frames, collapsed = [], [], 0
        for a in ranked:
            rv_a, pd_a = att_pose_frame(a)
            dup = None
            margins = []
            for k, (rv_b, pd_b) in enumerate(frames):
                n_sh, deg = relative_rotation_disagreement(rv_a, pd_a, rv_b, pd_b)
                margins.append(
                    {
                        "vs_serial": out[k].get("evo"),
                        "shared_frames": int(n_sh),
                        "rot_disagreement_deg": deg,
                    }
                )
                if deg is not None and deg <= POSE_DISAGREE_DEG:
                    dup = k
                    break
            evo_note(a.get("evo"), ladder_margins=margins)
            if dup is not None:
                collapsed += 1
                out[dup]["collapsed"] = out[dup].get("collapsed", 0) + 1
                print(
                    f"    level {a['level']} collapses into level "
                    f"{out[dup]['level']} (same basin on shared frames)"
                )
                evo_reason(a.get("evo"), "distinctness_collapse")
                evo_note(a.get("evo"), collapsed_into_serial=out[dup].get("evo"))
                continue
            a["ladder_rank"] = len(out)
            evo_note(a.get("evo"), ladder_rank=len(out))
            out.append(a)
            frames.append((rv_a, pd_a))
        print(
            f"  ladder: {len(out)} distinct candidate"
            + ("" if len(out) == 1 else "s")
            + (f", {collapsed} collapsed as duplicates" if collapsed else "")
            + f" [{elapsed():.1f}s]"
        )
        return out

    atts = []
    level = 0  # native set first; then targets n0/3, n0/9, ...
    while True:
        if level == 0:
            keep = np.arange(n0)
            wk = (
                obs_c,
                obs_i,
                u,
                data["obs_f"],
                list(data["names"]),
                data["adm_rank"][obs_c],
            )
        else:
            target = n0 // 3**level
            if target < 20:
                break
            keep = np.asarray(covis_full.thin_to(target), dtype=np.int64)
            if len(keep) >= n0 or len(keep) < 20:
                break
            print(
                f"thinning working set to {len(keep)} images "
                f"(target {target}) [{elapsed():.1f}s]"
            )
            imap = np.full(n0, -1, np.int64)
            imap[keep] = np.arange(len(keep))
            m = imap[obs_i] >= 0
            wk = (
                obs_c[m],
                imap[obs_i[m]],
                u[m],
                data["obs_f"][m],
                [data["names"][j] for j in keep],
                data["adm_rank"][obs_c[m]],
            )
        # Parallax-poor fast path: level 0 runs ONLY the rotation core (its
        # covis chunks are both the most expensive stage and the one that
        # starves there); thinned levels never run it (no redundancy left).
        # The path needs actual rotation votes (a poverty-high capture with
        # none has a weak far field — dino_dog_toy's orbit background) and
        # falls back to the full native attempt when the core produces
        # nothing.
        rc_first = vote_poverty >= 0.6 and vote_rot_n >= 3 and n0 >= 60
        att = attempt(
            wk,
            len(keep),
            keep,
            rc_only=(level == 0 and rc_first),
            allow_rc=(level == 0),
        )
        if att is None and level == 0 and rc_first:
            att = attempt(wk, len(keep), keep, allow_rc=False)
        if att is not None:
            att["level"] = level
            # The coarse scan runs on an attempt with enough posed frames to
            # commit; one below that count is scored with a spread of zero.
            if "spread" not in att:
                att["spread"] = (
                    scan_spread(att) if att["kept"] >= COMMIT_MIN_KEPT else 0.0
                )
            # This level's outcome was RETURNED, whatever fallback slot it came
            # out of, so any drop reason a defer stamped on it is withdrawn.
            evo_clear(att.get("evo"))
            evo_note(
                att.get("evo"),
                level=level,
                kept=att["kept"],
                reach=att["reach"],
                reach_capture=att["reach_capture"],
                spread=att["spread"],
                f_peak=att.get("f_peak"),
                near_static_seed=bool(att.get("near_static_seed", False)),
            )
            print(
                f"attempt: kept {att['kept']}, reach {100 * att['reach']:.0f}%"
                + (
                    ""
                    if covis_full is covis_capture
                    else f" (capture-level {100 * att['reach_capture']:.0f}%)"
                )
                + f", scan spread {100 * att['spread']:.1f}pp [{elapsed():.1f}s]"
            )
            atts.append(att)
            if att["kept"] >= COMMIT_MIN_KEPT and att["reach"] >= 0.60:
                # Stop exploring: enough posed frames and reach.  Under the rung
                # this is the only reason the ladder stops early, and it stops
                # a GENERATOR rather than a search for one answer -- the
                # attempts already found still all commit.
                break
        level += 1
    if not atts:
        if not required:
            return None
        raise SystemExit("no seed group produced a reconstruction")
    cands = finalists(atts)

    def release_from(chosen):
        """The chosen attempt through the focal scan, the release and the
        coverage claim, as a committed hypothesis's record.

        Taken as a function of the attempt so the ladder's DISPLACED
        finalist can be released the same way: nothing an attempt loses a
        ranking by makes it unreleasable, and the set is the product."""
        obs_c, obs_i, u, _obs_f, names, rank_o = chosen["wk"]
        # The SOLVE's cluster space, which is the pass's own unless a group-local
        # re-admission supplied a denser one.  `n_cl` stays the PASS's: the
        # coverage claim below is stated in it, whatever the solve ran on.
        n_cl_w = chosen["n_cl"]
        n_img = chosen["nw"]
        keep_w = chosen["keep"]
        rvec, tvec, pts, posed = (
            chosen["rvec"],
            chosen["tvec"],
            chosen["pts"],
            chosen["posed"],
        )
        if chosen["level"] > 0:
            print(f"committed thinned working set ({n_img} images)")
        # The committed posed set is frozen from here on (the scan and the release
        # move focal and structure, never the posed set), so every adjustment
        # below scores its inliers over the same denominator.
        rank_c = cluster_rank(obs_c, rank_o, n_cl_w)
        rows = row_budget(posed, rank_c)

        # Focal scan on the widened geometry: every candidate focal starts from
        # the attempt's poses at the probe focal, and core's adjustment step at
        # several focals rescales the translations (depth scale ~ f),
        # retriangulates and adjusts at the fixed f, given every row
        # (`adjust_at_focals`).
        # Two phases: a capped-iteration pass ranks all candidates cheaply, and
        # heavier refits decide among the rungs of the refit band (neighbouring
        # candidates can rank within a point of each other — DinoLedge flips at
        # 52 vs 54 — and the light pass is not reliable at that margin).
        def scan_candidates(focals, nfev):
            return adjust_at_focals(
                focals, f_probe, obs_c, obs_i, u, rvec, tvec, n_cl_w, rows, nfev
            )

        # The coarse pass over the scan window (the lattice rungs nearest the
        # structure-free focal), in increasing focal, as (inlier fraction,
        # focal) per rung.  It is the scan `scan_spread` measures an attempt's
        # spread with: the same poses, working set, posed set, row
        # budget, focals and iteration cap.  So an attempt that has been
        # through `scan_spread` carries the fractions, and the scan runs here
        # only for an attempt that has not (one with too few posed images for
        # the commit bar).
        coarse = chosen.get("scan_inliers")
        if coarse is None:
            coarse = [c[0] for c in scan_candidates(f_grid, 25)]
        grid = list(zip(coarse, f_grid, strict=True))
        for c in grid:
            print(f"f={c[1]:6.1f}: inlier<2px {100 * c[0]:5.1f}% [{elapsed():.1f}s]")
        # A peak at an end of the window says the window is in the wrong
        # place, not that the structure has no optimum: extend it along the
        # lattice past that end, one rung at a time, until the peak is
        # interior, SCAN_EXTEND_MAX rungs have been added on that side, or the
        # scan band ends.  What stays at the top end after that is the upward
        # affine escape `edge_scan` exists for.
        lo_band, hi_band = scan_band()
        n_ext = {"lo": 0, "hi": 0}
        while True:
            at = int(np.argmax([c[0] for c in grid]))
            if at == len(grid) - 1 and n_ext["hi"] < SCAN_EXTEND_MAX:
                f_next = lattice_focal(lattice_index(grid[-1][1]) + 1)
                if f_next > hi_band:
                    break
                n_ext["hi"] += 1
                grid.append(scan_candidates([f_next], 25)[0][:2])
                c = grid[-1]
            elif at == 0 and n_ext["lo"] < SCAN_EXTEND_MAX:
                f_next = lattice_focal(lattice_index(grid[0][1]) - 1)
                if f_next < lo_band:
                    break
                n_ext["lo"] += 1
                grid.insert(0, scan_candidates([f_next], 25)[0][:2])
                c = grid[0]
            else:
                break
            print(
                f"f={c[1]:6.1f} (extension): inlier<2px {100 * c[0]:5.1f}% "
                f"[{elapsed():.1f}s]"
            )
        f_scan = [c[1] for c in grid]  # grid order, for the record
        inls_grid = [c[0] for c in grid]  # grid order, for the edge-scan check
        # The refits decide.  The REFIT BAND is every rung within SCAN_TIE of
        # the best coarse rung and within SCAN_BAND_RUNGS rungs of it (at most
        # five rungs); each is refit at the heavier budget -- neighbouring
        # rungs can rank within a point of each other and the light pass is
        # not reliable at that margin -- and the best refit wins.  The
        # structure-free focal breaks a tie only: among the refits within
        # REFIT_TIE (half a point, against SCAN_TIE's 5 points for the band) of
        # the best refit, the rung nearest it in log-focal wins.
        # The rungs are the lattice's, so the vote moves the winner only by
        # crossing the log-midpoint of two tied rungs.
        top = max(range(len(grid)), key=lambda i: (grid[i][0], -i))
        band = [
            c
            for i, c in enumerate(grid)
            if abs(i - top) <= SCAN_BAND_RUNGS and c[0] >= grid[top][0] - SCAN_TIE
        ]
        finals = scan_candidates([c[1] for c in band], 60)
        for c in finals:
            print(
                f"f={c[1]:6.1f} (refit): inlier<2px {100 * c[0]:5.1f}% [{elapsed():.1f}s]"
            )
        lead = max(c[0] for c in finals)
        tied = [c for c in finals if c[0] >= lead - REFIT_TIE]
        if f_indep is not None:
            best = min(tied, key=lambda t: (abs(np.log(t[1] / f_indep)), t[1]))
        else:
            best = max(tied, key=lambda t: (t[0], -t[1]))

        inl0, f, rvec, tvec, pts = best
        print(f"scan winner: f = {f:.1f} [{elapsed():.1f}s]; releasing f")
        # Iterated release, each round the passes' solves with no decision
        # between them, as the scan's readings are: a round's inlier fraction
        # is compared with the winner's and with the other rounds', so every
        # one of them is given the same rows and counted over all of them.
        # Stop when f stabilizes.
        # The kept state is the LATEST step whose inlier fraction is within
        # REFIT_TIE of the best seen (the scan winner's included): the winner is
        # a lattice rung, not an optimum in f, so a walk that ties it is the
        # better estimate of where the optimum lies, and a walk that loses to
        # it by more than the tie is not kept.
        inl, f_prev = inl0, f
        kept = (inl0, f, rvec, tvec, pts)
        inl_best = inl0
        # The state kept when the walk first left the scan's basin, the
        # standard error of the winner's inlier fraction, and whether a round
        # moved f by under 1%: what the rule after the loop reads for a walk
        # that leaves the basin.
        kept_in_basin = None
        inl_se = None
        settled = False
        for _ in range(3):
            out = adjust_point_subset(
                make_cam(f),
                obs_c,
                obs_i,
                u,
                rvec,
                tvec,
                pts,
                rows,
                opt_f=True,
                no_decisions=True,
                max_nfev=30,
            )
            f, (rvec, tvec, pts) = out["focal"], out["state"]
            inl = float(out["inlier_fraction"])
            inl_se = float(
                np.sqrt(
                    max(inl0 * (1.0 - inl0), 1e-9)
                    / max(int(out["inlier_denominator"]), 1)
                )
            )
            # The absolute floor is a plausibility bound -- FOV-derived under
            # an equidistant context, where the pinhole floor would reject the
            # capture's own true focal outright (kerry: f ~ 138 against a
            # 0.3 x 480 = 144 pinhole floor).  A walk that goes below it ends.
            if f < focal_floor():
                print(
                    f"release went below the focal floor (f = {f:.0f}); "
                    "keeping previous"
                )
                break
            # The release is expected to stay in the scan's basin, within one
            # lattice step of the winner in BOTH directions.  Upward is the
            # affine collapse: on narrow or shallow geometry f -> inf keeps
            # fitting better (a rising inlier fraction).  Downward the same
            # bas-relief freedom lets the release walk a long way below the
            # scan winner (20240918_074134864: winner 2878.9 at +3.3% released
            # to 2078.1 at -25%).  Such a walk contradicts the scan's fixed-f
            # ranking.  But the ranking can itself be off by a rung: two
            # neighbouring rungs that read within the refit tie are told apart
            # by the structure-free focal only, and a release from the wrong
            # one moves more than a step toward the optimum.  So a walk that
            # leaves the basin is followed, and its state is kept only under
            # the rule after the loop.
            if kept_in_basin is None and not (best[1] / 1.15 <= f <= 1.15 * best[1]):
                kept_in_basin = kept
                print(f"release left the scan basin (f = {f:.0f}); following it")
            print(f"  release round: f = {f:.1f}, inlier<2px {100 * inl:.1f}%")
            inl_best = max(inl_best, inl)
            if inl >= inl_best - REFIT_TIE:
                kept = (inl, f, rvec, tvec, pts)
            if abs(f - f_prev) < 0.01 * f_prev:
                settled = True
                break
            f_prev = f
        if kept_in_basin is not None:
            # A walk that left the basin is kept when it SETTLED (a round
            # moved f by under 1%; a collapse does not, its focal grows every
            # round) and its kept state counts more inliers than the winner,
            # over the same rows, by more than RELEASE_LEAVE_SIGMAS standard
            # errors of the winner's fraction.  Otherwise the state kept
            # before the walk left stands.
            gain = kept[0] - inl0
            if settled and gain > RELEASE_LEAVE_SIGMAS * inl_se:
                print(
                    f"release outside the scan basin KEPT: f = {kept[1]:.1f}, "
                    f"settled, inlier<2px {100 * gain:+.1f} points on the winner "
                    f"({gain / inl_se:.1f} standard errors)"
                )
            else:
                print(
                    "release outside the scan basin refused ("
                    + ("settled" if settled else "did not settle")
                    + f", inlier<2px {100 * gain:+.1f} points on the winner, "
                    f"{gain / inl_se:+.1f} standard errors); "
                    "keeping the state before it left"
                )
                kept = kept_in_basin
        inl, f, rvec, tvec, pts = kept
        serial = chosen.get("evo")
        evo_stage(
            serial,
            "pre-spline",
            chosen["data"],
            keep_w,
            f,
            rvec,
            tvec,
            pts,
            posed,
            wk=chosen["wk"],
            scan_grid_f=[float(v) for v in f_scan],
            scan_grid_inliers=[float(v) for v in inls_grid],
            scan_winner_f=float(best[1]),
            released_inlier_2px=float(inl),
        )
        # THE LENS.  The focal is released; the radial shape is not, and this is
        # where the hypothesis gets a starting correction for it.  Refusals cost
        # the release nothing -- an all-zero spline is the base map bit for bit
        # -- so the structure below is what it was either way, and only the
        # camera record changes.
        lens = spline_release(obs_c, obs_i, u, rvec, tvec, pts, f, posed, rank_c)
        if lens is not None and lens["accepted"]:
            # The arm's own state ships with its lens.
            rvec, tvec, pts = lens["rvec"], lens["tvec"], lens["pts"]
            f = lens["f_chart"]
            inl = lens["inl"]
        elif lens is not None and "rvec" in lens.get("refused", {}):
            # The REFUSED arm, completed exactly as an accepted one would
            # have been: the full triangulation of its own geometry, so the
            # artifact beside the release is what acceptance would have
            # shipped and not a partial view of it.
            ref = lens["refused"]
            ref["release_pts"] = triangulate(
                obs_c,
                obs_i,
                u,
                ref["rvec"],
                ref["tvec"],
                posed,
                n_cl_w,
                ref["f_chart"],
                cam=bootstrap_module().make_cam_bspline(
                    ref["f_chart"],
                    ref["camera"]["params"]["coefficients"],
                    lens["d_max"],
                ),
            )
        # BOTH ARMS OF THE KEEP-BEST into the corpus: the survey has to score
        # the arm that shipped against the one that did not, and a refusal is a
        # verdict about which of two reconstructions is better -- exactly the
        # kind of verdict this study exists to check.
        if lens is not None and evo_on():
            ctl = lens.pop("control", None) or None
            if ctl is not None:
                evo_stage(
                    serial,
                    "spline-control",
                    chosen["data"],
                    keep_w,
                    ctl["f"],
                    ctl["rvec"],
                    ctl["tvec"],
                    ctl["pts"],
                    posed,
                    wk=chosen["wk"],
                    spline_arm="control",
                )
            ref = lens.get("refused") or {}
            if lens["accepted"]:
                evo_stage(
                    serial,
                    "spline-treatment",
                    chosen["data"],
                    keep_w,
                    lens["f_chart"],
                    rvec,
                    tvec,
                    pts,
                    posed,
                    wk=chosen["wk"],
                    lens=lens,
                    spline_arm="treatment",
                    spline_accepted=True,
                )
            elif "rvec" in ref:
                arm_lens = {
                    "f_chart": ref["f_chart"],
                    "coeffs": ref["camera"]["params"]["coefficients"],
                    "d_max": lens["d_max"],
                }
                evo_stage(
                    serial,
                    "spline-treatment",
                    chosen["data"],
                    keep_w,
                    ref["f_chart"],
                    ref["rvec"],
                    ref["tvec"],
                    ref.get("release_pts", ref["pts"]),
                    posed,
                    wk=chosen["wk"],
                    lens=arm_lens,
                    spline_arm="treatment",
                    spline_accepted=False,
                    refused_reason=ref["reason"],
                )
            scores = lens.pop("scores", None) or {
                k: v
                for k, v in ref.items()
                if k not in ("rvec", "tvec", "pts", "release_pts", "camera")
            }
            evo_note(
                serial,
                spline_accepted=bool(lens["accepted"]),
                spline_refused_reason=ref.get("reason"),
                spline_f_chart=lens["f_chart"],
                spline_f_eq=lens["f_eq"],
                spline_d_max=lens["d_max"],
                spline_coeffs=[float(c) for c in np.asarray(lens["coeffs"])],
                spline_scores={
                    k: v for k, v in _jsonable(scores).items() if k != "camera"
                },
            )
        # Checkpoint 4: this pass's released estimate.
        stage1_census(f"04-release-{_CENSUS['tag']}", chosen["data"], keep_w, posed)

        # Structure for the COVERAGE CLAIM (the hypothesis loop's, see
        # `specs/core/geometry/seed-hypothesis-loop.md`): every cluster the posed set sees in
        # two or more views, placed by the released geometry.  Not `pts`: that array
        # carries only the clusters the BA ROW BUDGET admitted (MAX_CL clusters,
        # OBS_PER_IMG per image), and the budget is a solver-cost control — the
        # observations it leaves out are read by the same posed images all the same,
        # so a claim built from it states a fraction of the area the hypothesis
        # actually explains.  One triangulation of the full cluster set, the same
        # call the focal scan already makes per candidate.
        #
        # The claim is stated in the PASS's cluster space whatever the solve ran
        # on, because that is the space the complement, the materiality test and
        # the next hypothesis's admission are all derived in.  Poses are poses, so
        # the same released geometry places both sets; the RELEASE artifact then
        # shows the structure the hypothesis actually solved, which under a
        # group-local re-admission is the denser one.
        g_c, g_i, g_u = (
            chosen["wk_global"][0],
            chosen["wk_global"][1],
            chosen["wk_global"][2],
        )
        # Triangulated through the LENS the poses were solved under.  An
        # accepted spline is a different map from the base one at the same
        # focal, and structure placed through the wrong map is culled by the
        # writer that reprojects it through the right one.  A refusal ships the
        # zero spline, which IS the base map, so `lens_cam` is None there and
        # nothing moves.
        lens_cam = (
            bootstrap_module().make_cam_bspline(
                lens["f_chart"], lens["coeffs"], lens["d_max"]
            )
            if lens is not None and lens["accepted"]
            else None
        )
        claim_pts = triangulate(g_c, g_i, g_u, rvec, tvec, posed, n_cl, f, cam=lens_cam)
        release_pts = (
            claim_pts
            if chosen["wk_global"] is chosen["wk"]
            else triangulate(
                obs_c, obs_i, u, rvec, tvec, posed, n_cl_w, f, cam=lens_cam
            )
        )

        # Confidence flag for the failure classes rigid pinhole SfM cannot fix
        # (diagnosed on the validation campaign): non-rigid / scene-changed
        # captures (swivel-chair: people and a dog in frame, props moved
        # mid-capture) and f-degenerate near-planar close-ups (dino-ledge)
        # both leave NO focal fitting well — the best scan/release inlier
        # fraction stays below the healthy band (broken: 17-54%, healthy: 62%+
        # across the campaign) while the poses bend smoothly (bas-relief warp),
        # so the per-image geometric and photometric checks all pass.  (A
        # structure-thickness planarity test does NOT work: orbit captures
        # produce thin relief shells of surface points, and the healthiest
        # datasets measure as "planar" as the broken ones.)
        #
        # The 0.60 cut is recalibrated for the native BA (the scipy-era band was
        # broken 17-54% / healthy 62%+ with a 0.58 cut): the native optimizer
        # squeezes more inliers out of a broken capture (kerry fisheye: 43% ->
        # 58.7%), compressing the separation — on the in-repo datasets the gap is
        # now 58.7% (broken) vs 61.8%+ (healthy).  Knife-edge; re-validate the
        # band on the full campaign datasets.
        flags = ["low_consensus"] if inl < 0.60 else []
        # Runtime guards from the casual-video fleet (no reference needed).  A
        # release that leaves the vote's error band is bas-relief
        # walking (ws2: vote +0.2% vs release -35% at 86% inliers), and a posed
        # set clustered in a sliver of the input sequence cannot observe focal
        # at all (scans rank meaninglessly below ~30% rig span).  Both bands are
        # first-pass; recalibrate on the full campaign.  The 1.35 band clears
        # seoul's known vote-low jitter (release/1.1-vote hits 1.30 there).
        # The guard compares the released focal with the structure-free vote in
        # the SOLVE'S OWN parameterization (`f_indep`): the pinhole vote for a
        # pinhole solve, the equidistant verdict for an equidistant one.  Reading
        # the pinhole vote against an equidistant release would be a units error
        # rather than a guard — the two maps agree only near the axis.
        if f_indep is not None and abs(np.log(f / f_indep)) > np.log(1.35):
            flags.append("vote_divergence")
            print(
                f"VOTE DIVERGENCE: release f = {f:.1f} left the vote "
                f"band ({f_indep:.1f} +/- 35%); structure is bas-relief "
                f"suspect"
            )
        final_reach = capture_reach_of(keep_w[np.nonzero(posed)[0]])
        if final_reach < 0.30:
            flags.append("narrow_reach")
            print(
                f"NARROW REACH: posed set is covisibility-connected to only "
                f"{100 * final_reach:.0f}% of the input images (<30%); focal is "
                f"not observable on a sliver"
            )
        if chosen.get("near_static_seed", False):
            # The ladder had nothing the near-static gate passed, so the capture is
            # seeded from a window the gate rejected.  Nothing is discarded, but the
            # release says so and cannot qualify on it.
            flags.append("near_static_seed")
            print(
                f"NEAR-STATIC SEED: every viable window came from a seed the "
                f"parallax gate rejected (core parallax under "
                f"{NEAR_STATIC_DEG:.1f} deg); the geometry cannot observe depth "
                f"and the released focal is not evidence"
            )
        # A scan that rises MONOTONICALLY to the top edge of the grid is the
        # upward affine escape, whatever its spread: the inlier fraction
        # keeps improving as f grows without bound, so no interior optimum exists
        # and the structure has no downward opinion on focal at all (DnDTabletop:
        # 72->83% rising into the edge; the release then tried f=4800).  Spread
        # cannot see this (it measures variation, not peakedness).  Flag it: the
        # released f is a guard artifact, and the structure-free vote is the
        # reliable estimate.  Read on the EXTENDED grid: a window that merely
        # sat too low (SeoulBull's vote, 16% under its focal) has been extended
        # past its peak by now, so only a rise that outlasts SCAN_EXTEND_MAX
        # more rungs, or reaches the scan band's end, is flagged.
        if int(np.argmax(inls_grid)) == len(inls_grid) - 1 and np.all(
            np.diff(inls_grid) >= -EDGE_SCAN_DROP
        ):
            flags.append("edge_scan")
            print(
                f"EDGE SCAN: the fixed-f scan rises monotonically into the top of "
                f"the grid ({100 * inls_grid[0]:.1f}% -> {100 * inls_grid[-1]:.1f}%) "
                f"— no interior optimum; the structure does not bound focal from "
                f"above; do not trust the structure estimate"
            )
        if flags:
            print(
                f"LOW CONFIDENCE: best inlier fraction {100 * inl:.1f}% — "
                f"no focal fits this capture well (non-rigid scene or "
                f"f-degenerate structure); do not trust the structure estimate"
            )
            # When the structure pipeline disqualifies itself, its focal is a
            # lottery over run-to-run noise (marginal captures flip basins on a
            # 2% probe shift).  The structure-free vote never touched structure,
            # so it is the more reliable focal on exactly these captures — report
            # it as the estimate and keep the structure value alongside.  Under a
            # fisheye context that vote is the EQUIDISTANT verdict, not the
            # pinhole one: only the former parameterizes the map the geometry was
            # solved in.
            if f_indep is not None:
                print(f"falling back to the structure-free vote: f = {f_indep:.1f}")

        f_report = f_indep if (flags and f_indep is not None) else f
        print(
            f"\nfast pinhole estimate: f = {f_report:.1f} px on "
            f"{int(posed.sum())}/{n_img} images, inlier<2px {100 * inl:.1f}% "
            f"[{elapsed():.1f}s]"
        )
        return {
            "names": names,
            "posed": posed,
            "rvec": rvec,
            "tvec": tvec,
            "f": float(f),
            "f_report": float(f_report),
            "f_vote": None if f_vote is None else float(f_vote),
            # The structure-free focal COMMENSURABLE with the solve (the pinhole
            # vote, or the equidistant verdict under a fisheye context) — what the
            # finalization arbitrates the released focal against.
            "f_indep": None if f_indep is None else float(f_indep),
            # That same measurement bias-corrected, plus its own precision band —
            # what the finalization tests a structure candidate against.
            "f_center": None if f_center is None else float(f_center),
            "f_band": None if f_band is None else float(f_band),
            "f_released": float(f),
            "inl": float(inl),
            "flags": flags,
            "n_img": n_img,
            # The working image frame the poses are stated in (``keep`` maps working
            # image index -> data image index), for the full-frame lift the
            # hypothesis artifact and the distinctness test both take.
            "keep": keep_w,
            # The released geometry's FULL triangulation, by PASS cluster id — the
            # coverage claim's retained structure.
            "claim_pts": claim_pts,
            # The same geometry's structure in the SOLVE's own cluster space, with
            # the selection it belongs to — what the release artifact is written
            # from.  Both are the pass's own unless a group-local re-admission
            # supplied a denser working set, in which case the artifact shows what
            # the hypothesis actually solved while the claim stays comparable
            # across the loop.
            "release_pts": release_pts,
            "release_data": chosen["data"],
            # What that re-admission selected, for the rung manifest; None when
            # the solve ran on the pass's own admission.
            "local_admission": chosen["data"].get("local_admission"),
            # The commit-bar measurements of the attempt this pass committed,
            # for the qualification gates.  Reach is the CAPTURE-level one:
            # every hypothesis's reach is measured on the full admission's
            # covisibility graph, so the gates compare like with like.
            "kept": chosen["kept"],
            "reach": float(chosen["reach_capture"]),
            "reach_pass": float(chosen["reach"]),
            "spread": float(chosen["spread"]),
            # The lens: ``(coefficients, domain end, chart focal, equivalent
            # focal, report)``, all-zero coefficients on a refusal and None
            # where there was no domain to promote onto.
            "lens": lens,
            # PROVENANCE: the seed group this hypothesis's geometry grew from,
            # in the data image frame.  None when the seed was the rotation
            # core rather than a covisibility group.
            "seed_frames": chosen.get("seed_frames"),
            # The evolution record this release belongs to.
            "evo": chosen.get("evo"),
        }

    # Every candidate through the release, rank order.  The rank is advisory:
    # it orders the list a reader sees and nothing else.
    out = []
    for a in cands:
        if a is not cands[0]:
            print(
                f"\nladder candidate {a.get('ladder_rank')}: releasing "
                f"(level {a['level']}, kept {a['kept']}, "
                f"spread {100 * a['spread']:.1f}pp) [{elapsed():.1f}s]"
            )
        r = release_from(a)
        r["ladder_rank"] = a.get("ladder_rank", 0)
        r["collapsed"] = a.get("collapsed", 0)
        ev = a.get("evidence_summary") or {}
        r["rotation_disagreement_deg"] = ev.get("dis")
        r["far_beyond_at_ladder"] = ev.get("beyond")
        out.append(r)
    return out


if __name__ == "__main__":
    main()
