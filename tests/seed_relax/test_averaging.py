# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""Camera centres from pairwise baselines."""

import numpy as np

from seed_relax.averaging import centres_by_averaging, direction_reading
from seed_relax.relaxation import stage_centres

TRUE_CENTRES = np.array(
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.1, -0.2],
        [2.1, 0.0, 0.3],
        [3.0, -0.4, 0.1],
        [3.8, 0.5, -0.5],
        [4.9, 0.2, 0.6],
        [5.7, -0.3, 0.0],
        [6.6, 0.1, 0.4],
    ]
)
#: The token disagreement every measured graph carries, so the recovery below
#: is read at a perturbation a real reading is always past and the error it
#: produces is proportional to it.
JITTER = 1e-6
#: Six frames on one straight line, evenly spaced. Every baseline of it carries
#: the same direction, which is what a camera walking a line produces.
COLINEAR = np.stack([np.array([0.4 * f, 0.0, 0.0]) for f in range(6)])


def _all_pairs(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def _edges(centres, pairs, jitter=JITTER):
    dirs, weights = {}, {}
    for k, (i, j) in enumerate(pairs):
        b = centres[j] - centres[i]
        d = b / np.linalg.norm(b)
        off = np.array([np.sin(k * 1.7), np.cos(k * 2.3), np.sin(k * 0.9)])
        off = off - (off @ d) * d
        d = d + jitter * off / np.linalg.norm(off)
        dirs[(i, j)] = d / np.linalg.norm(d)
        weights[(i, j)] = 10.0
    return dirs, weights


def _shape(centres):
    """The constellation modulo scale and shift: unit pairwise vectors."""
    n = len(centres)
    v = np.stack([centres[j] - centres[i] for i in range(n) for j in range(i + 1, n)])
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def test_recovers_the_constellation_up_to_scale_and_shift():
    frames = list(range(len(TRUE_CENTRES)))
    dirs, weights = _edges(TRUE_CENTRES, _all_pairs(len(TRUE_CENTRES)))
    cen, lam, res, _read = centres_by_averaging(frames, dirs, weights)
    assert cen is not None
    assert float(np.abs(_shape(cen) - _shape(TRUE_CENTRES)).max()) < 10 * JITTER
    # Every edge points forward along its own measured direction.
    assert min(lam.values()) > 0
    assert max(res.values()) < 1e-4


def test_one_contradicted_edge_does_not_carry_the_solve():
    frames = list(range(len(TRUE_CENTRES)))
    dirs, weights = _edges(TRUE_CENTRES, _all_pairs(len(TRUE_CENTRES)))
    # An edge whose direction the rest of the graph contradicts: reversed and
    # tilted, at the same weight as every other edge.
    bad = (2, 5)
    d = -dirs[bad] + np.array([0.0, 0.9, 0.0])
    dirs[bad] = d / np.linalg.norm(d)
    cen, _lam, res, _read = centres_by_averaging(frames, dirs, weights)
    assert cen is not None
    assert float(np.abs(_shape(cen) - _shape(TRUE_CENTRES)).max()) < 5e-2
    # The contradicted edge is the one the graph disagrees with most.
    assert max(res, key=res.get) == bad


def test_two_calls_agree_to_the_bit():
    frames = list(range(len(TRUE_CENTRES)))
    dirs, weights = _edges(TRUE_CENTRES, _all_pairs(len(TRUE_CENTRES)))
    a, _l, _r, _rd = centres_by_averaging(frames, dirs, weights)
    b, _l2, _r2, _rd2 = centres_by_averaging(frames, dirs, weights)
    assert a.tobytes() == b.tobytes()


def test_directions_that_agree_exactly_are_read_exactly():
    # The true centres are what the objective sends to zero, so a graph with no
    # disagreement in it is read off the form's null space rather than solved
    # for against the form.
    frames = list(range(len(TRUE_CENTRES)))
    dirs, weights = _edges(TRUE_CENTRES, _all_pairs(len(TRUE_CENTRES)), jitter=0.0)
    cen, _lam, _res, read = centres_by_averaging(frames, dirs, weights)
    assert float(np.abs(_shape(cen) - _shape(TRUE_CENTRES)).max()) < 1e-9
    # One null direction, which is the constellation itself.
    assert read["n_null"] == 1
    assert read["n_free"] == 0


def _lengths(centres, pairs):
    """The true relative baseline lengths, on one arbitrary common scale."""
    ell = {k: float(np.linalg.norm(centres[k[1]] - centres[k[0]])) for k in pairs}
    med = float(np.median(list(ell.values())))
    return {k: v / med for k, v in ell.items()}


def _spacing(cen):
    """Consecutive gaps, over their own largest."""
    gap = np.linalg.norm(cen[1:] - cen[:-1], axis=1)
    return gap / gap.max()


def test_a_colinear_graph_does_not_state_its_own_spacing():
    frames = list(range(len(COLINEAR)))
    pairs = _all_pairs(len(COLINEAR))
    dirs, weights = _edges(COLINEAR, pairs, jitter=0.0)
    cen, lam, res, read = centres_by_averaging(frames, dirs, weights)
    # One null direction per free spacing: six frames on a line have five gaps,
    # one of which the scale gauge fixes, so four are free on top of the
    # constellation's own direction.
    assert read["n_free"] == len(COLINEAR) - 2
    assert read["n_lengths"] == 0
    # So no centre is stated, and every frame is loose.
    assert cen is None and lam is None and res is None
    assert read["loose_frames"] == frames


def test_the_pairs_own_lengths_resolve_the_colinear_spacing():
    frames = list(range(len(COLINEAR)))
    pairs = _all_pairs(len(COLINEAR))
    dirs, weights = _edges(COLINEAR, pairs, jitter=0.0)
    ell = _lengths(COLINEAR, pairs)
    cen, _lam, _res, read = centres_by_averaging(frames, dirs, weights, ell, weights)
    assert read["n_free"] == 0
    assert read["n_lengths"] == len(pairs)
    assert np.allclose(_spacing(cen), 1.0, atol=1e-6)


def test_a_frame_on_one_lengthless_edge_is_loose():
    # Frame 8 hangs off frame 0 by a single edge and states no length for it,
    # so nothing says how far along that edge it sits.
    cen8 = np.vstack([TRUE_CENTRES, TRUE_CENTRES[0] + np.array([0.0, 2.0, 0.0])])
    pairs = _all_pairs(len(TRUE_CENTRES)) + [(0, 8)]
    dirs, weights = _edges(cen8, pairs, jitter=0.0)
    ell = _lengths(cen8, pairs)
    ell.pop((0, 8))
    length_w = {k: weights[k] for k in ell}
    cen, lam, res, read = centres_by_averaging(
        list(range(9)), dirs, weights, ell, length_w
    )
    assert read["loose_frames"] == [8]
    assert np.isnan(cen[8]).all()
    assert [k for k, v in lam.items() if np.isnan(v)] == [(0, 8)]
    assert [k for k, v in res.items() if np.isnan(v)] == [(0, 8)]
    # The eight frames the graph does determine are where they belong.
    assert float(np.abs(_shape(cen[:8]) - _shape(TRUE_CENTRES)).max()) < 1e-9


def _stage_centres(centres, pairs, first_frame):
    """`stage_centres` over exact directions with no depths, the frames
    numbered from ``first_frame``.  The direction of edge ``(0, 1)`` is
    reversed, which the centres place backwards."""
    dirs, quality = _edges(centres, pairs, jitter=0.0)
    dirs[(0, 1)] = -dirs[(0, 1)]
    named = {(i + first_frame, j + first_frame): d for (i, j), d in dirs.items()}
    weight = {(i + first_frame, j + first_frame): w for (i, j), w in quality.items()}
    per_frame = {f + first_frame: None for f in range(len(centres))}
    return stage_centres(None, per_frame, named, weight, None)


def test_a_loose_frame_is_left_out_of_the_placed_centres():
    # Frame 8 of the constellation hangs off frame 0 by one edge.  The frames
    # are numbered from 10, so a position in the graph is no frame id.
    cen8 = np.vstack([TRUE_CENTRES, TRUE_CENTRES[0] + np.array([0.0, 2.0, 0.0])])
    pairs = _all_pairs(len(TRUE_CENTRES))
    placed, census = _stage_centres(cen8, pairs + [(0, 8)], 10)
    assert sorted(placed) == list(range(10, 18))
    assert np.isfinite(np.stack(list(placed.values()))).all()
    assert census["loose_frames"] == census["dir_loose_frames"] == [18]
    # The readings per edge are those of the edges between placed frames.
    assert census["n_edges"] == len(pairs) + 1
    assert census["n_edges_solved"] == len(pairs)
    assert census["n_neg_lambda"] == 1
    alone = _stage_centres(TRUE_CENTRES, pairs, 10)[1]
    for k in ("neg_lambda_frac", "edge_res_med", "lam_med"):
        assert census[k] == alone[k]


def test_a_graph_with_no_solution_places_no_frame():
    placed, census = _stage_centres(COLINEAR, _all_pairs(len(COLINEAR)), 10)
    assert placed == {}
    assert census["reason"] == "spacing undetermined and no length stated"
    assert census["loose_frames"] == list(range(10, 16))


def test_the_directions_own_reading_is_recorded_before_the_lengths():
    frames = list(range(len(COLINEAR)))
    pairs = _all_pairs(len(COLINEAR))
    dirs, weights = _edges(COLINEAR, pairs, jitter=0.0)
    ell = _lengths(COLINEAR, pairs)
    # What the lengths closed is only visible against what the directions left.
    alone = direction_reading(frames, dirs, weights)
    _c, _l, _r, with_len = centres_by_averaging(frames, dirs, weights, ell, weights)
    assert alone["n_free"] == len(COLINEAR) - 2
    assert with_len["n_free"] == 0
    assert alone["lam2_rel"] < with_len["lam2_rel"]


def test_one_frame_off_the_line_leaves_the_rest_nearly_degenerate():
    # A single frame lifted off the line makes the form non-singular, but the
    # spacing of the five that stayed on it is still carried by almost nothing:
    # the form's second eigenvalue is orders below a general graph's.
    # Read at the token disagreement, not at exactly none: the reweighting
    # divides each residual by the median residual, so a graph that agrees to
    # round-off reweights on round-off and the eigenvalue it leaves is the
    # arithmetic's rather than the geometry's.
    off = COLINEAR.copy()
    off[3] = off[3] + np.array([0.0, 0.02, 0.0])
    frames = list(range(len(off)))
    pairs = _all_pairs(len(off))
    dirs, weights = _edges(off, pairs)
    _cen, _lam, _res, read = centres_by_averaging(frames, dirs, weights)
    general = centres_by_averaging(
        list(range(len(TRUE_CENTRES))),
        *_edges(TRUE_CENTRES, _all_pairs(len(TRUE_CENTRES))),
    )[3]
    assert read["lam2_rel"] < 0.01 * general["lam2_rel"]
    # The lengths the pairs carry put it back where the general graph sits.
    ell = _lengths(off, pairs)
    cen, _l, _r, with_len = centres_by_averaging(frames, dirs, weights, ell, weights)
    assert with_len["lam2_rel"] > read["lam2_rel"]
    assert float(np.abs(_shape(cen) - _shape(off)).max()) < 10 * JITTER
