# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""The last adjustment of a relaxed member, in passes under a held lens."""

import numpy as np
import pytest

from seed_relax import fill, final_adjust, quat, release, structure

F = 500.0
WIDTH, HEIGHT = 640, 480
N_FRAMES = 8
N_POINTS = 120
#: The member's angular bound, a 3 px bar over the focal.
TOL = 3.0 / F


def _truth():
    """``(rotations, centres, points)`` of cameras on an arc round a volume."""
    rng = np.random.default_rng(7)
    angle = np.linspace(-0.35, 0.35, N_FRAMES)
    centres = np.stack(
        [12 * np.sin(angle), 0.6 * np.cos(3 * angle), 12 * np.cos(angle)]
    )
    rot = np.stack(
        [
            [[np.cos(a), 0.0, -np.sin(a)], [0.0, 1.0, 0.0], [np.sin(a), 0.0, np.cos(a)]]
            for a in angle
        ]
    )
    points = rng.uniform([-3.5, -2.5, -3.0], [3.5, 2.5, 3.0], (N_POINTS, 3))
    return rot, centres.T, points


def _scene(mismatches, bearings, seen_once=0):
    """``(member, state, mismatched rows)``: poses off by about a degree and
    points placed at them, under half a pixel of noise.

    ``mismatches`` is the share of the observations moved to a pixel drawn over
    the frame, and ``bearings`` the share of the points that go in as bearings,
    though the rays of every point measure a depth.  ``seen_once`` points more
    are seen by one frame each, and go in as the bearing of that one ray."""
    import seed_candidate_eval as EV
    from sfmtool.geometry import CameraIntrinsics

    cam = CameraIntrinsics.from_dict(
        {
            "model": "SIMPLE_PINHOLE",
            "width": WIDTH,
            "height": HEIGHT,
            "parameters": {
                "focal_length": F,
                "principal_point_x": WIDTH / 2.0,
                "principal_point_y": HEIGHT / 2.0,
            },
        }
    )
    rng = np.random.default_rng(11)
    rot, cen, points = _truth()
    img = np.repeat(np.arange(N_FRAMES), N_POINTS)
    pt = np.tile(np.arange(N_POINTS), N_FRAMES)
    local = np.einsum("nij,nj->ni", rot[img], points[pt] - cen[img])
    uv = np.asarray(cam.ray_to_pixel_batch(np.ascontiguousarray(local)), float)
    uv = uv + rng.normal(0.0, 0.5, uv.shape)
    bad = rng.random(len(uv)) < mismatches
    uv[bad] = rng.uniform([0.0, 0.0], [WIDTH, HEIGHT], (int(bad.sum()), 2))
    single = N_POINTS + np.arange(seen_once)
    img = np.concatenate([img, single % N_FRAMES])
    pt = np.concatenate([pt, single])
    uv = np.concatenate([uv, rng.uniform([0.0, 0.0], [WIDTH, HEIGHT], (seen_once, 2))])
    n_points = N_POINTS + seen_once
    member = EV.Member(
        0,
        "rotation_only",
        [f"cam/{f:03d}.jpg" for f in range(N_FRAMES)],
        cam,
        F,
        np.zeros((N_FRAMES, 3)),
        np.zeros((N_FRAMES, 3)),
        np.ones(N_FRAMES, bool),
        np.tile(np.array([0.0, 0.0, -1.0]), (n_points, 1)),
        (pt, img, uv, img * 1000 + pt),
    )
    turn = quat.rots_from_wxyz(
        np.concatenate(
            [np.ones((N_FRAMES, 1)), rng.normal(0.0, 0.01, (N_FRAMES, 3))], axis=1
        )
    )
    start = np.einsum("nij,njk->nik", turn, rot)
    centres = cen + rng.normal(0.0, 0.15, cen.shape)
    bearing = points - cen.mean(axis=0)
    bearing /= np.linalg.norm(bearing, axis=1, keepdims=True)
    at_inf = rng.random(N_POINTS) < bearings
    rays = structure.world_rays(cam, start, uv, img)[len(uv) - seen_once :]
    state = {
        "frames": np.arange(N_FRAMES),
        "clusters": np.arange(n_points),
        "quats": np.stack([quat.quat_from_rot(r) for r in start]),
        "trans": -np.einsum("nij,nj->ni", start, centres),
        "points": np.concatenate([np.where(at_inf[:, None], bearing, points), rays]),
        "at_inf": np.concatenate([at_inf, np.ones(seen_once, bool)]),
    }
    return member, state, bad


def _pose_error(state):
    """``(degrees, share)``: the median turn and the median centre distance
    from the truth over the path's length, after the best similarity."""
    from sfmtool.analysis import estimate_alignment

    rot, cen, _points = _truth()
    got, centres = structure.centres_of(state)
    u, _s, vt = np.linalg.svd(np.einsum("nji,njk->ik", got, rot))
    turn = [quat.rot_angle_deg(rot[k] @ (got[k] @ u @ vt).T) for k in range(N_FRAMES)]
    fit = estimate_alignment(np.ascontiguousarray(centres), np.ascontiguousarray(cen))
    at = np.asarray(fit.apply_to_points(np.ascontiguousarray(centres)))
    gap = np.linalg.norm(at - cen, axis=1) / np.linalg.norm(cen[-1] - cen[0])
    return float(np.median(turn)), float(np.median(gap))


@pytest.mark.parametrize("mismatches, bearings", [(0.125, 0.0), (0.05, 0.8)])
def test_the_passes_recover_the_poses_one_plain_solve_pulls_off(mismatches, bearings):
    # The second scene needs both halves of the stage: the passes alone keep
    # most of the points as bearings they are not, and a plain solve in which
    # the points cross still follows the mismatches.
    m, state, _bad = _scene(mismatches, bearings)
    plain, rec = fill.adjust_held(m, m.camera, state)
    turn, gap = _pose_error(plain)
    assert turn > 3.0 and gap > 0.05
    assert rec["reproj_med_px"] > 5.0

    out, census = final_adjust.adjust_in_passes(m, m.camera, state, TOL)
    turn, gap = _pose_error(out)
    assert turn < 0.3 and gap < 0.005
    assert census["end"] == "settled"
    assert out["frames"].tolist() == list(range(N_FRAMES))
    # Every point was given in finite or crosses to a position.
    assert not out["at_inf"].any()
    assert census["reproj_med_px"] < 1.0


def test_what_the_passes_set_aside_stays_in_the_member():
    m, state, bad = _scene(0.125, 0.0)
    out, census = final_adjust.adjust_in_passes(m, m.camera, state, TOL)
    # Most mismatches are set aside, and their rows still belong to the state.
    assert census["n_obs_set_aside"] > 0.8 * bad.sum()
    assert census["n_points_set_aside"] > 0
    rows, slot_i, slot_c = structure.state_rows(m, out)
    assert len(rows) == N_FRAMES * N_POINTS - census["n_pruned_obs"]
    assert len(out["clusters"]) == N_POINTS

    # A point set aside is at its own estimate from the poses it ships with.
    adjusted, rec = fill.adjust_held(m, m.camera, state, in_passes=True)
    aside = np.asarray(rec["passes"]["inclusion"].points) != 0
    assert aside.sum() == census["n_points_set_aside"]
    pts, inf, _census, _pruned = structure.estimate_points(
        m.camera,
        out["quats"],
        out["trans"],
        m.obs_uv,
        m.obs_i,
        m.obs_c,
        N_POINTS,
        TOL,
        prune_behind=True,
    )
    np.testing.assert_array_equal(out["points"][aside], pts[aside])
    np.testing.assert_array_equal(out["at_inf"][aside], inf[aside])
    # Every other point is the adjustment's own.
    np.testing.assert_array_equal(out["points"][~aside], adjusted["points"][~aside])
    np.testing.assert_array_equal(out["quats"], adjusted["quats"])


def test_points_seen_once_do_not_enter_the_noise_level():
    # Each is its own ray, so its residual is zero at any poses.  Read with the
    # others they outnumber them here, and the passes end degenerate.
    m, state, _bad = _scene(0.125, 0.0, seen_once=1200)
    out, census = final_adjust.adjust_in_passes(m, m.camera, state, TOL)
    assert census["n_obs"] == N_FRAMES * N_POINTS
    assert census["n_points"] == N_POINTS
    assert 0.3 < census["sigma_px"] < 0.7
    turn, gap = _pose_error(out)
    assert turn < 0.3 and gap < 0.005
    # They ship as the ray of their one pixel at the adjusted poses.
    rows, slot_i, _slot_c = structure.state_rows(m, out)
    rot, _cen = structure.centres_of(out)
    rays = structure.world_rays(m.camera, rot, m.obs_uv[rows], slot_i)
    once = m.obs_c[rows] >= N_POINTS
    assert out["at_inf"][N_POINTS:].all()
    np.testing.assert_allclose(out["points"][N_POINTS:], rays[once], atol=1e-12)


def test_an_adjustment_with_nothing_to_measure_keeps_the_state():
    # Every point behind every camera: no residual to read a noise level over.
    m, state, _bad = _scene(0.0, 1.0)
    state["points"] = -state["points"]
    out, census = final_adjust.adjust_in_passes(m, m.camera, state, TOL)
    assert out is state
    assert census == {"refused": "the adjustment ended degenerate"}


def test_an_adjustment_that_raises_keeps_the_state():
    m, state, _bad = _scene(0.0, 0.0)
    state["quats"] = state["quats"][:, :3]
    out, census = final_adjust.adjust_in_passes(m, m.camera, state, TOL)
    assert out is state
    assert census["refused"].startswith("ValueError: ")
    assert release._final_adjust_option(census) is None
