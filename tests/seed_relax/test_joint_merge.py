# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""The joint adjustment's second solve starts at the state the first ended in.

`scripts/seed_cover.py` (`joint_merge`, `joint_tracks`),
specs/core/geometry/seed-hypothesis-loop.md § "The pool".
"""

import types

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

import seed_cover
import sfmtool.fileio
import sfmtool.reconstruction
from sfmtool.geometry import CameraIntrinsics

WIDTH, HEIGHT = 640, 480
N_IMAGES = 12
N_POINTS = 90
#: The images of each member, by member index; the root is -1.
IMAGES = {-1: range(0, 6), 0: range(3, 10), 1: range(8, 12)}
NAMES = [f"{k:02d}.jpg" for k in range(N_IMAGES)]


def camera():
    return CameraIntrinsics.from_dict(
        {
            "model": "SIMPLE_PINHOLE",
            "width": WIDTH,
            "height": HEIGHT,
            "parameters": {
                "focal_length": 500.0,
                "principal_point_x": WIDTH / 2,
                "principal_point_y": HEIGHT / 2,
            },
        }
    )


def project(C, R, X):
    x = np.einsum("nij,nj->ni", R, X - C)
    return np.asarray(camera().ray_to_pixel_batch(np.ascontiguousarray(x)))


def release(images, points, uv, positions):
    """A release dict: every one of `points` seen in every one of `images`,
    its feature index the point's own number."""
    images, points = np.array(images), np.array(points)
    n, m = len(points), len(images)
    return {
        "image_names": [NAMES[k] for k in images],
        "image_indexes": np.tile(np.arange(m), n),
        "feature_indexes": np.repeat(points, m),
        "point_indexes": np.repeat(np.arange(n), m),
        "observation_counts": np.full(n, m),
        "keypoints_xy": uv[images[:, None], points].transpose(1, 0, 2).reshape(-1, 2),
        "positions_xyzw": np.column_stack([positions[points], np.ones(n)]),
        "colors_rgb": np.zeros((n, 3), np.uint8),
    }


def run_joint_merge(monkeypatch, files, C, R, adjust):
    """`joint_merge` over in-memory releases, with `adjust` in the place of
    the adjustment.  Returns its record."""
    owner = np.full(N_IMAGES, -1)
    owner[6:10], owner[10:] = 0, 1
    monkeypatch.setattr(sfmtool.fileio, "read_sfmr", lambda p: files[int(p)])
    monkeypatch.setattr(
        sfmtool.reconstruction,
        "SfmrReconstruction",
        types.SimpleNamespace(load=lambda p: types.SimpleNamespace(cameras=[camera()])),
    )
    monkeypatch.setattr(seed_cover, "adjust", adjust)
    monkeypatch.setattr(seed_cover, "_write", lambda *a: None)
    still = {"Q": np.eye(3), "s": 1.0, "t": np.zeros(3)}
    return seed_cover.joint_merge(
        -1, {0: 0, 1: 1}, [(0, still), (1, still)], NAMES, C, R, owner, None, {}
    )


@pytest.mark.parametrize("seed", range(4))
def test_the_second_solve_starts_from_the_first_ones_points(monkeypatch, seed):
    """A member merged 0.8 degrees off is moved into place by the first solve,
    and another whose keypoints are random is refused.  The second solve's
    start then fits as the first solve's end does.

    The first solve moves the member into place for these seeds.  For about one
    seed in seven it leaves the member where it was, and then the second start
    is off as well, so a seed is not to be exchanged without a look at that."""
    rng = np.random.default_rng(seed)
    C = np.column_stack(
        [np.linspace(-2, 2, N_IMAGES), rng.normal(0, 0.1, (N_IMAGES, 2))]
    )
    R = Rotation.from_rotvec(rng.normal(0, 0.03, (N_IMAGES, 3))).as_matrix()
    X = rng.uniform([-3, -2, -9], [3, 2, -5], (N_POINTS, 3))
    uv = np.stack(
        [
            project(np.tile(c, (N_POINTS, 1)), np.tile(r, (N_POINTS, 1, 1)), X)
            for c, r in zip(C, R)
        ]
    )
    uv += rng.normal(0, 0.2, uv.shape)
    uv[10:] = rng.uniform(0, [WIDTH, HEIGHT], (2, N_POINTS, 2))
    # The second member's frame, turned about the middle of its images.
    Q = Rotation.from_rotvec(np.radians(0.8) * np.array([0, 1.0, 0])).as_matrix()
    pivot = C[6]
    X_off = (X - pivot) @ Q.T + pivot
    C0, R0 = C.copy(), R.copy()
    C0[6:10] = (C[6:10] - pivot) @ Q.T + pivot
    R0[6:10] = R[6:10] @ Q.T
    files = {
        -1: release(IMAGES[-1], range(0, 40), uv, X),
        0: release(IMAGES[0], range(20, 75), uv, X_off),
        1: release(IMAGES[1], range(60, N_POINTS), uv, X),
    }
    starts, ends = [], []
    solve = seed_cover.adjust

    def adjust(cam, pts, obs, C, R, opt_f=False):
        k, p = obs["image"], obs["point"]
        starts.append(np.linalg.norm(project(C[k], R[k], pts[p]) - obs["uv"], axis=1))
        ends.append(solve(cam, pts, obs, C, R, opt_f))
        return ends[-1]

    record = run_joint_merge(monkeypatch, files, C0, R0, adjust)
    assert record["dropped"] == [1]
    first, second = starts
    # The first solve had something to move: the start is off by many pixels.
    assert np.percentile(first, 90) > 5.0
    # About 0.4 px with the points carried, 4.8 px from their merged positions.
    assert np.percentile(second, 90) < 1.0


def test_a_track_that_comes_apart_starts_at_the_joined_point(monkeypatch):
    """The refused member joins a point of the root and one of the kept
    member; without it they are two points, and both start where the first
    solve put the joined one.  A point the solve left unplaced stays so."""
    C, R = np.zeros((N_IMAGES, 3)), np.tile(np.eye(3), (N_IMAGES, 1, 1))
    uv = np.zeros((N_IMAGES, 6, 2))
    X = np.arange(18.0).reshape(6, 3)
    files = {
        -1: release([0, 1, 2], [0, 1], uv, X),
        0: release([5, 6, 7, 8, 9], [2, 3], uv, X),
        1: release([1, 2, 8, 9, 10, 11], [0, 5], uv, X),
    }
    # The refused member's first point is the root's in images 1 and 2 and
    # the kept member's in images 8 and 9.
    d = files[1]
    d["feature_indexes"][2:4] = 2
    given = []

    def adjust(cam, pts, obs, C, R, opt_f=False):
        given.append(pts.copy())
        moved = pts + 100.0
        if len(given) == 1:
            unplaced = obs["point"][(obs["image"] == 5) & (obs["feature"] == 3)]
            moved[unplaced] = np.nan
        # Images 10 and 11 have no inlier, so the member that brought them
        # is refused.
        res = np.where(obs["image"] >= 10, 50.0, 0.1)
        return C, R, moved, res, cam, 1.0

    record = run_joint_merge(monkeypatch, files, C + np.eye(N_IMAGES, 3), R, adjust)
    assert record["dropped"] == [1]
    # First: the joined point, the root's other, the kept member's other and
    # the refused member's other.
    np.testing.assert_array_equal(given[0], X[[0, 1, 3, 5]])
    np.testing.assert_array_equal(
        given[1], [X[0] + 100, X[1] + 100, X[0] + 100, [np.nan] * 3]
    )
