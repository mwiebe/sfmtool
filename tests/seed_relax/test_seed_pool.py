# Copyright The SfM Tool Authors
# SPDX-License-Identifier: Apache-2.0

"""The seed pool writes the merge of every group it grows.

`scripts/exp_fast_seed.py` (`pool_phase`, `pool_merge`) and
`scripts/seed_pool.py` (specs/core/geometry/seed-hypothesis-loop.md
§ "The pool").
"""

import types

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

import exp_fast_seed as FS
import sfmtool.fileio
import sfmtool.matching
import sfmtool.reconstruction

N_IMAGES = 12
#: The images each near candidate posed.  The first two are placed in one
#: geometry and the last two in another; the second and the third share three
#: images, so the two answers are compared and disagree.
POSED = [range(0, 5), range(2, 7), range(4, 10), range(6, 12)]
GEOMETRY = [0, 0, 1, 1]


@pytest.fixture
def pool(request, monkeypatch, tmp_path):
    """`(record, hypotheses)` of a pool phase over four near candidates.

    The solves, the files and the joint adjustment are stand-ins; the
    comparison, the groups and the committing are the script's own.  The
    parameter, when given, is the members of the group whose adjustment raises."""
    failing = getattr(request, "param", None)
    rng = np.random.default_rng(0)
    names = [f"{k:02d}.jpg" for k in range(N_IMAGES)]
    scenes = [
        (
            rng.normal(size=(N_IMAGES, 3)),
            Rotation.from_rotvec(rng.normal(size=(N_IMAGES, 3))).as_matrix(),
        )
        for _ in range(2)
    ]
    poses = {
        f"h{i:02d}.sfmr": ([names[k] for k in g], scenes[s][0][g], scenes[s][1][g])
        for i, (g, s) in enumerate(zip(map(list, POSED), GEOMETRY))
    }
    rung = types.SimpleNamespace(
        handle=None,
        stage=tmp_path,
        names=names,
        far_layers=[],
        relaxed_layers=[],
        hypotheses=[],
        local_admission=lambda g: {},
    )

    def near(rung, k, g, d, f0):
        rung.hypotheses.append(
            dict(idx=k, f=500.0, release_file=f"h{k:02d}.sfmr", posed_frames=list(g))
        )
        return k, None

    def commit(rung, idx, res, write, model):
        path = write(tmp_path / f"h{idx:02d}.sfmr")
        rung.hypotheses.append(
            dict(
                idx=idx,
                model=model,
                flags=res["flags"],
                release_file=path and path.name,
            )
        )

    def merge(root, members, accepted, names, C, R, owner, out, options, opt_f):
        if set(members) == failing:
            raise ValueError("no adjustment")
        return dict(kept=[i for i, _ in accepted], focal=500.0)

    covis = types.SimpleNamespace(
        counts=np.zeros((N_IMAGES, N_IMAGES)),
        pair_displacement_magnitude=lambda: np.zeros((N_IMAGES, N_IMAGES)),
    )
    load = types.SimpleNamespace(load=lambda p: p)
    monkeypatch.setattr(
        sfmtool.matching,
        "ClusterCovisibility",
        types.SimpleNamespace(from_matches=lambda h: covis),
    )
    monkeypatch.setattr(sfmtool.reconstruction, "SfmrReconstruction", load)
    monkeypatch.setattr(sfmtool.fileio, "read_sfmr", lambda p: None)
    monkeypatch.setattr(
        FS.seed_pool,
        "walk_sets",
        lambda *a: ([np.array(list(g)) for g in POSED], N_IMAGES),
    )
    monkeypatch.setattr(FS.seed_pool, "own_parallax", lambda d: 5.0)
    monkeypatch.setattr(
        FS.seed_cover, "poses", lambda p: poses[str(p).replace("\\", "/")[-8:]]
    )
    monkeypatch.setattr(FS.seed_cover, "joint_merge", merge)
    monkeypatch.setattr(FS, "pool_near", near)
    monkeypatch.setattr(FS, "commit_hypothesis", commit)
    monkeypatch.setattr(FS, "rotation_only_hypothesis", lambda *a, **k: False)
    monkeypatch.setattr(FS, "capture_reach", lambda images: 1.0)
    data = {"n_img": N_IMAGES, "dims": [(640, 480)]}
    return FS.pool_phase(rung, data, [], 500.0, 500.0, "vote"), rung.hypotheses


def test_every_group_is_written_as_a_pooled_member(pool):
    record, hypotheses = pool
    pooled = [h for h in hypotheses if h.get("model") == "pooled"]
    # Both answers are there, one candidate each, in the order of the groups.
    assert {frozenset(h["members"]) for h in pooled} == {
        frozenset({0, 1}),
        frozenset({2, 3}),
    }
    assert [h["members"] for h in pooled] == [g["members"] for g in record["groups"]]
    assert record["pooled"] == [h["idx"] for h in pooled] == [4, 5]
    by_members = {frozenset(h["members"]): h["posed_frames"] for h in pooled}
    assert by_members[frozenset({0, 1})] == list(range(0, 7))
    assert by_members[frozenset({2, 3})] == list(range(4, 12))


@pytest.mark.parametrize("pool", [{2, 3}], indirect=True)
def test_a_group_that_fails_to_adjust_does_not_lose_the_next(pool):
    record, hypotheses = pool
    files = {h["idx"]: h["release_file"] for h in hypotheses}
    # The first group has an entry without a file, and the second is written.
    assert record["groups"][0]["members"] == [2, 3]
    assert [files[i] for i in record["pooled"]] == [None, "h05.sfmr"]
