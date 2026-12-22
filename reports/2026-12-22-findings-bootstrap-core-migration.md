# Findings: bootstrap-core-migration

Findings made on branch `bootstrap-core-migration` while moving the seed
scripts from the bundle adjustment schedule onto the adjustment in passes
and the plain solve.

## Spec

**Neither the passes nor the plain solve replaces the schedule on a seed stage whose start holds gross mismatches, and a two-fisheye rig capture passes fewer seed candidates**
- Location: `scripts/exp_fast_seed.py` (`rotation_core_rays`, `widen`, `adjust_point_subset`); `scripts/seed_camera.py` (`PLAIN_SOLVE`); `specs/core/geometry/bundle-adjustment.md` § "The passes".
- Problem: the removed schedule ran two or three solves with a trim bound in pixels (50, 12, 4 or 30, 8) and a loss scale of 1 to 5 px. The plain solve the bindings offer has a loss scale of 40 times the noise level of the start and no trim, so it is close to least squares. On the rotation core of a two-fisheye rig capture (about 3400 rows, start noise level 18.8 px, residual 99th percentile about 240 px) it ends at its iteration budget with 4% of rows under 2 px, where the schedule gave 61%; 60 and 200 iterations give 5% and 7%. The passes there give 53%, so the rotation core runs in passes. The plain solves of the widen on the same capture also end at their budget, with a residual median near 5 px and 15% to 20% of rows under 2 px, and the widen in passes was no better (2 of 18 scored candidates within the pass bars against 4 of 17). Running every adjustment in passes was worse on a 256-image pinhole capture: 18 of 49 scored candidates within the bars against 26 with the mix on this branch and 30 with the schedule, its pick outside them (focal off by 10.5%), and the run took 774 s against 276 s. With the mix on this branch the rig capture has 4 of 17 scored candidates within the bars, where the schedule had 7 of 19 (relaxed members 2 of 5 against 4 of 5), and its pick is 2.8 degrees and 6.9% in focal off, where the schedule's was 1.1 degrees and 0.1%. Neither pick is within the bars.
- Proposed fix: decide what an early seed stage with gross mismatches should ask the bindings for. Candidates to measure: a loss scale for the plain solve given in noise levels below 40 (a trial at 8 did not help the rig capture's widen), a guard without the mismatch and class steps, or a consensus start for the rotation core. Each is a setting the passes already take; the seed scripts set none of them here, since choosing a value is a measured change of its own.
- Effort: medium (a measured change on the seed captures).
- Risk: medium; the seed's gates read the inlier fractions these adjustments produce.

**The spline rung scores its two arms without the points either arm's passes set aside**
- Location: `scripts/exp_fast_seed.py` (`spline_release`, `spline_scores`).
- Problem: under the schedule every adjusted row kept a residual norm, so the rung's medians and valid counts were over every adjusted row. The passes return a set-aside point unplaced with infinite residual norms, and the rung now leaves the rows of the points either arm set aside out of both arms' scores. A spline arm that fits part of the field worse can have those points set aside by the track test, and their rows then count in neither its median, its peripheral median nor its valid count, so the "no gain" and "lost valid observations" refusals do not read them. The rung does not report how many points each arm set aside.
- Proposed fix: measure, on the seed captures, how many points each arm sets aside, and decide whether a spline arm that sets aside more points than the control is refused or scored with those rows counted against it.
- Effort: small to measure, medium if the refusal changes.
- Risk: medium; the rung decides whether a hypothesis ships a lens.

**The seed's scan and release counted inliers over what each adjustment's own decisions kept, and the pick's focal came out short**
- Location: `scripts/exp_fast_seed.py` (`adjust_at_focals`, the release rounds of `release_from`); `scripts/seed_camera.py` (`SOLVES_WITHOUT_DECISIONS`); `specs/core/geometry/seed-hypothesis-loop.md` § "Focal scan".
- Problem: with the scan's readings and the release rounds in passes at their defaults, the mismatch test, the track test and the consensus start read their bounds in the noise level of each focal's own state. A focal whose consensus fits more tightly set aside more observations and counted fewer under 2 px, the scan chose a lower rung, and the release rounds' fractions fell as the fit tightened, so the release kept the rung. The pick was more than 5% short in focal on 11 of 31 captures with an unapproved reference, against 4 with the schedule.
- Fix on this branch: the scan's readings and the release rounds run the passes' solves with no decision between them, so every focal and round is given the same observations and counted over all of them. On eleven captures run again the pick passes on 8, against 3 before the fix and 6 with the schedule ([measurements](../specs/core/geometry/seed-hypothesis-loop-measurements.md#scan-and-release-over-every-observation-2026-12-22)).
- Left open: `DnDTabletop`'s first candidate passes but its scan spreads 2.7 points, under the 5 point bar, so it is `flat_scan` and the pick is a candidate 12.4% long, as with the schedule (8.2% long); before the fix that candidate's scan spread 6.3 points and it was the pick. `KerryPark480` passes 2 of 17 candidates, against 4 before the fix and 7 with the schedule. Over the whole fleet the pick passes on 19 of 31 captures with an unapproved reference, against 14 before the fix and 14 with the schedule, and on 5 of 8 with an approved one under all three; `20250907_000422554` and `OmniTemple1` are worse than under both, the first from a tie of two rungs that the vote breaks towards the lower one, the second by 0.8 points of median centre error on a 10-image window. Each solve's guard (20 noise levels) and loss scale are still read in the noise level of each focal's own state; with the guard off the replayed scans end further from the reference on four of five captures, so it stays on ([measurements](../specs/core/geometry/seed-hypothesis-loop-measurements.md#the-guard-the-whole-fleet-and-the-flat-scan-bar-2026-12-22)). A common bound across a scan's focals for the decisions themselves would need a setting the passes do not have: a noise level given by the caller.
- Effort: medium (the whole fleet, and the flat-scan bar on `DnDTabletop`).
- Risk: medium; the scan's spread and the release decide qualification and the pick.

**The flat-scan bar of 5 points does not separate candidates by quality, and it keeps a passing first candidate from being the pick on one approved capture**
- Location: `scripts/exp_fast_seed.py` (`qualifies`, the `flat_scan` flag in `release_from`, the commit bar's spread); `specs/core/geometry/seed-hypothesis-loop.md` § "Rank".
- Problem: over the fleet 39% of the scored candidates whose scan spreads under 5 points pass and 58% of those at or over it, with no gap in the distribution near the bar. The counting noise of a spread is a median of 0.8 points and at most 1.5 on the recorded scans, so a test against it would flag almost nothing. `DnDTabletop`'s first candidate passes at 2.7 points of spread and the pick is a candidate 12.4% long.
- Proposed fix: a choice between keeping the bar, lowering it to 2 points or less, and dropping `flat_scan` from qualification. Recomputing qualification on the saved candidates, a bar of 2 points or less changes the pick on two captures and makes `DnDTabletop`'s pass (approved picks 6 of 8 against 5, unapproved 19 of 31 either way); the exploration's own use of the spread was not simulated ([measurements](../specs/core/geometry/seed-hypothesis-loop-measurements.md#the-guard-the-whole-fleet-and-the-flat-scan-bar-2026-12-22)).
- Effort: small to change, a fleet run to measure.
- Risk: medium; a scan that does not observe the focal would qualify.

**A tie of two scan rungs is broken by the vote, and the release cannot cross to the other one**
- Location: `scripts/exp_fast_seed.py` (the winner's tie rule and the release's basin in `release_from`).
- Problem: on `20250907_000422554` two refits read 83.4% and 83.0%, the vote, 14% under the reference, takes the lower rung, and the release's walk to within 1% of the reference is refused as more than 15% from the winner. A basin over every tied rung keeps that walk but lets a release on another capture walk 15% over the reference through three tied rungs.
- Proposed fix: none found that reads only the scan; a referee that does not use the reprojection count, such as the photometric candidate score, could choose between tied rungs.
- Effort: medium.
- Risk: medium.

**The pool's release and the spline rung still score or release with the decisions on**
- Location: `scripts/exp_fast_seed.py` (`pool_near`'s free-focal adjustment, `spline_release`).
- Problem: both release a camera in passes at their defaults. The spline rung compares two arms' medians and valid counts over the rows of the points neither arm set aside, but each arm is fitted to what its own decisions kept, which is the population problem of the scan; the finding above on the rung's set-aside points is one part of it. The pool's release is not compared with another adjustment, so only its released focal is at stake.
- Proposed fix: measure the spline rung's verdicts and the pool's released focals with the solves over every row.
- Effort: small to measure.
- Risk: medium; the rung decides whether a hypothesis ships a lens.

## Hygiene

**Two files of `scripts/seed_relax` are not in ruff's format, and the format and lint tasks do not cover `scripts/`**
- Location: `scripts/seed_relax/derive_constants.py`, `scripts/seed_relax/reconcile.py`; `pixi.toml` (the `fmt` and `check` tasks, which name `src tests`).
- Problem: `ruff format` rewrites both files, so a change that formats the package it touches picks up unrelated edits. The `fmt` and `check` tasks pass over `scripts/`, so nothing reports it.
- Proposed fix: format the two files, and decide whether the tasks should cover `scripts/`.
- Effort: small.
- Risk: none.
