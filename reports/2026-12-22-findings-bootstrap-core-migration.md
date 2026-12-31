# Findings: bootstrap-core-migration

Findings made on branch `bootstrap-core-migration` while moving the seed
scripts from the bundle adjustment schedule onto the adjustment in passes
and the plain solve.

## Spec

**Neither the passes nor the plain solve replaces the schedule on a seed stage whose start holds gross mismatches, and a two-fisheye rig capture passes fewer seed candidates**
- Location: `scripts/exp_fast_seed.py` (`rotation_core_rays`, `widen`, `adjust_point_subset`); `scripts/seed_camera.py` (`PLAIN_SOLVE`); `specs/core/geometry/bundle-adjustment.md` § "The passes".
- Problem: the removed schedule ran two or three solves with a trim bound in pixels (50, 12, 4 or 30, 8) and a loss scale of 1 to 5 px. The plain solve the bindings offer has a loss scale of 40 times the noise level of the start and no trim, so it is close to least squares. On the rotation core of a two-fisheye rig capture (about 3400 rows, start noise level 18.8 px, residual 99th percentile about 240 px) it ends at its iteration budget with 4% of rows under 2 px, where the schedule gave 61%; 60 and 200 iterations give 5% and 7%. The passes there give 53%, so the rotation core runs in passes. The plain solves of the widen on the same capture also end at their budget, with a residual median near 5 px and 15% to 20% of rows under 2 px, and the widen in passes was no better (2 of 18 scored candidates within the pass bars against 4 of 17). Running every adjustment in passes was worse on a 256-image pinhole capture: 18 of 49 scored candidates within the bars against 26 with the mix on this branch and 30 with the schedule, its pick outside them (focal off by 10.5%), and the run took 774 s against 276 s. With the mix on this branch the rig capture has 4 of 17 scored candidates within the bars, where the schedule had 7 of 19 (relaxed members 2 of 5 against 4 of 5), and its pick is 2.8 degrees and 6.9% in focal off, where the schedule's was 1.1 degrees and 0.1%. Neither pick is within the bars.
- Proposed fix: decide what an early seed stage with gross mismatches should ask the bindings for. Candidates to measure: a loss scale for the plain solve given in noise levels below 40 (a trial at 8 did not help the rig capture's widen), a guard without the mismatch and class steps, or a consensus start for the rotation core. Each is a setting the passes already take; the seed scripts set none of them here, since choosing a value is a measured change of its own.
- Partly answered on this branch: the adjustment after each rung of the widen, the adjustment of a pool set's probe and the joint adjustment of a pooled set now run the passes' solves with no decision between them (`seed_camera.SOLVES_WITHOUT_DECISIONS`), which is a setting the passes already take: the loss scale narrows from solve to solve, the guard is on, and nothing is set aside. On the rig capture (`KerryPark480`) the candidates within the bars go from 2 to 7, the schedule's count, and the pick from fail (0.73 degrees, 19.4% in centre) to pass (0.45 degrees, 3.0%), where the schedule's pick failed at 12.7%. Three times the iterations of the plain solve on the widen do not do this ([measurements](../specs/core/geometry/seed-hypothesis-loop-measurements.md#the-widen-and-the-pool-as-solves-without-decisions-2026-12-22)).
- Left open: the probe-stage adjustments (the window seed, the growth loop and the capture's grown probes) are still one plain solve; as solves without decisions they changed nothing alone and gave 5 passing candidates rather than 7 with the widen and the pool. On the rig capture the probes' median rotation error is still above the schedule's. The rotation core's settling adjustment still runs in passes with the decisions on, and was not measured as solves without decisions. The joint adjustment's change rests on one capture's pooled member (26 images in the manifest against 20, 25 against 20 in the written file; the schedule's held 30 and 28); whether the pooled set's joint adjustment should set anything aside is open, and the cover's merge (`SFMTOOL_RELAX_COVER`, off by default) calls the same adjustment and was not run. On twelve captures run again the pick passes on 11 against 8, and three things are worse than before the change: `OmniTemple1`'s pick, which failed on centre at 5.8%, now ends 18.3% short in focal at 4.72 degrees on a window widened to 14 images, where the scan's two best rungs read 41.8% and 41.0%, the lower one wins and the release to 573 px is refused as outside its basin (the finding below on tied rungs); `MossyRailing` has 6 candidates within the bars against 8; and `DnDTabletop`'s pooled member holds 5 images against 20. The pooled member's median rotation error is also higher on four more captures with the same verdict (`KerryPark360`, `20240915_071403318`, `MossyRailing`, `20250907_000422554`). The seed takes longer on every one of those twelve, 1.7 to 6.2 times and three times in all (4716 s against 1573 s on a shared host), since each rung of the widen runs several solves where it ran one; the cost was not reduced. The whole fleet has not been run with the change.
- Effort: medium (a measured change on the seed captures).
- Risk: medium; the seed's gates read the inlier fractions these adjustments produce.

**The joint check's inlier share no longer separates a member that does not agree, and the pooled release keeps every track**
- Location: `scripts/seed_cover.py` (`adjust`, `check_members`, `CHECK_MIN_INLIER`, `_write`).
- Problem: `check_members` drops a member whose median share of observations under 2 px is below 50%, or whose images moved more than 2.5 degrees or 5% of the extent. With the decisions on, the observations of a point the passes set aside read an infinite residual and counted against the member. With the joint adjustment as solves without decisions every observation reads its residual after a solve that was given all of them. On `KerryPark480`, from the same start, the three members read 3%, 28% and 39% with the decisions on and 96%, 83% and 84% without; the two that are then dropped moved 7.1% and 9.0% in centre and are dropped on movement alone. On the twelve captures run again 13 of the 15 dropped members are dropped on movement and two (`OmniTemple1`) on the inlier share. No capture shows a member that should have been dropped and was kept, but the 50% bar was set against the readings with the decisions on. `_write` keeps the points whose position is finite, which left out the points the passes set aside; with nothing set aside the pooled and merged files hold every joint track, with a stored reprojection error of zero.
- Proposed fix: decide whether the check reads the inlier share at all after an adjustment that sets nothing aside, or reads it at the start of the adjustment; and whether the release leaves out the tracks that do not fit. Measure on the captures whose pooled member changed.
- Effort: small to measure.
- Risk: medium; the check decides which members a pooled or merged candidate holds.

> _Status (2026-12-23): **Partially done** — the pooled and merged files hold the observations under the joint adjustment's own inlier bound, the points with two or more of them, and each point's mean residual. The inlier gate is unchanged: over the fleet it drops four members on its own, two within the pass bars and two outside, and no bar on the share separates them, so whether to remove it is open. Branch `bootstrap-core-migration`._

**A pooled or merged member's posed count includes the images the joint check dropped singly**
- Location: `scripts/exp_fast_seed.py` (`pool_merge`, `merge_cover`: `shipped`).
- Problem: `shipped` keeps every image whose member was kept, and does not leave out `dropped_images`, so the manifest's `posed`, `posed_frames`, `reach` and `n_images` count images the written file does not hold. `OmniTemple1`'s pooled member reads 49 posed and its file holds 33; `KerryPark480`'s reads 26 and holds 25. The counts were wrong in the same way before the joint adjustment changed.
- Proposed fix: leave the names in the joint record's `dropped_images` out of `shipped`.
- Effort: small.
- Risk: low.

> _Status (2026-12-23): **Done** — `shipped` leaves out the joint record's `dropped_images` in `pool_merge` and `merge_cover`. Branch `bootstrap-core-migration`._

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
- Left open: `KerryPark480` passes 2 of 17 candidates, against 4 before the fix and 7 with the schedule. Over the whole fleet the pick passes on 19 of 31 captures with an unapproved reference, against 14 before the fix and 14 with the schedule, and on 5 of 8 with an approved one under all three; `20250907_000422554` and `OmniTemple1` are worse than under both, the first from a tie of two rungs that the vote breaks towards the lower one, the second by 0.8 points of median centre error on a 10-image window. Each solve's guard (20 noise levels) and loss scale are still read in the noise level of each focal's own state; with the guard off the replayed scans end further from the reference on four of five captures, so it stays on ([measurements](../specs/core/geometry/seed-hypothesis-loop-measurements.md#the-guard-the-whole-fleet-and-the-flat-scan-bar-2026-12-22)). A common bound across a scan's focals for the decisions themselves would need a setting the passes do not have: a noise level given by the caller.
- Effort: medium (the whole fleet).
- Risk: medium; the scan and the release decide the released focal, and with it qualification and the pick.

**A tie of two scan rungs is broken by the vote, and the release cannot cross to the other one**
- Location: `scripts/exp_fast_seed.py` (the winner's tie rule and the release's basin in `release_from`).
- Problem: on `20250907_000422554` two refits read 83.4% and 83.0%, the vote, 14% under the reference, takes the lower rung, and the release's walk to within 1% of the reference is refused as more than 15% from the winner. A basin over every tied rung keeps that walk but lets a release on another capture walk 15% over the reference through three tied rungs.
- Proposed fix: none found that reads only the scan; a referee that does not use the reprojection count, such as the photometric candidate score, could choose between tied rungs.
- Effort: medium.
- Risk: medium.

> _Status (2026-12-23): **Done** — the release follows a walk that leaves 15% of the winner and keeps it when it settled and gains over 3 standard errors of the winner's inlier fraction; `OmniTemple1`'s pick passes with it. Branch `bootstrap-core-migration`._

**The pool's release and the spline rung still score or release with the decisions on**
- Location: `scripts/exp_fast_seed.py` (`pool_near`'s free-focal adjustment, `spline_release`).
- Problem: both release a camera in passes at their defaults. The spline rung compares two arms' medians and valid counts over the rows of the points neither arm set aside, but each arm is fitted to what its own decisions kept, which is the population problem of the scan; the finding above on the rung's set-aside points is one part of it. The pool's release is not compared with another adjustment, so only its released focal is at stake.
- Proposed fix: measure the spline rung's verdicts and the pool's released focals with the solves over every row.
- Effort: small to measure.
- Risk: medium; the rung decides whether a hypothesis ships a lens.

**A relaxed member depends on the scale its starting centres are stated in**
- Location: `scripts/seed_relax/relaxation.py` (`relax_oriented`), `scripts/seed_relax/structure.py` (`triangulate_placed`, `stage_adjust`).
- Problem: translation averaging states its centres up to scale, so a relaxed member should not depend on the scale. It does. On the five rotation-only members a fisheye capture relaxes in its pool, the starting centres were multiplied by 0.5, 0.59, 1.41, 1.7 and 2 and nothing else was changed. Two members changed by at most 11 finite points of about 1330 and 1860, and two by at most 15 of about 2000 and 1615. The fifth, of 10 frames, kept 675 finite points at a median error of 1.2 px at the scale the averaging gives, and 318 to 373 at 9.0 to 11.4 px at each of the others. A factor of 1 + 1e-9 alone took one member from 1615 finite points to 1506. Main's change of the averaging's scale (#1897) therefore moves the relaxed members without any fault in either: that fifth member had 829 finite points at 0.72 px before it.
- Proposed fix: find which step reads the scale (the adjustments, or a step between them), and state the centres at one scale chosen from the scene, such as a median depth of one, before the first triangulation. Then measure what is left of the sensitivity, since the factor of 1 + 1e-9 shows that some of it is not the scale but the start being close to more than one solution.
- Effort: small to measure.
- Risk: medium; it changes every relaxed member.

> _Status (2026-12-29): **Done** — the adjustment reads the scale: the kernel damps a finite point by at least an absolute amount, which a point moving away from the cameras reaches at a distance that depends on the unit (see the next finding). The first round now divides the centres and the points by the median distance from a placed frame to a point it sees, and the twelve members of three captures come out bit for bit the same at scales 1, 2, 2^10, 2^-10 and 2^-20. At 0.001, 1.4142 and 1000, where the scaling rounds, eleven of them keep their number of finite points to within 17 (909 against 926 at most), and the twelfth goes from 844 to 901 at 1.4142 and keeps 844 at the other two; a factor of 1 + 1e-9 moves the number by up to 4. The fix takes away the dependence and does not make the members better: the fifth member keeps 422 finite points at every scale and no longer passes against its reference, as it did not with the old code at 0.5 and at 2. On eight captures the passing candidates are 117 of 253 before and 115 after, and 116 for each of the two with the starting centres multiplied by 1 + 1e-9. That sensitivity to rounding remains. Branch `bootstrap-core-migration`._

**Two geometry kernels hold an absolute length**
- Location: `crates/sfmtool-core/src/geometry/bundle_adjust.rs` (`solve_lm`, the damping of a point's block, `.max(1e-12)`); `crates/sfmtool-core/src/geometry/polynomial.rs` (`CUBIC_LEADING_EPS`, read by `solve_cubic`) as `absolute_pose.rs` (`p3p_solve`) calls it.
- Problem: a point's curvature is in px² per squared unit, so the least curvature the damping uses acts at a distance that depends on the unit: about 1e9 units at a focal of 1100 px. A finite point whose rays fit best at infinity reaches it within ten iterations. On a member of 10 frames the solves from one start at scales 1, 2 and 1024 agree bit for bit until such a point gets there, and then differ. With the least curvature made `1e-12` of the block's own trace, in a scratch build, five members of that capture come out bit for bit the same at 1, 2, 2^10, 2^-10 and 2^-20, where with the shipped kernel each of the five changes at one or more of those scales. In `p3p_solve` the cubic's leading coefficient is a length to the sixth power and is compared with `1e-13`. On 2000 exact triples of points spread over 4 by 4 by 7 units the true pose is among the solutions for all 2000 at scales 1000, 1 and 0.1, for 1937 at 0.01 and for 97 at 0.001. `resect_pose` still finds the pose at 0.0001 on synthetic images of 60 points, since it draws many triples, but on five real members already stated in the scene's own unit, the worst pose of each changes by 19% to 120% of its translation at 2^-10, and by less than 1e-8 of it at 2 and 2^10. Whether this threshold changes a relaxed member was not shown. `p3p_solve` also refuses world points closer than 1e-9 units to each other, and takes two poses for one where their translations are within 1e-9 units. `refine_pose` in `absolute_pose.rs` also adds an absolute `1e-12` to the translation block and stops on an absolute `1e-12` step; that was read in the code and changed no result in a scratch build.
- Proposed fix: state the least curvature as a fraction of the point block's trace, and scale the three world points of a P3P sample to unit size before the cubic, with a test of each at several scales. The seed relaxation states its members in the scene's own unit, so it does not wait for this.
- Effort: small to change, medium to measure, since the damping is in every bundle adjustment.
- Risk: medium; every adjustment with a point running away changes.

**A member refused for having no centres does not record why**
- Location: `scripts/seed_relax/pipeline.py` (the `out.get("failed")` branch after `relaxation.relax_oriented`).
- Problem: `stage_centres` puts the reason and the reading of the graph (free directions, loose frames, edges with a length) in the census, under `centres`. The refusal branch copies only the frame, edge and baseline counts, so the result holds the refusal `no centres` and drops the rest. A relaxed member that is not refused has the same reading under `cen_*`.
- Proposed fix: copy the `centres` census into the result before the refusal returns, as the other branch does, with a test on a graph that has no solution.
- Effort: small.
- Risk: low.

**The relaxation's list of fisheye models lacks two, and its focal reading fails on every two-focal model**
- Location: `scripts/seed_relax/lens.py` (`FISHEYE_MODELS`, `base_focal`).
- Problem: `RADIAL_FISHEYE` and `RAD_TAN_THIN_PRISM_FISHEYE` are not in the list, so `family_of` calls them `pinhole`. `base_focal` reads the parameter `focal_length`, which `FISHEYE`, `OPENCV_FISHEYE` and the other models with two focals do not have, so it raises `KeyError`. The seed gives its members only single-focal cameras of other models, so no run reaches either.
- Proposed fix: complete the list, and either read the focal from `focal_lengths` or refuse a two-focal camera with a message.
- Effort: small.
- Risk: none.

**The passes read the zero residuals of points seen once as noise, and a lens release over them can end degenerate**
- Location: `scripts/seed_relax/lens.py` (`rot_lens_ba`, `final_release`); `crates/sfmtool-core/src/geometry/bundle_adjust/inclusion/` (`median_noise`, the consensus start's lower quartile).
- Problem: a point with one observation is that observation's ray, so its residual is zero at any poses. The noise level of the passes is read over every included observation, these among them, and the consensus start places them exactly and sets others aside, so their share of what is left grows each round. On 19 relaxed members of one capture, given to `final_release` in a separate measurement, 8 hold 12% to 16% of such observations, and on each of the 8 the passes end degenerate, at a noise level at its floor on the 7 where it was measured. Seven come back with the focal and the poses they went in with, and the release counts that as applied, since it reads only whether a residual is finite; the eighth is refused for having no finite residual. With those observations left out all 8 solve, and the focal moves by 1.6% to 17%. In a run the settling bar keeps small members on the perspective chart from the late release, so none of the 8 took it; on the fisheye chart it always runs. The final adjustment of a relaxed member leaves these observations out itself.
- Proposed fix: leave the observations of points seen once out of both releases, and count a degenerate end as a refusal. Better, have the kernel's noise estimate skip an observation of a point with fewer than two included observations, which every caller of the passes would gain from.
- Effort: small in the scripts; medium in the kernel, since every adjustment in passes has to be measured again.
- Risk: medium; the released focals of small fisheye members change.

**The seed relaxation's spec names switches that do not exist**
- Location: `specs/core/geometry/seed-relaxation.md` § "Determinism and options"; `scripts/seed_relax/__init__.py` (`Options`, `options`).
- Problem: the spec says that the reconciliation, the hand-over and the depth reading each have a kill switch. `Options` has none of the three, and no environment variable turns one off. It also leaves out `stop_before_fill`, which skips the fill-in, the reconciliation and the hand-over.
- Proposed fix: state the options `Options` has.
- Effort: small.
- Risk: none.

## Hygiene

**Two files of `scripts/seed_relax` are not in ruff's format, and the format and lint tasks do not cover `scripts/`**
- Location: `scripts/seed_relax/derive_constants.py`, `scripts/seed_relax/reconcile.py`; `pixi.toml` (the `fmt` and `check` tasks, which name `src tests`).
- Problem: `ruff format` rewrites both files, so a change that formats the package it touches picks up unrelated edits. The `fmt` and `check` tasks pass over `scripts/`, so nothing reports it.
- Proposed fix: format the two files, and decide whether the tasks should cover `scripts/`.
- Effort: small.
- Risk: none.

> _Status (2026-12-29): **Partially done**: both files are formatted, along with `scripts/exp_seed_rung2.py` and `scripts/seed_census.py`. Whether the `fmt` and `check` tasks should cover `scripts/` is still open. Branch `bootstrap-core-migration`._
