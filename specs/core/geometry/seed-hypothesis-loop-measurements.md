# Seed Hypothesis Loop Measurements

This file records measurements behind [seed-hypothesis-loop.md](seed-hypothesis-loop.md), the seed stage that develops a set of candidate reconstructions from a cluster-patches `.matches` file and records which candidate it ranks first. The measurements bear on how stable that set and that first candidate are when the input file changes slightly, which stage of the exploration turns a small change of the input into a different candidate, and which of those stages behave as defects rather than as a response to the evidence. The changes they led to are described in [seed-hypothesis-loop.md](seed-hypothesis-loop.md) § "Member order", § "Capture-level measurements", § "Choice among seed groups", § "Focal scan" and § "Rank", and in [rotation-locked-resection.md](rotation-locked-resection.md).

The eight-capture ground-truth suite of [Pick against the ground-truth captures](#pick-against-the-ground-truth-captures-2026-10-09) and the sections after it is run with `C:/DataSets/workspace-prep/pick_suite.py`, which lives with the fleet tooling outside this repository. Its captures are the `approved` rows of `C:/DataSets/workspace-prep/approved-gts.tsv`, whose `KerryPark480` and `SeoulBull` rows name the checked-in `kerry_park_ground_truth.sfmr` and `seoul_bull_sculpture_ground_truth.sfmr`. Every command runs from the root of the checkout being measured, whose `dev` environment and built extension the seeds use, and `run` stops before seeding when a source workspace is not at the workspace version that checkout writes. From that root, `pixi run -e dev python C:/DataSets/workspace-prep/pick_suite.py prep` builds one workspace copy per capture and its cluster-patches file once; `pixi run -e dev python C:/DataSets/workspace-prep/pick_suite.py run <label>` seeds a fresh copy of each with `scripts/exp_fast_seed.py` (or the script directory given by `--scripts`, with `--pythonpath` for another build of the extension), two at a time, with that section's seed environment; scores every finite candidate with its scoring and pass bar; and writes `pick-suite/results/<label>.json` and the pick table. `pick_suite.py table <before> <after>` prints the two runs' table with `before → after` in each cell that differs.

## Pick stability under small changes to the cluster file (2026-10-09)

**Question.** On `KerryPark480`, two cluster-patches files that differ in the shapes of a few dozen of about 16,000 kept members gave the seed a first candidate that failed against the ground truth and one that passed ([cluster-patch-refinement-measurements.md](../patch/cluster-patch-refinement-measurements.md#subset-with-the-loop-as-the-default-2026-10-09)), and the gates at the refined shape changed which candidates were committed again ([the next section there](../patch/cluster-patch-refinement-measurements.md#gates-at-the-refined-shape-2026-10-09)). Which stage turns such a change into a different set, and is that a defect (a tie broken by order, a hard threshold the baseline sits next to, a result that depends on the order of the members) or the seed responding to evidence that changed?

**Method.**

- **Code.** Branch `bootstrap-core-migration` at `c69ed0ac`, with no change to the seed code. Seed entry `scripts/exp_fast_seed.py`.
- **Files.** For `SeoulBull` and `KerryPark480`, the clusters files of [Seed stage on the ground-truth entries](../patch/cluster-patch-refinement-measurements.md#seed-stage-on-the-ground-truth-entries) were refined three ways with `sfm cluster-patches --patch-size 12`: `--piecewise` at the defaults (the *base* file, identical in every member column to the file the [gates section](../patch/cluster-patch-refinement-measurements.md#gates-at-the-refined-shape-2026-10-09) seeded from), `--no-piecewise` (the cascade's shapes), and `--piecewise --no-regate-at-refined-shape --max-capped-cells 9` (no gate at the refined shape). The *movers* are the kept members whose position or shape differs between the base and the cascade file: 5 of 2,820 kept members on `SeoulBull`, 56 of 15,609 on `KerryPark480`.
- **Perturbations.** Twelve files per entry, each derived from the base file:

  | class | files | change |
  |---|---|---|
  | base | 2 | the base file, seeded twice |
  | random drop | 3 | 0.3% of kept members, drawn with seeds 1001 to 1003 (8 on `SeoulBull`, 47 on `KerryPark480`), marked `rejected_unlocalizable_refined` |
  | drop movers | 1 | every mover marked `rejected_unlocalizable_refined` |
  | drop non-movers | 3 | as many random non-movers as there are movers, seeds 2001 to 2003 |
  | swap movers | 1 | every mover given its cascade position and shape |
  | ungated | 1 | the file with no gate at the refined shape: the 133 and 377 members the gate refuses are kept |
  | reorder | 2 | the members of every cluster permuted, seeds 3001 and 3002, with the reference index remapped; the content is unchanged |

- **Seed.** `pixi run -e dev python scripts/exp_fast_seed.py <workspace copy>` with `SFMTOOL_RELAX=0`, `SFMTOOL_SEED_RUNG1=3000`, `SFMTOOL_SEED_EVAL` and `SFMTOOL_PINHOLE_RAW_VOTE` unset, and the instrumentation switches `SFMTOOL_SEED_EVO_DUMP`, `SFMTOOL_STAGE_DUMPS` and `SFMTOOL_RESECT_TRACE` set. None of them changes a decision, and the two base runs of each entry are identical.
- **Scoring.** Every finite candidate is scored against the entry's ground truth as in [Seed stage on the ground-truth entries](../patch/cluster-patch-refinement-measurements.md#seed-stage-on-the-ground-truth-entries): it passes with a median rotation error under 1°, a median centre error under 5% of the capture's extent and an equivalent-focal error under 5%.
- **Attribution.** For each run, the committed candidates were compared with the base run's in commit order, and the first stage at which a candidate differs was recorded: the seed group (probe), the posed frames after the widen ladder, the attempt's kept count and the commit bar, the focal scan's peak and winner, the release (focal and spline verdict), and the flags and qualification. Where a stage differed, the decision was reproduced offline from the same module functions on the run's own workspace: the per-pair focal votes of `geometry.estimate_intrinsics`, the rotation core's gauge pair from `_best_ray_pair`, and the rotation-locked growth of `rotation_core_rays` with each failed resection's survivor count.

**Result: the pick is the first committed candidate in every run, and what changes is that candidate's own exploration and the passes after it.**

The rank never reorders the set: `ladder_first` is `0` in all 26 runs, either because `h00` qualifies or because nothing qualifies and the rank falls back to `h00`. The first candidate on both entries is the first pass's, so the pick changes when the first pass produces a different candidate or when that candidate's qualification changes. The set changes when the coverage claim of an earlier candidate changes, because each later pass explores the complement the earlier claims leave.

`SeoulBull`. The base `h00` is seeded from frames 0 to 4, poses 8 frames, qualifies and passes. The vote is the pinhole pairwise vote.

| class | run | vote f (change) | `h00` seed | `h00` qualified | `h00` pass | qualified in set | first stage that differs |
|---|---|---|---|---|---|---|---|
| base | repeat | 309.6 | same | yes | PASS | 2 | none |
| random drop | s1 | 317.5 (+2.5%) | same | yes | PASS | 2 | `h01` focal scan |
| random drop | s2 | 280.7 (−9.3%) | same | no (`edge_scan`) | PASS | 0 | `h00` flags |
| random drop | s3 | 258.3 (−16.6%) | frames 12 to 16 | no (`edge_scan`) | PASS | 0 | `h00` probe |
| drop movers | | 313.2 (+1.2%) | same | yes | PASS | 2 | `h00` release (spline accepted) |
| drop non-movers | s1 | 316.6 (+2.3%) | same | yes | PASS | 2 | `h01` focal scan |
| drop non-movers | s2 | 264.7 (−14.5%) | frames 12 to 16 | no (`edge_scan`) | **fail** (focal −9.4%) | 0 | `h00` probe |
| drop non-movers | s3 | 283.0 (−8.6%) | same | no (`edge_scan`) | PASS | 0 | `h00` flags |
| swap movers | | 309.6 | same | yes | PASS | 2 | none |
| ungated | | 298.6 (−3.6%) | same | yes | PASS | 1 | `h00` release (spline accepted) |
| reorder | s1, s2 | 309.6 | same | yes | PASS | 2 | `h02` release |

`KerryPark480`. The base `h00` is the rotation core of the first pass, poses 28 frames, qualifies and passes; none of the six qualified complement candidates passes. The capture routes to the equidistant model, whose verdict focal is 138.3 px in every run.

| class | run | `h00` posed | `h00` pass | complement candidates passing | seed frames of `h01` to `h06` changed | first stage that differs |
|---|---|---|---|---|---|---|
| base | repeat | 28 | PASS | 0 | none | none |
| random drop | s1 | 28 | PASS | 1 | 5 of 6 | `h01` widen |
| random drop | s2 | 28 | PASS | 0 | 6 of 6 | `h00` probe (gauge pair) |
| random drop | s3 | 29 | PASS | 1 | 6 of 6 | `h00` probe |
| drop movers | | 23 | PASS | 1 | 6 of 6 | `h00` probe (locked resection) |
| drop non-movers | s1 | 15 | PASS | 2 | 6 of 6 | `h00` probe (locked resection) |
| drop non-movers | s2 | 28 | PASS | 0 | 5 of 6 | `h01` widen |
| drop non-movers | s3 | 19 | **fail** (centre 10.4%) | 3 | 6 of 6 | `h00` probe (locked resection) |
| swap movers | | 28 | PASS | 0 | 6 of 6 | `h00` probe (gauge pair) |
| ungated | | 26 | PASS | 1 | 6 of 6 | `h00` probe |
| reorder | s1 | 28 | PASS | 0 | 3 of 6 | `h03` widen |
| reorder | s2 | 28 | PASS | 1 | 4 of 6 | `h02` widen |

**Where the change enters.**

1. **The pairwise focal vote (`SeoulBull`).** Each image pair votes one Bougnoux focal from one RANSAC fundamental-matrix fit with seed 0, and the vote is the median of 13 such votes whose log-focal interquartile range is 0.33 to 0.43. Dropping 8 of 2,820 members changes a pair's correspondence list, so the fixed-seed RANSAC draws different samples, and single pair votes move by up to a factor of two: pair (6, 7) from 499 to 240 px, pair (1, 2) from 572 to 418 px. On the unchanged base file, changing only the RANSAC seed from 0 to 9 moves the vote between 251.2 and 323.4 px, the same range the dropped members produced (258.3 to 317.5). The vote's movement is the spread of one RANSAC draw per pair, which seed 0 hides on any one file; it is not a change in the geometry. Reordering the members leaves every pair vote unchanged.
2. **The probe focal and the commit bar (`SeoulBull`).** The probe grows each seed group to the core cap of 8 images (`SCAN_CAP`) at the vote's focal, the widen ladder adds no frame on this capture, and the commit bar requires 8 kept frames. The bar therefore equals the cap, and one frame lost in growth fails it. On the base file with the probe focal forced to 264.7 px (`SFMTOOL_F0`), group 0 to 4 grows to 7 frames, fails the bar, and frames 12 to 16 seed `h00`; forced to 258.3 px it grows to 8. The growth is not monotonic in focal, so the vote's noise reaches the pick through this bar.
3. **The scan grid and the flags read off it (`SeoulBull`).** The five-point scan grid is centred on the vote at a ratio of 1.15. When the vote is low by 9% or more, the true focal (about 336 px) sits at the grid's top point and the inlier fraction rises to it monotonically, for example 67.5, 70.7, 76.5, 83.2 and 83.6% from 214 to 374 px with the vote at 283.0. `edge_scan` fires and `h00` is disqualified, although it releases the same 338.9 px and passes against the ground truth. The scan winner also follows the vote: the candidate nearest the vote takes a refit slot when it is within 5 points of the leader, and wins when the two refits are within 5 points. On `h01`, the vote point scored 79.4% against a leader of 85.5% with the vote at 309.6 (outside the 5-point band) and 82.6% with the vote at 317.5 (inside it), so the winner moved from 356.0 to 317.5 px and the release from 356.0 px (focal +5.9%, fail) to 329.7 px (pass).
4. **The rotation-locked growth of the rotation core (`KerryPark480`).** The first pass seeds from the rotation core: a gauge pair, a rotation spanning tree, then rotation-locked translation resections in order of support. `resect_translation` fails when fewer than 10 observations survive any of its trim rounds at 8 px, and a failed image is removed from the skeleton for the rest of the core. In the base run the resections keep 13 to 53 survivors, and image 6 keeps 13 of 52. With 56 non-movers dropped (s1) image 6 keeps 9, fails, and the 11 images resected after it lose the structure it would have added and fail in turn: the core poses 9 frames instead of 22, and `h00` 15 instead of 28. In s3 image 28 fails with 12 survivors at the last round, below 10 at an earlier round, and `h00` poses 19 frames and fails against the ground truth. With the movers dropped, image 31 fails with 31 survivors at the last round. The bar is read on an intermediate round rather than on the converged set, and one failure removes an image permanently.
5. **The rotation core's gauge pair (`KerryPark480`).** The gauge is the pair with the largest key (parallax at least 1.0°, cheiral count, parallax). Pair (0, 1) leads with 177 cheiral correspondences against 130 for the next pair. In the swapped-mover file the seed-0 essential-matrix RANSAC on pair (0, 1) converges to a solution with 0.71° of parallax; seeds 1 to 11 give 1.48°. Below the 1.0° floor the pair drops behind every pair that clears it, and (3, 4) becomes the gauge. In random drop s2, every seed gives 0.69° once one of 227 correspondences is gone. The pair's translation direction is poorly constrained, and its parallax reading falls on either side of a hard floor.
6. **The choice among starved outcomes (`KerryPark480`).** No complement pass reaches the commit bar's 60% reach on its own admission, so every pass returns the deferred outcome with the most kept frames, keeping the first one tried on a tie. Kept frames saturate at 14, the core cap of 8 plus the widen ladder's 6 rungs, and two or three seed groups reach 14 in passes 1 to 5 of the base run. The candidate each pass commits is the first group to reach 14 in covisibility-group order, and the group order is a greedy maximum over shared-cluster counts that one dropped member, or a different claim from an earlier pass, can change.
7. **Member order.** Reordering the members of each cluster without changing them changes results. `core_parallax` measures each point's widest ray angle from its first listed observation rather than over every pair of its views (12.66° against 11.02° on `SeoulBull`'s first probe). The ladder's far-field reading and the rotation-only layers took their reference ray from the first observation row of each cluster (460 against 491 points at infinity on `SeoulBull`); since then, `far_field_fit` takes each direction as the mean of its posed rays, through core's rotation-only start. The bundle adjustments stop at a fixed evaluation count (25 to 60) and sum their rows in observation order, so on `KerryPark480` an off-peak scan point reads 37.8% or 39.1%, and in pass 2 the widen ladder admits 14 or 10 frames from the same probe. On `SeoulBull` the two reflection hypotheses of one probe read 47.5% and 41.2%, or 47.5% and 47.6% once reordered, and the other one is kept. Through rule 6, reorder s2 commits a different candidate from pass 2 on.
8. **The complement queue.** Every later pass explores what the earlier candidates leave unclaimed, so any change to `h00`'s posed set or structure changes every complement after it. This is the loop's design, and it turns every difference in rules 1 to 7 into a different set.

**Classification.**

| kind | stage | example |
|---|---|---|
| (a) hard threshold next to the baseline | commit bar of 8 kept frames equal to the core cap of 8 | `SeoulBull` group 0 to 4 at 7 frames when probed at 264.7 px |
| (a) | `edge_scan` and the 5-point refit band, read on a grid centred on the vote | `SeoulBull` `h00` disqualified in 3 of 12 files with an unchanged release |
| (a) | locked resection's 10 survivors on any trim round, with a failed image removed for good | `KerryPark480` image 6: 13 survivors in the base file, 9 in drop non-movers s1, then 11 more failures |
| (a) | gauge pair parallax floor of 1.0° | pair (0, 1) at 1.48° or 0.69 to 0.71° |
| (b) tie or order | first deferred outcome kept among equal kept counts | `KerryPark480` passes 1 to 5: 2 or 3 groups at the 14-frame ceiling |
| (b) | one RANSAC draw with a fixed seed per pair vote | `SeoulBull` vote 251 to 323 px over seeds 0 to 9 on one file |
| (b) | first observation as reference in `core_parallax`, the far-field reading and the rotation-only layers; observation-order sums in iteration-capped adjustments | reorder runs on both entries |
| (c) change in the evidence | none among the 16 reproduced | 4 of the runs not reproduced (`KerryPark480` random drop s1 and s3, drop non-movers s2, ungated) first differ at the widen gate or the rotation core's posed count, which read geometry the dropped members do change; they may hold a genuine change, which then reaches the set through rule 6 and the complement queue |

**What this decides.**

- **The amplification is upstream of the rank.** The rank's rule (first qualified, commit order) reorders nothing on these two entries; the first candidate's own exploration changes, and the complement queue carries the change through the rest of the set.
- **It is mostly a defect, not the evidence.** 21 of the 22 perturbed runs differ from the base in at least one committed candidate; only the swap of `SeoulBull`'s 5 moved shapes changes nothing. The first stage that differs was located in all 21. In 16 the mechanism was reproduced (the vote over RANSAC seeds, the forced probe focal, the scan readings, the gauge pair over seeds, the survivor counts of the locked resections, and the member-order readings), and each is a hard threshold the baseline sits within a few counts or percent of, a tie broken by try order, a single fixed-seed RANSAC draw, or member order. The other 5 (`KerryPark480` random drop s1 and s3, drop non-movers s2, ungated and reorder s1) first differ at the rotation core's posed count or at a complement pass's widen, stages governed by rules 4, 6 and 7, but their individual mechanism was not reproduced; reorder s1 changes no member and is order dependence by construction. None of the 16 needed a load-bearing member to explain it. The swap of the 56 moved shapes on `KerryPark480` changes the outcome only through rule 5, a RANSAC draw on a pair whose other seeds agree with the base.
- **What to change**, as this section concluded: a vote measured over several RANSAC draws, a scan grid and probe focal that do not move with every change of the vote, a commit bar below the cap, choice among outcomes by a continuous score with a tie-break on content, a locked resection that judges its converged set and retries a failed image, and member order fixed at load. The perturbation suite here is the acceptance test for those changes, rerun in the two sections below.

## Pick stability after the deterministic fixes (2026-10-09)

**Question.** Three of the changes the [section above](#pick-stability-under-small-changes-to-the-cluster-file-2026-10-09) led to remove causes that are not evidence at all: member order fixed at load, each pair vote and each ray-space pair init read as the median of several RANSAC draws, and the commit bar's kept count one below the core cap. With them built, does the [perturbation suite](#pick-stability-under-small-changes-to-the-cluster-file-2026-10-09) give bit-identical products under member reordering, which of its runs still change the first candidate, and does either capture's base `h00` stop passing its ground truth?

**Method.**

- **Code.** Branch `bootstrap-core-migration` with the three changes: [seed-hypothesis-loop.md](seed-hypothesis-loop.md) § "Member order", § "Capture-level measurements" (draws, `SFMTOOL_VOTE_DRAWS` at its default 5) and § "Rank" (commit bar `min(8, cap - 1)`, so 7 kept frames). Everything else in the seed is as in the section above.
- **Files, seed runs and scoring.** The same 26 files per the section above (12 per capture plus a repeat of each base file), the same seed command, environment and instrumentation, and the same ground-truth scorer and pass bar.
- **Identity.** Two products are called bit-identical when their manifests match with the run stamp and the timing fields removed, and every entry of every release file matches except `written.json`, `metadata.json` and `content_hash.json`, which carry the write time.
- **Attribution.** As in the section above, with the rotation core's gauge pair and locked resections reproduced offline from the module functions on each run's own workspace (`_best_ray_pair` now reads its median over draws).
- **Vote spread.** On the unchanged `SeoulBull` base file, the vote at `K` draws over ten disjoint seed sets (base seeds `0, K, …, 9K`), for `K` in 1, 5, 9, 17 and 33, measured through `geometry.estimate_intrinsics` on the full admission in the canonical member order.

**Result: reordering is solved and the vote no longer follows one draw; the first candidate changes on as many drop files as before, through causes the remaining proposals address.**

Vote spread on the `SeoulBull` base file:

| `K` | vote range over 10 seed sets (px) | log range | log s.d. | pool log-IQR (median) |
|---|---|---|---|---|
| 1 | 251.2 to 323.4 | 0.253 | 0.096 | 0.397 |
| 5 | 245.0 to 298.0 | 0.196 | 0.063 | 0.366 |
| 9 | 254.3 to 289.9 | 0.131 | 0.037 | 0.338 |
| 17 | 247.0 to 281.2 | 0.130 | 0.035 | 0.372 |
| 33 | 258.5 to 276.3 | 0.067 | 0.023 | 0.390 |

`K = 1` reproduces the 251 to 323 px of the section above. The spread over seed sets falls roughly as the square root of `K`, and at every `K` it is under the pool's own log-IQR, so that criterion does not choose `K`. The vote settles near 268 px. The ground truth's equivalent focal is 336 px, so the vote is 20% low once the draw is averaged out, and the single seed-0 draw (309.6 px) had been reading high by chance. At `K = 5` the base file's vote is 283.0 px.

`SeoulBull`, pre-fix (from the section above) against post-fix. The base `h00` is seeded from frames 0 to 4, poses 8 frames and releases 338.9 px in both.

| class | run | vote f post (pre) | `h00` seed changed (pre → post) | `h00` pass (pre → post) | qualified in set (pre → post) | set differs from base (pre → post) | first stage that differs (pre → post) |
|---|---|---|---|---|---|---|---|
| base | repeat | 283.0 (309.6) | no → no | PASS → PASS | 2 → 0 | no → no | none → none |
| random drop | s1 | 247.0 (317.5) | no → no | PASS → PASS | 2 → 0 | yes → yes | `h01` focal scan → `h00` flags (`vote_divergence`) |
| random drop | s2 | 263.5 (280.7) | no → no | PASS → PASS | 0 → 0 | yes → yes | `h00` flags → `h00` focal scan |
| random drop | s3 | 263.5 (258.3) | yes → yes | PASS → PASS | 0 → 0 | yes → yes | `h00` probe → `h00` probe (reach) |
| drop movers | | 283.0 (313.2) | no → no | PASS → PASS | 2 → 0 | yes → yes | `h00` release → `h00` release (spline accepted) |
| drop non-movers | s1 | 269.8 (316.6) | no → no | PASS → PASS | 2 → 0 | yes → yes | `h01` focal scan → `h00` focal scan |
| drop non-movers | s2 | 264.0 (264.7) | yes → yes | **fail** (focal −9.4%) → **fail** (focal −5.1%) | 0 → 0 | yes → yes | `h00` probe → `h00` probe (reach) |
| drop non-movers | s3 | 283.0 (283.0) | no → no | PASS → PASS | 0 → 0 | yes → no | `h00` flags → none |
| swap movers | | 283.0 (309.6) | no → no | PASS → PASS | 2 → 0 | no → no | none → none |
| ungated | | 279.6 (298.6) | no → no | PASS → PASS | 1 → 0 | yes → yes | `h00` release → `h00` release (spline accepted) |
| reorder | s1, s2 | 283.0 (309.6) | no → no | PASS → PASS | 2 → 0 | yes → no (bit-identical) | `h02` release → none |

Every finite `SeoulBull` candidate post-fix: `h00` passes in 12 of 13 runs (all but drop non-movers s2), `h01` in 12 of 13 (all but drop non-movers s1, released at 310.3 px), and `h02`, a 3-frame flat-scan window, in none. No candidate qualifies in any run.

`KerryPark480`, pre-fix against post-fix. Post-fix the vote is 144.0 px in every run but the ungated file (160.3 px); pre-fix it read 176.3, 215.7, 166.3 and 216.1 px on random drops s1 and s2, drop non-movers s2 and the ungated file. The equidistant verdict focal is 138.3 px in every run; the base `h00` is the rotation core of the first pass, poses 28 frames and passes, pre and post.

| class | run | `h00` posed (pre → post) | `h00` pass (pre → post) | complement candidates passing (pre → post) | seed frames of `h01` to `h06` changed (pre → post) | first stage that differs (pre → post) |
|---|---|---|---|---|---|---|
| base | repeat | 28 → 28 | PASS → PASS | 0 → 0 | 0 → 0 | none → none |
| random drop | s1 | 28 → 28 | PASS → PASS | 1 → 1 | 5 → 5 | `h01` widen → `h01` widen |
| random drop | s2 | 28 → 28 | PASS → PASS | 0 → 0 | 4 → 4 | `h00` probe (gauge pair) → `h00` probe (gauge pair) |
| random drop | s3 | 29 → 29 | PASS → PASS | 1 → 2 | 6 → 6 | `h00` probe → `h00` probe (core of 23) |
| drop movers | | 23 → 23 | PASS → **fail** (centre 11.9%) | 1 → 2 | 6 → 6 | `h00` probe (locked resection) → same |
| drop non-movers | s1 | 15 → 15 | PASS → PASS | 2 → 2 | 6 → 6 | `h00` probe (locked resection) → same |
| drop non-movers | s2 | 28 → 28 | PASS → PASS | 0 → 0 | 4 → 4 | `h01` widen → `h01` widen |
| drop non-movers | s3 | 19 → 19 | **fail** (centre 10.4%) → **fail** (centre 10.6%, rotation 1.81°) | 3 → 3 | 6 → 5 | `h00` probe (locked resection) → same |
| swap movers | | 28 → 28 | PASS → PASS | 0 → 1 | 6 → 6 | `h00` probe (gauge pair) → `h00` widen |
| ungated | | 26 → 26 | PASS → PASS | 1 → 1 | 6 → 6 | `h00` probe → `h00` probe (core of 20) |
| reorder | s1 | 28 → 28 | PASS → PASS | 0 → 0 | 2 → 0 | `h03` widen → none (bit-identical) |
| reorder | s2 | 28 → 28 | PASS → PASS | 1 → 0 | 4 → 0 | `h02` widen → none (bit-identical) |

The seed-frame counts here compare the `h01` to `h06` seed groups position by position with the base run's, the same reading for both columns. Qualified candidates in the base set go from 7 to 6.

**What changed and what did not.**

1. **Member order.** Both reorder files of both captures give products bit-identical to the base file's. Before the change, every one of the four differed from the base in at least one candidate.
2. **The vote.** The `SeoulBull` vote now moves between 247 and 283 px across the perturbed files, against 258 to 318 px before, and its base reading is 283.0 px rather than 309.6 px. Five draws narrow the spread over seed sets by about a third, not to nothing: on random drop s1 the vote reads 247.0 px, 12.7% under the base file's, which is inside the spread five draws still have on one file (245 to 298 px).
3. **The gauge pair.** With the parallax read over five draws, pair (0, 1) on `KerryPark480`'s swapped-mover file keeps its 1.48° reading and stays the gauge; its rotation core is the base run's, and the run first differs at `h00`'s widen, which admits frame 23 where the base admits frame 39. Random drop s2 still moves the gauge to (3, 4): there pair (0, 1) reads 0.69° under every seed, so that change follows the evidence.
4. **The commit bar.** On `SeoulBull`, random drop s3 and drop non-movers s2 still seed `h00` from frames 12 to 16. Group 0 to 4 grows to 7 frames as before and now clears the kept count, but at 7 frames its capture-level reach is 59%, under the bar's 60%, so it still fails the bar. The reach floor is the next hard threshold the baseline sits next to.
5. **`edge_scan`.** At 283 px the vote is 16% under the ground truth, so the scan grid centred on it ends at about 374 px and the inlier fraction rises to its top point on every `SeoulBull` file: `edge_scan` fires on every `h00` and no candidate qualifies, although every `h00` but drop non-movers s2's passes against the ground truth. The single draw had hidden this by reading 309.6 px on the base file; it is the reading the lattice scan and its extension ([seed-hypothesis-loop.md](seed-hypothesis-loop.md#focal-scan), measured in the [next section](#pick-stability-after-milestone-b-2026-10-09)) address.
6. **The locked resection.** On `KerryPark480`, drop movers and drop non-movers s1 and s3 lose the same resections as before (images 31, 6 and 28, with 31, 9 and 12 survivors at the last round). Drop movers' `h00` again poses 23 frames, with frame 39 where the pre-fix run posed frame 37, and now fails against the ground truth with an 11.9% centre error where the pre-fix run passed. Its core lost image 31 and the frames resected after it in both runs, and it is a run the converged-set resection ([rotation-locked-resection.md](rotation-locked-resection.md#mechanism), measured in the [next section](#pick-stability-after-milestone-b-2026-10-09)) addresses.

**What this decides.**

- **Reorder acceptance is met.** Member order no longer reaches any decision on either capture.
- **Drop acceptance is not met yet.** The first candidate still changes on 2 of 6 drop files on `SeoulBull` (as before) and 4 of 6 on `KerryPark480` (as before). On the 22 perturbed files it changes on 9, against 9 before, and the first candidate fails the ground truth on 3, against 2 before. Every remaining change of the first candidate enters at a stage the draft's unbuilt changes cover: the probe through the reach floor (`SeoulBull`), the scan grid and `edge_scan` read off a vote 16% low (`SeoulBull`), the rotation-locked resection's survivor floor (`KerryPark480`), and the gauge pair where every draw agrees (`KerryPark480` random drop s2, a change in the evidence).
- **Neither base `h00` regresses.** Both base files' `h00` pass against their ground truth with the same seed frames and posed frames as before; `SeoulBull`'s loses its qualification to `edge_scan`.
- **`K = 5` stands for now.** The vote's remaining log s.d. at five draws, 0.063, is under half of a scan step (ln 1.15 = 0.14); more draws narrow it slowly (a log s.d. of 0.023 at 33 draws), and the lattice grid is what keeps a residual movement from moving a grid point. The seed's run time did not measurably change: at one draw and at five draws, and with the pre-change scripts, a `KerryPark480` base run takes 53 to 67 s on the same machine on the same day.

## Pick stability after milestone B (2026-10-09)

**Question.** The [section above](#pick-stability-after-the-deterministic-fixes-2026-10-09) left three causes of first-candidate changes: a focal scan whose grid, `edge_scan` verdict and refit band all move with the vote; a seed group chosen as the first one tried among equal outcomes; and a rotation-locked resection that drops an image when any trim round dips under its survivor floor. With changes for those built, which runs of the [perturbation suite](#pick-stability-under-small-changes-to-the-cluster-file-2026-10-09) still change the first candidate, does either capture's base `h00` regress, and does `SeoulBull`'s base set qualify again?

**Method.**

- **Code.** Branch `bootstrap-core-migration` with three changes on top of the section above, described in [seed-hypothesis-loop.md](seed-hypothesis-loop.md) § "Focal scan" and § "Choice among seed groups" and in [rotation-locked-resection.md](rotation-locked-resection.md):
  - the focal scan reads rungs of one lattice per capture (`max(w, h) * 1.15^k`), the 5 nearest the structure-free focal; it extends past a peak at either end by up to 3 rungs, takes the best refit among the rungs within 5 points of the best rung, lets the vote break only a tie within half a point, and keeps a release step that ties the winner within half a point;
  - an attempt probes every seed group before gating any, against the best probe of all of them, finishes every measurable group, and chooses among the finished outcomes by reach, then kept frames, then median residual, then sorted image names;
  - the resection's survivor floor is read on its final kept set, and the fisheye rotation core retries a failed image once with a 16 px trim gate, judged at 8 px.
- **Files, seed runs and scoring.** The same 13 files per capture, seed command, environment, instrumentation, ground-truth scorer and pass bar as the two sections above.
- **Columns.** *pre-A* is [the first section](#pick-stability-under-small-changes-to-the-cluster-file-2026-10-09), *post-A* [the second](#pick-stability-after-the-deterministic-fixes-2026-10-09), *post-B* this one. The first candidate is *changed* when `h00`'s seed frames or posed frames differ from the base file's in the same column. The *first diverging stage* comes from comparing every committed finite candidate with the base run's in commit order and naming the first difference: the probe (seed frames), the posed set (the rotation core or the widen), the commit bar (kept frames, or reach or spread on the other side of its bar), the focal scan (winners more than 4% apart), the release (spline verdict, or focals more than 1% apart), or the flags and qualification. The same automatic comparison fills all three columns, so a pre-A or post-A entry can name an earlier stage than the hand attribution of the sections above. A run *differs from the base* when this comparison finds a difference.

**Result: every `h00` on both captures passes its ground truth, `SeoulBull`'s base set qualifies again, and the first candidate still changes on the same `SeoulBull` files and on one more `KerryPark480` file.**

`SeoulBull`. The vote reads 283.0 px on the base file in both post columns. Every file but random drop s1 scans the same five rungs, 207.5 to 362.9 px; its scan peaks at the top rung and is extended by one rung to 417.4 px, where the inlier fraction falls. Random drop s1, with a vote of 247.0 px, scans the window one rung lower, 180.4 to 315.6 px, and is extended two rungs up to the same 417.4 px. No `h00` carries `edge_scan`. On the base file the refits of the rungs at 315.6, 362.9 and 417.4 px read 81.3%, 83.7% and 83.4%, 362.9 px wins, and the release walks from it to 338.9 px at the same inlier fraction.

| class | run | first candidate changed (pre-A / post-A / post-B) | `h00` against the ground truth (pre-A / post-A / post-B) | qualified in set (pre-A / post-A / post-B) | first diverging stage (pre-A → post-A → post-B) |
|---|---|---|---|---|---|
| base | repeat | no / no / no | PASS / PASS / PASS | 2 / 0 / 2 | none → none → none |
| random drop | s1 | no / no / no | PASS / PASS / PASS | 2 / 0 / 0 | `h01` focal scan → `h00` flags → `h00` flags (`vote_divergence`) |
| random drop | s2 | no / no / no | PASS / PASS / PASS | 0 / 0 / 2 | `h00` focal scan → `h00` focal scan → none |
| random drop | s3 | yes / yes / yes | PASS / PASS / PASS | 0 / 0 / 1 | `h00` probe → `h00` probe → `h00` probe |
| drop movers | | no / no / no | PASS / PASS / PASS | 2 / 0 / 2 | `h00` release → `h00` release → `h00` release (spline accepted) |
| drop non-movers | s1 | no / no / no | PASS / PASS / PASS | 2 / 0 / 2 | `h01` focal scan → `h00` focal scan → none |
| drop non-movers | s2 | yes / yes / yes | **fail** (focal −9.4%) / **fail** (focal −5.1%) / PASS | 0 / 0 / 1 | `h00` probe → `h00` probe → `h00` probe |
| drop non-movers | s3 | no / no / no | PASS / PASS / PASS | 0 / 0 / 2 | `h00` focal scan → none → none |
| swap movers | | no / no / no | PASS / PASS / PASS | 2 / 0 / 2 | none → none → none |
| ungated | | no / no / no | PASS / PASS / PASS | 1 / 0 / 2 | `h00` release → `h00` release → `h00` release (spline accepted) |
| reorder | s1, s2 | no / no / no | PASS / PASS / PASS | 2 / 0 / 2 | `h02` release → none → none (bit-identical) |

Every finite `SeoulBull` candidate post-B: `h00` passes in 13 of 13 runs and `h01` in 13 of 13, released between 338 and 352 px; `h02`, a 3-frame flat-scan window, passes in none. Random drop s1's `h00` releases 338.9 px and passes, but its vote reads 247.0 px and the release is 37% above it, outside the 35% divergence band, so it does not qualify.

`KerryPark480`. The vote is 144.0 px and the equidistant verdict 138.3 px in every run but the ungated file (vote 160.3 px). Every run scans 103.2 to 180.4 px, every `h00` scan peaks at the middle rung (136.4 px), and every `h00` releases between 135.9 and 136.5 px.

| class | run | first candidate changed (pre-A / post-A / post-B) | `h00` posed (pre-A / post-A / post-B) | `h00` against the ground truth (pre-A / post-A / post-B) | `h00` median per-frame centre error, % (pre-A / post-A / post-B) | `h00` maximum per-frame centre error, % (pre-A / post-A / post-B) | complement candidates passing (pre-A / post-A / post-B) | first diverging stage (pre-A → post-A → post-B) |
|---|---|---|---|---|---|---|---|---|
| base | repeat | no / no / no | 28 / 28 / 28 | PASS / PASS / PASS | 0.67 / 0.67 / 0.60 | 1.5 / 1.5 / 2.1 | 0 / 0 / 1 | none → none → none |
| random drop | s1 | no / no / yes | 28 / 28 / 30 | PASS / PASS / PASS | 1.40 / 1.36 / 1.26 | 36.4 / 36.4 / 36.2 ¹ | 1 / 1 / 2 | `h01` posed set → `h01` posed set → `h00` posed set |
| random drop | s2 | yes / yes / yes | 28 / 28 / 29 | PASS / PASS / PASS | 4.22 / 4.22 / 1.65 | 32.2 / 32.2 / 35.8 ¹ | 0 / 0 / 0 | `h00` posed set in all three |
| random drop | s3 | yes / yes / yes | 29 / 29 / 29 | PASS / PASS / PASS | 1.65 / 1.69 / 1.95 | 35.7 / 35.7 / 36.4 ¹ | 1 / 2 / 0 | `h00` posed set in all three |
| drop movers |  | yes / yes / yes | 23 / 23 / 28 | PASS / **fail** (centre 11.9%) / PASS | 3.38 / 11.93 / 0.79 | 38.2 / 36.4 / 2.7 | 1 / 2 / 0 | `h00` posed set in all three |
| drop non-movers | s1 | yes / yes / yes | 15 / 15 / 30 | PASS / PASS / PASS | 4.54 / 4.59 / 0.40 | 27.7 / 27.6 / 1.2 | 2 / 2 / 1 | `h00` posed set in all three |
| drop non-movers | s2 | no / no / no | 28 / 28 / 28 | PASS / PASS / PASS | 1.89 / 1.58 / 1.68 | 35.8 / 35.8 / 35.2 ¹ | 0 / 0 / 0 | `h01` posed set in all three |
| drop non-movers | s3 | yes / yes / yes | 19 / 19 / 26 | **fail** (centre 10.4%) / **fail** (centre 10.6%) / PASS | 10.37 / 10.55 / 4.25 | 35.7 / 35.6 / 38.7 ¹ | 3 / 3 / 1 | `h00` posed set in all three |
| swap movers |  | yes / yes / yes | 28 / 28 / 28 | PASS / PASS / PASS | 2.37 / 0.88 / 0.57 | 34.9 / 10.9 / 1.5 | 0 / 1 / 0 | `h00` posed set in all three |
| ungated |  | yes / yes / yes | 26 / 26 / 26 | PASS / PASS / PASS | 0.50 / 0.56 / 0.39 | 1.6 / 2.1 / 12.8 | 1 / 1 / 2 | `h00` posed set in all three |
| reorder | s1 | no / no / no | 28 / 28 / 28 | PASS / PASS / PASS | 0.67 / 0.67 / 0.60 | 1.5 / 1.5 / 2.1 | 0 / 0 / 1 | `h03` posed set → none → none (bit-identical) |
| reorder | s2 | no / no / no | 28 / 28 / 28 | PASS / PASS / PASS | 0.67 / 0.67 / 0.60 | 1.5 / 1.5 / 2.1 | 1 / 0 / 1 | `h02` probe → none → none (bit-identical) |

The two centre-error columns score each of `h00`'s posed frames against the ground truth after a similarity alignment of its camera centres to the ground truth's, as a percentage of the capture's extent; the median column is the scorer's centre error, which the pass verdict reads. ¹ A pass on the median can hide single misplaced frames. Drop non-movers s3 passes post-B at a 4.25% median, 0.75 points under the 5% bar, with `fisheye_right/frame_16` at 38.7% and `fisheye_left/frame_07` at 32.6%. Random drop s1 carries `fisheye_right/frame_16` at 36% in all three columns, and random drops s2 and s3 and drop non-movers s2 carry the same frame at 32% to 36% in all three; the ungated file's post-B `h00` has one frame at 12.8%, and on the base file no frame is over 2.1%.

Qualified candidates in the base set go from 6 post-A to 8 post-B, and the base set now holds a passing complement candidate, `h03`.

**What changed and what did not.**

1. **The scan.** On `SeoulBull` the vote's movement over the perturbed files (247.0 to 283.0 px) moves the scanned window on one file by one rung and the scan winner on none; `edge_scan` no longer fires, and the base set's two candidates qualify again. Two rules carry this beside the lattice. A peak at the window's top rung is extended past rather than flagged. And the release keeps a step that ties the winner within half a point: the scan's top is flat from 315.6 to 417.4 px, the winner is a rung, and with the earlier rule (keep a step only when it raises the inlier fraction) the release stayed at the 362.9 px rung, 8% over the ground truth, on the three files where the spline release was refused, all three of which then failed. Choosing the rung nearest the vote among all refits within 5 points instead put `h01`'s release at 315.6 px, 3 points under its best rung and 6% under the ground truth, which is why the vote breaks only a half-point tie.
2. **The locked resection.** On `KerryPark480` the images the post-A runs lost now resect: image 31 with 31 survivors on drop movers, read on its final round; image 28 with 12 on drop non-movers s3; and image 6 on drop non-movers s1 with 17 survivors within 8 px after the 16 px retry. Drop non-movers s1 also resects image 8 through a second retry, with 21 survivors within 8 px. The rotation cores of those three files pose 22, 24 and 20 frames, against 17, 9 and 13 post-A and 22 on the base file; their `h00` poses 28, 30 and 26 frames, and all three pass. The base file's core still drops images 20 and 37, and the retry recovers neither.
3. **Choice among seed groups.** On `SeoulBull`, groups 0 to 4 and 12 to 16 both clear the commit bar in the first pass of every file whose `h00` is seeded from 0 to 4, and group 0 to 4 ranks first on reach (71% against 65% on the base file). On `KerryPark480` the first pass is the rotation core, and the choice acts inside the complement passes, where outcomes tied at the 14-frame ceiling are now ordered by reach, kept frames and median residual instead of by try order.
4. **What still changes the first candidate.** Two of the changes are threshold edges: a reading one unit from a hard bar decides which side of it the run falls on.
   - On `SeoulBull`, random drop s3 and drop non-movers s2 still seed `h00` from frames 12 to 16, because group 0 to 4's reach there is 59% at 7 kept frames, one point under the commit bar's 60%. Their `h00` now passes.
   - On `KerryPark480` random drop s1, the rotation core's retry accepts image 20 with exactly 10 of its 62 observations within 8 px, at the floor of 10. The base file's core drops image 20, and one survivor fewer would drop it here too. This run's `h00` poses 30 frames against the base file's 28.

   Both edges are replaced by the rules measured in [Reach and retry floors without a fixed count](#reach-and-retry-floors-without-a-fixed-count-2026-10-10).

   The other `KerryPark480` changes are not at an edge. The first candidate's posed set differs from the base file's on every drop file and on the swapped-mover and ungated files: the rotation core's resections succeed on a different set of skeleton images (drop non-movers s1 also resects image 20, with 14 survivors at the ordinary gate), and the widen admits a different frame or two after it. Every one of those `h00` passes against the ground truth on its median centre error; footnote ¹ under the `KerryPark480` table names the single frames that do not.

**What this decides.**

- **Neither base `h00` regresses.** `SeoulBull`'s base `h00` is seeded from frames 0 to 4, poses 8 frames, releases 338.9 px and passes, with no `edge_scan`; `KerryPark480`'s is the rotation core's, poses 28 frames, releases 136.1 px and passes.
- **No perturbed file's first candidate fails its ground truth.** Over the 22 perturbed files `h00` fails on none, against 2 pre-A and 3 post-A.
- **The first candidate still changes on 10 of the 22 files** (2 on `SeoulBull`, 8 on `KerryPark480`), against 9 pre-A and 9 post-A, and 14 of the 22 runs differ from their base, against 21 pre-A and 16 post-A. Dropping 0.3% of the members still changes which skeleton images resect and which frames the widen admits on `KerryPark480`, and still moves one `SeoulBull` group across the 60% reach floor. None of these changes follows a RANSAC draw, a member or try order, or a vote-centred grid. Two of them are threshold edges (item 4): `SeoulBull`'s reach at 59% against the 60% bar, and `KerryPark480` random drop s1's retry at exactly the floor of 10 survivors. No further change is made for them: the reach floor, the resection floor and the widen gate read the evidence, and in this suite the first candidate's ground-truth verdict, read on the median centre error, does not depend on them.
- **The cost.** Finishing every seed group and the scan's extension rungs add no measurable wall time on these captures: a `SeoulBull` run takes 8 to 11 s and a `KerryPark480` run 44 to 64 s, against 10 to 20 s and 51 to 110 s for the same files post-A, on the same machine with other work running beside both. A copy of `fleetws` seeds in 23.7 s and a copy of `MurdoSmallAntiqueCat` in 36.6 s, against 23.2 s and 35.9 s for the same workspaces in the 2026-10-07 fleet run.

**The base files on the resection's extra solve.** After the runs above, the resection kernel gained two rules ([rotation-locked-resection.md](rotation-locked-resection.md#mechanism)): a trim round that keeps fewer than two observations fails, and when three rounds end with the kept set still changing, the translation is solved once more over the final kept set. The two base files were re-run on that kernel; the 22 perturbed files were not.

- `SeoulBull`'s product is bit-identical to the post-B base run.
- On `KerryPark480`, image 31's resection keeps the same 31 of 71 observations but does not stabilise in three rounds, so its returned translation moves. Image 6 then fails at 8 px and resects through the retry with 15 survivors, and image 20, which the post-B base run drops, resects through the retry with exactly 10 of 62 observations within 8 px, at the floor of 10. The rotation core poses 23 frames against 22, and `h00` 29 against 28. `h00` releases 136.2 px against 136.1 px, with a median rotation error of 0.42° in both and a median centre error of 0.53% against 0.60%, and passes; its worst frame, `fisheye_right/frame_14`, is at 11.3% where the post-B run's worst was at 2.1%. Two complement candidates, `h05` and `h07`, now pose 2 frames and do not qualify, so the base set's qualified candidates go from 8 to 6.

## Pick against the ground-truth captures (2026-10-09)

**Question.** The three sections above measured the pick-stability changes on two captures. Across all eight captures with an approved ground truth, does the seed's pick (`ladder_first`) agree with the ground truth more often, less often or as often with those changes as without them? The draft [seed-photometric-candidate-score.md](../../drafts/seed-photometric-candidate-score.md) quotes 4 of 8 for 2026-10-07.

**Method.**

- **Captures.** The seven approved entries of `C:/DataSets/workspace-prep/approved-gts.tsv` (`MurdoSmallAntiqueCat`, `DnDTabletop`, `OmniHilltop`, `fleetws`, `KerryPark360`, `OmniTemple1`, `KerryPark480`) and `SeoulBull`. `KerryPark480` and `SeoulBull` are scored against the checked-in `kerry_park_ground_truth.sfmr` and `seoul_bull_sculpture_ground_truth.sfmr`, the others against their approved files.
- **Files.** For each capture, a workspace copy in scratch held `.sfm-workspace.json`, `rig_config.json` where the capture has one, the capture's `*-clusters.matches` file, and only the images that file names, with their `.sift` files; no fleet workspace was written. `sfm cluster-patches --piecewise` at its other defaults (patch size 12, the gate at the refined shape, at most 8 capped cells) wrote one file per capture, and both seed runs of a capture read that same file. Kept members: 620,044 (`MurdoSmallAntiqueCat`), 1,370,494 (`DnDTabletop`), 506,437 (`OmniHilltop`), 66,003 (`fleetws`), 39,567 (`KerryPark360`, 82 images), 155,936 (`OmniTemple1`), 15,609 (`KerryPark480`) and 2,820 (`SeoulBull`). The last two are the kept counts of the base files of the sections above, and the after runs reproduce those base runs: `SeoulBull`'s `h00` releases 338.9 px, and `KerryPark480`'s poses 29 frames at 0.42° and 0.53% with its worst frame at 11.3%, as in [the base files on the resection's extra solve](#pick-stability-after-milestone-b-2026-10-09).
- **Code.** *Before* is `scripts/exp_fast_seed.py` at `25aa647a`, the commit before the changes, run from a git worktree. *After* is the same script at `0de454aa`, which carries the changes of `2da0e7bb`, `2ea211d8` and `0de454aa`.
- **The extension.** Both script versions import the one installed `sfmtool._sfmtool`, built from `0de454aa`. Between the two commits the extension gains a `draws` argument on `focal_vote` and `estimate_intrinsics` whose default of 1 is the single-draw kernel bit for bit, and the before script passes none, so the vote of the before runs is the pre-change vote. The extension also changes `resect_translation`: its survivor floor is read on the final kept set, a round keeping fewer than two observations fails, and a trim that has not settled is solved once more over its final set ([rotation-locked-resection.md](rotation-locked-resection.md#mechanism)). The before runs get that kernel without the 16 px retry the after script adds. To measure this one confound, the extension was also built from `25aa647a` into a separate target directory and imported ahead of the installed one, and the before script was run a second time on it (*before, own extension*).
- **Seed.** `pixi run -e dev python <script> <workspace copy>`, with `SFMTOOL_RELAX=0` and `SFMTOOL_SEED_RUNG1=3000`, with `SFMTOOL_SEED_EVAL`, `SFMTOOL_PINHOLE_RAW_VOTE` and `SFMTOOL_VOTE_DRAWS` unset, and with `SFMTOOL_SEED_EVO_DUMP`, `SFMTOOL_STAGE_DUMPS` and `SFMTOOL_RESECT_TRACE` set. Three seed runs ran at a time.
- **Scoring.** Every finite candidate was scored as in [Seed stage on the ground-truth entries](../patch/cluster-patch-refinement-measurements.md#seed-stage-on-the-ground-truth-entries): rotation error after a best-fit rotation, centre error after a similarity alignment of the camera centres (`sfmtool._sfmtool.analysis.estimate_alignment`) as a percentage of the ground truth's camera extent, and the equivalent focal over the ground truth's observed radii. A candidate passes with a median rotation error under 1°, a median centre error under 5% and an equivalent-focal error under 5%. The pick is the release file of the `ladder_first` candidate. A pick that poses no image of the ground truth does not agree with it.
- **Machine.** Windows 11, Intel Core i9-14900HX (32 logical processors), 64 GB RAM.

**Result: the pick agrees with the ground truth on 8 of 8 captures after the changes, against 4 of 8 before them, and 5 of 8 with the before scripts on their own extension.**

| capture | pick (before → after) | pick against the ground truth (before → after) | qualified (before → after) | finite candidates passing, of 8 (before → after) | `h00` posed (before → after) | `h00` median rotation, ° (before → after) | `h00` median / max centre error, % (before → after) | `h00` focal error, % (before → after) | wall time, s (before → after) |
|---|---|---|---|---|---|---|---|---|---|
| `MurdoSmallAntiqueCat` | `h00` → `h00` | no ground-truth image → PASS | 0 → 0 | 4 → 3 | 14 → 14 | – → 0.23 | – → 0.11 / 0.23 | – → −1.2 | 62.6 → 59.6 |
| `DnDTabletop` | `h00` → `h00` | **fail** (focal +5.8%) → PASS | 0 → 0 | 4 → 7 | 14 → 14 | 0.42 → 0.24 | 0.12 / 0.23 → 0.17 / 0.47 | +5.8 → −1.3 | 108.1 → 100.0 |
| `OmniHilltop` | `h00` → `h00` | PASS → PASS | 0 → 0 | 6 → 5 | 14 → 14 | 0.32 → 0.33 | 1.16 / 6.67 → 1.16 / 6.30 | +0.9 → +0.8 | 83.8 → 112.2 |
| `fleetws` | `h03` → `h00` | PASS → PASS | 3 → 0 | 8 → 6 | 14 → 13 | 0.28 → 0.30 | 0.74 / 1.42 → 0.57 / 1.90 | +1.9 → +3.6 | 50.0 → 38.1 |
| `KerryPark360` | `h01` → `h01` | **fail** (rotation 20.6°, focal +247%) → PASS | 1 → 3 | 0 → 5 | 14 → 12 | 29.38 → 0.16 | 3.90 / 12.96 → 0.04 / 0.14 | +262.4 → +0.1 | 44.2 → 78.2 |
| `OmniTemple1` | `h00` → `h00` | PASS → PASS | 7 → 8 | 2 → 3 | 14 → 14 | 0.30 → 0.29 | 4.42 / 23.02 → 4.38 / 23.20 | −0.9 → −1.1 | 73.3 → 78.4 |
| `KerryPark480` | `h00` → `h00` | **fail** (rotation 1.15°) ¹ → PASS | 8 → 6 | 2 → 1 | 17 → 29 | 1.15 → 0.42 | 1.64 / 12.73 → 0.53 / 11.29 | −0.0 → +0.0 | 44.1 → 48.3 |
| `SeoulBull` | `h00` → `h00` | PASS → PASS | 2 → 2 | 1 → 2 | 8 → 8 | 0.96 → 0.96 | 0.19 / 0.37 → 0.19 / 0.37 | +0.8 → +0.8 | 8.7 → 10.7 |

*Qualified* counts the qualified candidates among all 17 committed (7 on `SeoulBull`), rotation-only ones included. *Finite candidates passing* counts release files; a `-spline-refused` variant is not counted. `fleetws`'s pick before is `h03`, which passes at 0.25°, 0.61% and +2.0%; `KerryPark360`'s pick `h01` passes after at 0.89°, 0.52% and −0.7%. Every other pick is `h00`.

¹ With the before scripts on their own extension, `KerryPark480`'s `h00` poses 28 frames and passes (0.43°, 0.67% median and 1.54% maximum centre error, −0.0% focal), with 7 qualified candidates and 1 passing; that run takes 46.8 s. On the other seven captures the two before runs commit the same 17 candidates with the same focals, posed counts, flags and qualification, and take 46.8, 101.0, 79.5, 47.5, 41.6, 63.2 and 8.3 s in table order. The confound therefore moves one capture: the before column's 4 of 8 is 5 of 8 on the extension the before scripts were written for.

**Which captures moved and why.**

1. **`MurdoSmallAntiqueCat`: choice among seed groups.** Every seed group of the first attempt starves the widen, so the attempt commits a deferred outcome. Before, the outcome kept is the first tried among those with the most kept frames (14): one posing frames 1051 to 1261, at a capture-level reach of 4%. Those frames lie in the 24-frame stretch from 961 to 1306 that the ground truth leaves out, so the pick cannot be scored and counts as not agreeing. After, the outcomes are ordered by reach first, and the attempt commits one at 9% reach whose `h00` passes. The vote reads 2659.4 and 2659.3 px, so it plays no part.
2. **`DnDTabletop`: choice among seed groups, then the scan.** Before, the single-draw vote reads 2996.4 px and the first-tried deferred outcome (reach 10%) is committed. Its refit band holds 3962.7 px at 90.9% and the vote's 2996.4 px at 89.4%, the vote's point wins, and the release leaves the scan basin and keeps 2996.4 px, 5.8% over the ground truth. After, the vote over five draws reads 2922.1 px and the outcome at 13% reach is committed, which poses other frames. Its lattice window from 2195.5 to 3840.0 px peaks at the 2903.6 px rung, the release walks to 2828.3 px, and the spline rung to 2773.9 px, 1.3% under the ground truth.
3. **`KerryPark360`: the vote's draws decide the camera model.** The camera-model arbitration runs when the pinhole vote's pool holds at most 9 votes, among other triggers ([estimate-intrinsics.md](estimate-intrinsics.md)). Before, one draw per pair puts 13 votes in the pool at a log-focal IQR of 0.015, the vote stands at 434.0 px, and the capture is seeded as a pinhole: every finite candidate has a median rotation error over 6° and a focal more than 200% over the ground truth's equivalent focal. After, a pair votes only when more than half of its five draws give a focal, the pool holds 4 votes, `thin_pool` escalates to the camera-model columns, and the arbitration routes the capture to the equidistant model at 276.6 px. On the cascade file of the 2026-10-07 fleet run the single draw gave 5 votes and the same fisheye routing, so the piecewise file moved the single-draw pool across the cut.
4. **`KerryPark480`: the confound, not the changes.** On the extension the before scripts were written for, the rotation core poses 22 frames and `h00` passes with 28 posed. On the current extension, image 31's trim does not settle and is solved once more over its final set, image 6, which the after script recovers through its 16 px retry, does not resect, the rotation core poses 11 frames, and `h00` poses 17 and fails on rotation. After, the core poses 23 frames and `h00` 29, as in the section above.
5. **The captures that did not move.** `OmniHilltop`, `OmniTemple1` and `SeoulBull` pick an `h00` that poses the same images before and after, and its median errors differ by at most 0.01° and 0.04 points. `fleetws` picks `h03` before, the first qualified candidate; after, no candidate qualifies, the rank falls back to `h00`, and both pass.

**What this decides.**

- **The changes help.** The pick agrees with the ground truth on 8 of 8 captures, against 4 of 8 before them on the same files and the same extension, and 5 of 8 with the before scripts on their own extension. No capture moves from a passing pick to a failing one. Three captures move to a passing pick through the changes themselves: `MurdoSmallAntiqueCat` through the choice among seed groups by reach, `DnDTabletop` through that choice and the lattice scan, and `KerryPark360` through the vote over five draws. The fourth, `KerryPark480`, also passes before once the before scripts run on their own extension.
- **The 2026-10-07 figure is not this baseline.** Scored the same way, the 2026-10-07 fleet run's picks pass on 5 of its 7 entries (`MurdoSmallAntiqueCat`'s pick poses images of the same stretch the ground truth leaves out, and `KerryPark480`'s fails at a 14.9% centre error), and `SeoulBull`'s pick passed on its cascade file that day, so that run scores 6 of 8. It read each workspace's cascade file with the code of that day. The before column here reads the piecewise files at the current defaults, and it differs from that run on `DnDTabletop`, `KerryPark360` and `KerryPark480`.
- **The margins.** `SeoulBull`'s pick passes at a median rotation error of 0.96°, 0.04° under the bar, before and after; `OmniTemple1`'s at a median centre error of 4.38%, with a worst frame at 23%; `KerryPark480`'s with a worst frame at 11.3%. More finite candidates pass after on four captures and fewer on four; over the eight captures, 27 pass before and 32 after.
- **The cost.** Summed over the eight captures, the seed takes 475 s before and 526 s after, with three runs at a time (435 s for the before scripts on their own extension). `KerryPark360` takes 78 s after against 44 s before because it now runs the fisheye seed, and `OmniHilltop` 112 s against 84 s. On the other six captures the after run is faster, or slower by at most 10%, except `SeoulBull`, at 10.7 s against 8.7 s.

## Reach and retry floors without a fixed count (2026-10-10)

**Question.** The [section after milestone B](#pick-stability-after-milestone-b-2026-10-09) left two threshold edges: qualification's 60% reach bar, which `SeoulBull`'s second candidate misses at 59% on two perturbed files, and the rotation core's 16 px retry, which accepts `KerryPark480`'s image 20 with exactly 10 of its 62 observations within 8 px, at the floor of 10. With qualification no longer reading reach, and the retry judged on a floor of a tenth of the observations the image offers (never fewer than 4), does the pick still agree with the ground truth on the eight captures, and does it stay put across the perturbed files?

**Method.**

- **Code.** Branch `bootstrap-core-migration`. *Before* (`stab0`) is `scripts/exp_fast_seed.py` at `93a277d9`; *after* (`stab1`) is that script with the two rules of [seed-hypothesis-loop.md](seed-hypothesis-loop.md#rank) and [rotation-locked-resection.md](rotation-locked-resection.md#callers). Both versions import one extension built from `93a277d9`, and each run read a frozen copy of its scripts.
- **The retry floor.** Before choosing it, every rotation-locked resection of the rotation core was dumped on `KerryPark480`'s base file and on 9 of its perturbed files, and each was solved again at 8 px and at 16 px with a floor of 2. Of the retries, those whose answer lies far outside the core's own error before adjustment (over 70% of the capture's extent, against a median of 10 to 16% for every accepted image) or that the old rule refused kept 1 to 3 observations within 8 px, 2 to 6% of the observations offered; those that recover an image kept 10 to 23, 14 to 33% of the observations offered. Image 20 of the base file, accepted with 10 of 62, sits at 0.53% of the extent in the released `h00`. The new floor needs 7 of image 20's 62 observations.
- **Files and seed runs.** The eight-capture files and workspace copies of [Pick against the ground-truth captures](#pick-against-the-ground-truth-captures-2026-10-09), with its seed command, environment, scorer and pass bar; the 13 files per capture of the [perturbation suite](#pick-stability-under-small-changes-to-the-cluster-file-2026-10-09). Three seed runs ran at a time, on the machine of that section.

**Result: the pick passes on 8 of 8 captures before and after; the committed candidates are the same on every capture and every perturbed file, and only their qualification changes.**

| capture | pick (before → after) | against the ground truth (before → after) | pick median rotation, ° (before → after) | pick median / max centre error, % (before → after) | pick focal error, % (before → after) | pick reach, % (before → after) | qualified (before → after) | retry survivors / offered | wall time, s (before → after) |
|---|---|---|---|---|---|---|---|---|---|
| `MurdoSmallAntiqueCat` | `h00` → `h00` | PASS → PASS | 0.23 → 0.23 | 0.11 / 0.2 → 0.11 / 0.2 | −1.2 → −1.2 | 9 → 9 | 0 → 5 | – | 43.0 → 40.2 |
| `DnDTabletop` | `h00` → `h00` | PASS → PASS | 0.24 → 0.24 | 0.17 / 0.5 → 0.17 / 0.5 | −1.3 → −1.3 | 13 → 13 | 0 → 7 | – | 87.2 → 82.2 |
| `OmniHilltop` | `h00` → `h00` | PASS → PASS | 0.33 → 0.33 | 1.16 / 6.3 → 1.16 / 6.3 | +0.8 → +0.8 | 42 → 42 | 0 → 8 | – | 87.1 → 79.6 |
| `fleetws` | `h00` → `h00` | PASS → PASS | 0.30 → 0.30 | 0.57 / 1.9 → 0.57 / 1.9 | +3.6 → +3.6 | 55 → 55 | 0 → 4 | – | 31.5 → 28.9 |
| `KerryPark360` | `h01` → `h00` | PASS → PASS | 0.89 → 0.16 | 0.52 / 1.3 → 0.04 / 0.1 | −0.7 → +0.1 | 67 → 48 | 3 → 7 | – | 58.6 → 55.2 |
| `OmniTemple1` | `h00` → `h00` | PASS → PASS | 0.29 → 0.29 | 4.38 / 23.2 → 4.38 / 23.2 | −1.1 → −1.1 | 75 → 75 | 8 → 8 | – | 66.8 → 64.8 |
| `KerryPark480` | `h00` → `h00` | PASS → PASS | 0.42 → 0.42 | 0.53 / 11.3 → 0.53 / 11.3 | +0.0 → +0.0 | 96 → 96 | 6 → 6 | 15 / 52 and 10 / 62 (floor 10 → floors 6 and 7) | 39.1 → 36.3 |
| `SeoulBull` | `h00` → `h00` | PASS → PASS | 0.96 → 0.96 | 0.19 / 0.4 → 0.19 / 0.4 | +0.8 → +0.8 | 71 → 71 | 2 → 2 | – | 10.2 → 8.6 |

*Qualified* counts all 17 committed candidates (7 on `SeoulBull`). The candidates' focals, posed counts, reach and flags are identical before and after on all eight captures. The retry runs only in the fisheye rotation core, which on these captures is `KerryPark480`'s alone; both of its retries accept before and after.

**What changed.**

1. **Qualification.** On `MurdoSmallAntiqueCat` (373 images), `DnDTabletop` (337), `OmniHilltop` (156) and `fleetws` (62) no candidate reached 60% of the capture before, so none qualified and the rank fell back to `h00`; now the candidates with a posed count and a scan spread at the bar, and no blocking flag, qualify, and `h00` is among them on each. On `KerryPark360`, `h00` (12 posed, reach 48%) qualifies and becomes the pick in place of `h01` (8 posed, reach 67%), with a lower rotation, centre and focal error.
2. **Perturbation suite.** The pick is `h00` on all 26 runs in both versions, and every run commits the same candidates before and after. On `SeoulBull` random drop s3 and drop non-movers s2, `h01`, seeded from frames 0 to 4 with 7 kept frames at 59% reach, now qualifies, so 2 candidates qualify where 1 did. `h00` is seeded from frames 12 to 16 on those two files in both versions: group 0 to 4 loses a frame and its exploration reach falls to 59%, under group 12 to 16's 65%, and the outcome order ranks group 12 to 16 first whether or not the commit bar refuses the 59% outcome. On `KerryPark480` the rotation core of the first pass accepts the same retries in both versions on all 13 files, with 10 to 23 survivors against floors of 6 to 8. On random drop s2 the retry also accepts, in the rotation cores of complement passes 1 to 3, an image with 9 of 15 observations within 8 px, which the floor of 10 refused; the candidates those passes commit are unchanged.
3. **Not changed by the rules.** The first candidate still changes against the base file on 2 `SeoulBull` files and 8 `KerryPark480` files, in both versions. On `KerryPark480` drop non-movers s2, `h00` fails the ground truth in both versions, at a median centre error of 5.99%, rotation 0.91° and focal +0.4%; in the [section after milestone B](#pick-stability-after-milestone-b-2026-10-09) the same file's `h00` passed at 1.68%. Every other `h00` on the 26 files passes.

   No script change moves that file. Its post-B run predates the resection kernel's extra solve ([rotation-locked-resection.md](rotation-locked-resection.md#mechanism)), in which a trim whose kept set still changes after three rounds is solved once more over its final kept set; the post-B section re-ran only the base files on that kernel. Run on the old and the current kernel, the file's logs first differ at the rotation core's fourth resection, image 31 (`fisheye_right/frame_08`): it keeps the same 30 of 69 observations, and its residual p50 / p90 moves from 2.51 / 30.85 px to 2.15 / 29.87 px. Every later resection moves a little (image 32 keeps 22 observations against 24, image 26 33 against 38). The posed sets at the probe, the widen and the verify are the same (22 frames in the core, 28 after the widen), as are the seed group, the retries and failures and the scan winner of 136.4 px; the release reads 135.9 px against 136.4 px. The error grows at each later stage:

   | stage | median rotation, ° (old → current kernel) | median centre error, % (old → current kernel) |
   |---|---|---|
   | rotation core | 1.83 → 1.83 | 10.40 → 10.77 |
   | after the widen | 1.40 → 1.50 | 8.42 → 12.39 |
   | before the spline | 0.93 → 1.27 | 2.58 → 5.59 |
   | `h00` | 0.57 → 0.91 | 1.68 → 5.99 |

   Nearly every frame of `h00` is 2 to 13 points worse (`fisheye_right/frame_14` 0.49% → 13.62%); `fisheye_right/frame_16` is the same outlier, at 35.15% → 31.09%. Over the 13 `KerryPark480` files the current kernel lowers `h00`'s median centre error on 10 (the base file and its three copies 0.60% → 0.53%, random drop s1 1.26% → 1.20%, s2 1.65% → 1.17%, s3 1.95% → 1.23%, drop movers 0.79% → 0.43%, drop non-movers s1 0.40% → 0.36%, s3 4.25% → 1.56%) and raises it on 2 (ungated 0.39% → 0.86%, drop non-movers s2 1.68% → 5.99%); the base file's worst frame rises from 2.1% to 11.3%. No reading here sits at a tie or a threshold. The 22-frame fisheye core starts about 10% off, and one resection whose trim has not settled decides which shape the later adjustments settle into.

**Remaining edges.**

- The exploration bar of 60% reach that decides whether an attempt's outcome commits and whether the ladder stops early: `SeoulBull`'s first complement pass reads 59% and `KerryPark480`'s 58%. Under it an outcome is still committed as the attempt's fallback; the reading decides how far the pass explores.
- The ordinary resection floor of 10 on the first 8 px solve: `KerryPark480`'s image 8 resects with exactly 10 of 73 on the base file. One survivor fewer sends it to the retry, which keeps 18 observations within 8 px in an offline solve, over that image's retry floor of 8.
- `KerryPark480` drop non-movers s2, whose `h00` fails at a 5.99% median centre error on the current resection kernel and passed at 1.68% on the one before it (item 3), is a margin like drop non-movers s3 in the [section after milestone B](#pick-stability-after-milestone-b-2026-10-09), which passed there at 4.25%. What it depends on is the rotation core's accuracy on fisheye captures: the core's median centre error is about 10%, and its resections can end three trim rounds with the kept set still changing.
- The gauge pair's parallax floor of 1.0° (`KerryPark480` pair (0, 1) at 1.48° or 0.69 to 0.71°), unchanged since [the first section](#pick-stability-under-small-changes-to-the-cluster-file-2026-10-09).

## Scan and release over every observation (2026-12-22)

**Question.** With the focal scan's readings and the release rounds run as the adjustment in passes at its defaults, the first qualified candidate's focal was short of the reference by more than 5% on 11 of 31 captures with an unapproved reference, against 4 with the pixel trim schedule the passes replaced, and long by more than 5% on none, against 3. Which part of the passes moves it, and does a scan fitted to and counted over every observation remove it?

**Method.** The seed ran on five captures with every call of the scan and of the release recorded (arguments and results). Each capture's first eight coarse scans, each a seed window of 13 or 14 posed images and about 2500 to 3400 observations, were then replayed offline from the recorded poses through the extension, the refit, the winner and the three release rounds, under settings of the passes. The focal error is against the focal of the capture's reference reconstruction. *Decisions on* is the passes at their defaults. *Solves only* is the passes with the stuck class, the mismatch test, the track test and the consensus start off, so each pass measures the noise level and solves at the passes' loss scale and guard, and nothing is set aside between solves; the guard, 20 noise levels of the adjustment's own state, still leaves an observation out of one solve. The replays did not run the passes without the guard. The other rows turn one decision back on.

**What the decisions do to a reading.** On the first candidate of `20240618_001255975~2`, whose reference focal is near the 6716 px rung, the five rungs from 4416 to 7724 px end with decisions on at noise levels of 0.317, 0.260, 0.252, 0.202 and 0.195 px, with 1346, 982, 1016, 1265 and 1243 of 2781 adjusted observations set aside as mismatches or with their point, and inlier fractions of 53.8, 59.5, 59.3, 55.9 and 56.9%. The rungs that fit their consensus most tightly set aside the most and count the fewest. Of the observations set aside as mismatches, 8 to 22 per rung are within 2 px at the adjusted state: once set aside they no longer hold the poses, so counting them again at the final state does not restore the ranking (57.1, 63.3, 63.5, 61.3, 61.4% with the set-aside points triangulated again). Solves only gives 55.5, 72.5, 73.4, 66.0, 59.1% on the first scan of `20240915_071403318`, whose reference is between the second and third rungs, where decisions on gives 45.6, 35.6, 35.2, 29.0, 23.4%.

**Replay, focal error of the state the release keeps, %.**

| capture | first candidate, decisions on → solves only | median of the absolute error over 8 scans, decisions on → solves only | with the consensus start / mismatch test / track test on |
|---|---|---|---|
| `20240915_071403318` | −20.2 → −2.3 | 8.2 → 2.3 | 3.9 / 2.8 / 1.9 |
| `MossyRailing` | −18.2 → −4.5 | 5.9 → 6.2 | 7.0 / 7.1 / 6.5 |
| `MurdoSmallAntiqueCat` (7 scans) | −8.2 → −4.1 | 8.2 → 5.6 | 7.9 / 5.1 / 7.0 |
| `20240618_001255975~2` | −25.8 → −1.8 | 14.6 → 17.0 | 14.6 / 13.8 / 15.3 |
| `20240906_081206935` | −2.1 → +1.9 | 8.4 → 1.9 | 4.2 / 10.0 / 1.8 |

The stuck class changes no figure. With decisions on in the release, a round's fraction is often under the winner's by more than the tie, so the release keeps the scan's rung: on the second candidate of `20240915_071403318` the winner reads 63.9% and three rounds that move the focal from 2904 to 2732 px, towards the reference, read 59.2, 56.2 and 54.4%. With solves only for the scan and decisions on for the release, the median absolute error on that capture is 5.6%, against 2.3% with solves only for both. On `20240618_001255975~2`, three of the eight scans run to the top of the extended window under solves only (+72%); their coarse spreads are 3 to 5 points, so they carry the `flat_scan` or `edge_scan` flag and do not qualify.

**Seed runs.** The whole seed on eleven captures, with the trim schedule (*schedule*), with the scan and release in passes with decisions on (*decisions on*) and with solves only (*solves only*). A candidate passes within 1° of median rotation, 5% of the extent in median centre and 5% in focal of the reference. *Approved* marks a reference a person approved.

| capture | candidates passing, schedule / decisions on / solves only | pick, schedule | pick, decisions on | pick, solves only |
|---|---|---|---|---|
| `20240915_071403318` | 12 / 15 / 18 of 49 | pass, +2.4% | fail, 5.75°, −20.5% | pass, +0.5% |
| `20240618_001255975~2` | 5 / 4 / 5 of 46 or 47 | fail, 4.36°, −6.3% | fail, −26.0% | pass, −2.1% |
| `MossyRailing` | 17 / 7 / 8 of 49 | pass, −2.2% | fail, −15.0% | pass, −1.1% |
| `20240906_081206935` | 20 / 13 / 17 of 49 | pass, +1.7% | fail, −6.8% | pass, +0.1% |
| `20250712_204251146` | 20 / 15 / 15 of 44 or 45 | fail, 4.05°, +8.4% | fail, −14.6% | fail, −9.0% |
| `MurdoSmallAntiqueCat` (approved) | 6 / 9 / 12 of 44 or 45 | pass, −1.0% | fail, −6.2% | pass, −3.3% |
| `SeoulBull` (approved) | 3 / 2 / 3 of 7 | pass, +4.5% | pass, +2.5% | pass, +2.3% |
| `KerryPark480` (approved) | 7 / 4 / 2 of 17 or 19 | fail, 1.09°, centre 12.7%, −0.1% | fail, 2.83°, centre 16.4%, −6.9% | fail, centre 19.4%, +0.2% |
| `fleetws` (approved) | 12 / 11 / 12 of 16 or 17 | pass, +3.7% | fail, 1.04°, +1.6% | pass, +1.2% |
| `DnDTabletop` (approved) | 8 / 12 / 11 of 46 or 47 | fail, +8.2% | pass, +1.5% | fail, +12.4% |
| `OmniHilltop` (approved) | 23 / 23 / 24 of 40 or 41 | fail, 1.56° | pass, +1.4% | pass, +1.1% |

**What changed.** The pick passes on 8 of the 11 with solves only, on 3 with decisions on and on 6 with the schedule.

**Remaining edges.**

- `DnDTabletop`: the first candidate passes at −2.6% in focal with solves only, but its coarse scan spreads 2.7 points, so it is `flat_scan` and does not qualify, as with the schedule; the pick is the second candidate, whose scan reads 85.2, 86.0 and 84.9% at 2904, 3339 and 3840 px around a reference near 2830 px. With decisions on the first candidate's scan spread 6.3 points and it qualified.
- `KerryPark480`: no pick is within the centre bar under any of the three, and 2 candidates pass with solves only against 4 with decisions on and 7 with the schedule. Its seed starts from the rotation core, whose settling adjustment still runs in passes.
- `20250712_204251146`: the pick is 9.0% short with solves only.
- The spline rung and the pool's release still run in passes with decisions on.
- Each solve's guard and loss scale are still read in the noise level of the adjustment's own state. The guard is measured in the [next section](#the-guard-the-whole-fleet-and-the-flat-scan-bar-2026-12-22).

## The guard, the whole fleet and the flat-scan bar (2026-12-22)

**Questions.** With the scan and release run as the passes' solves with no decision between them ([the section above](#scan-and-release-over-every-observation-2026-12-22)): should each solve's guard be off as well; what does the whole fleet show; and does the flat-scan bar of 5 points still mean what it did?

**The guard.** The replay of the section above, with the guard on (as the scripts run), with the guard off (`guard_sigmas` infinite, the loss scales as they are), and as one plain solve (one pass, no guard). Focal error of the state the release keeps, %.

| capture | first candidate, guard on / guard off / plain solve | median of the absolute error over 8 scans, guard on / guard off / plain solve |
|---|---|---|
| `20240915_071403318` | −2.3 / −2.4 / −2.7 | 2.3 / 3.7 / 6.6 |
| `MossyRailing` | −4.5 / −4.5 / −4.4 | 6.2 / 6.5 / 6.5 |
| `MurdoSmallAntiqueCat` (7 scans) | −4.1 / −3.5 / −5.7 | 5.6 / 4.5 / 5.7 |
| `20240618_001255975~2` | −1.8 / −1.8 / −14.6 | 17.0 / 20.2 / 20.2 |
| `20240906_081206935` | +1.9 / +1.3 / −14.8 | 1.9 / 3.6 / 14.4 |

The guard on is closer on four of the five. With it off some readings do not converge within their 25 iterations and count a small share of what their neighbours do: the first scan of `20240915_071403318` reads 39.9, 72.8, 73.4, 22.3 and 55.7% over its five rungs with the guard off and 55.5, 72.5, 73.4, 66.0 and 59.1% with it on, and its third scan reads 5.1% at the top rung against 56.4%. Such a reading raises the scan's spread (51 and 79 points against 18 and 28) without the geometry observing the focal any better. The exception, `MurdoSmallAntiqueCat`, is one scan of a 10-image window that counts 9 to 13% of its observations at every rung: with the guard on its release keeps a rung 39.6% long, with it off a state 1.0% long. The scripts keep the guard on.

**The whole fleet.** 43 captures, 39 of them with a reference, run with the schedule, with decisions on and with solves only (guard on).

| | schedule | decisions on | solves only |
|---|---|---|---|
| picks passing, 31 captures with an unapproved reference | 14 | 14 | 19 |
| of those, picks more than 5% short / long in focal | 4 / 3 | 11 / 0 | 5 / 0 |
| picks passing, 8 captures with an approved reference | 5 | 5 | 5 |
| candidates passing, all 39 | 528 | 554 | 572 |
| seed time, all 43, minutes | 187 | 104 | 94 |

Three picks are worse with solves only than under both of the others.

- `20250907_000422554` (pick passed at +0.1% and −0.8%; now 1.80° and −16.4%). The first candidate's refits read 83.4% at the 627.7 px rung and 83.0% at 721.8 px, within the half-point tie, and the vote, 643.2 px against a reference near 750 px, takes the lower rung. The release walks from it to 746 px in one round, which is more than 15% from the winner, so the rung is kept. With the schedule and with decisions on the 721.8 px rung led by more than the tie (85.0 against 71.4%, and 84.1 against 83.2%). A basin that spans every tied rung would keep this walk, and was replayed on the 39 recorded scans: it changes one of them, the first candidate of `20240618_001255975~2`, whose three tied rungs let the release walk from 6716 px (−1.8%) to 7878 px (+15.2%) with a rising fraction, the upward escape the basin is there to stop. The scripts keep the basin of the winner.
- `OmniTemple1` (approved; pick's median centre error 2.2% and 3.6%; now 5.8% against the 5% bar). The pick is the same 10-image window as with decisions on, and the two runs are identical through the widen, where the window is at 1.99°, 6.5% in centre and −10.5% in focal. After the scan and release it is at 1.33°, 4.2% and −5.1% with decisions on and at 0.82°, 5.3% and −0.5% with solves only; after the spline rung at 0.91°, 3.6% and −2.1% against 0.82°, 5.8% and +0.9%. Its largest centre error is 13.0% against 9.7%. Rotation and focal are closer with solves only and the median centre is on the other side of the bar. One adjustment in passes at the kept focal after the release leaves it at 5.5%.
- `DnDTabletop` (approved; pick passed with decisions on): the flat-scan bar, below.

**The flat-scan bar.** A candidate whose coarse scan spreads under 5 points between its best and worst rung is `flat_scan` and does not qualify. The spread of the committed finite candidates that could be scored, by run:

| | candidates | spread, points, at the 10th / 25th / 50th / 75th / 90th percentile |
|---|---|---|
| schedule | 287 | 2.7 / 11.4 / 24.8 / 36.1 / 48.6 |
| decisions on | 285 | 2.8 / 7.7 / 17.1 / 29.8 / 39.0 |
| solves only | 285 | 3.3 / 10.4 / 23.5 / 37.5 / 46.5 |

With solves only the spread is on the schedule's scale again, the scale the bar was set on; decisions on compressed it, because each focal set aside what disagreed with it. `DnDTabletop`'s first candidate spreads 2.7 points with solves only, was `flat_scan` with the schedule too, and spread 6.3 points with decisions on.

The bar does not separate candidates by quality in any run. With solves only, 15 of the 38 candidates under 5 points pass (39%) and 143 of the 247 at or over it (58%); between 5 and 10 points 13 of 30 pass. There is no gap in the distribution near 5 points.

The counting noise of a spread is far under the bar. Over the 39 recorded scans, replayed with solves only, the rows that are inliers at the best rung and not at the worst (b) and the reverse (c) give the spread a standard deviation of √(b + c) rows: a median of 0.8 points and at most 1.5, on 750 to 3350 rows. Of the 7 scans that spread under 5 points, 6 are more than 3 of those deviations from zero. A test of the spread against its own counting noise would therefore flag only a scan with no spread at all (0.1 points on one of the 39), and is close to having no flat-scan test.

What other bars would do to the pick, with qualification recomputed from the saved candidates and nothing else changed (the exploration's own use of the spread is not simulated):

| bar, points | schedule: picks passing, approved / unapproved | decisions on | solves only |
|---|---|---|---|
| 5 | 5 of 8 / 14 of 31 | 5 of 8 / 14 of 31 | 5 of 8 / 19 of 31 |
| 3 or 4 | 6 of 8 / 14 of 31 | 5 of 8 / 14 of 31 | 5 of 8 / 19 of 31 |
| 0 to 2 | 6 of 8 / 14 of 31 | 5 of 8 / 14 of 31 | 6 of 8 / 19 of 31 |

The pick changes on two captures with solves only (`DnDTabletop` from fail at +12.4% to pass at −2.6%, and `20240906_081206935` from pass at +0.1% to pass at +3.4%), on two with decisions on and on three with the schedule; no pick that passes at 5 points fails at a lower bar. Two captures are too few to set a bar on.

**Decision.** The seed has no flat-scan test. The bar does not separate candidates by quality and the counting noise gives no bar of its own, so the 5 point bar is not replaced by another one: qualification, the commit bar and the ladder's score read no bar on the spread, and no `flat_scan` flag is set. The spread still orders a pass's attempts and is recorded with each candidate.

**Check.** Twelve captures run again with no flat-scan test (the eight approved, among them `SeoulBull`, both `KerryPark` sizes and `fleetws`): every candidate of every capture has the same posed count, rotation, centre and focal error as with the bar, so the exploration commits the same attempts, and no candidate gains `edge_scan`. The pick changes on the two captures the recomputed qualification named: `DnDTabletop` from the second candidate (fail, 12.4% long) to the first (pass, 0.36°, 0.2%, 2.6% short), and `20240906_081206935` from the second candidate (pass, 0.1% long) to the first (pass, 3.4% long). The pick passes on 9 of the 12 against 8; the three that fail, `KerryPark480` and `OmniTemple1` on centre and `20250907_000422554` on focal, are the same picks as with the bar.

## The widen and the pool as solves without decisions (2026-12-22)

**Question.** On `KerryPark480` (48 images, 24 rig frames of two fisheyes, approved reference) 7 candidates were within the pass bars with the schedule and 2 are with the passes and the plain solve, and the pick fails on centre in both. Which adjustment accounts for the difference, and what should it run?

**Where the error enters.** Median rotation error against the reference of the capture's 8-image probes, of the windows after the widen, and of the states before the spline rung:

| | probes, median | probes under 1° | after the widen | before the spline rung |
|---|---|---|---|---|
| schedule | 0.71° | 18 of 25 | 0.82° | 1.27° |
| passes and plain solve | 3.15° | 0 of 28 | 4.00° | 2.01° |
| every plain site as solves without decisions | 0.91° | 5 of 10 | 0.88° | 1.28° |

**The pick's centre error.** The pick's median centre error (12.7% of the extent with the schedule, 19.4% with the passes and the plain solve) is an error of baseline along the camera path, not a scatter of misplaced cameras. With the schedule the step between consecutive rig frames is 0.55 to 0.60 of the reference's over frames 0 to 12 and between 0.00 and 2.30 of it over frames 12 to 18, so the path is two segments at different scales; the residual after the best similarity is 12.7% and after the best affine map 3.3%, and the two fisheyes of a rig frame carry the same error (they differ by 0.6% of the extent). With the passes and the plain solve frames 0 to 5 are at one position (step ratios of 0.00) and three steps carry the whole extent.

**Variants.** Each variant runs `SOLVES_WITHOUT_DECISIONS` in place of the plain solve at the named sites, and nothing else differs. "Probe stage" is the window seed, the growth loop and the capture's grown probes. A candidate passes within 1° of median rotation, 5% of median centre and 5% of focal.

| variant | candidates passing | pick | finite candidates passing | pooled member |
|---|---|---|---|---|
| passes and plain solve, as before | 2 | fail, 20 posed, 0.73°, 19.4% | 0 | fail, 12 images, 1.93° |
| A: every plain site | 5 | pass, 24 posed, 0.45°, 3.0% | 2 | pass, 20 images, 0.10° |
| B: probe stage only | 2 | fail, 19.4%, the same pick | 0 | fail, 8 images |
| C: the widen's rung adjustment only | 5 | pass, 24 posed, 0.45°, 3.0% | 3 | fail, 12 images, 1.93° |
| D: the pool set's probe only | 3 | fail, 19.4%, the same pick | 0 | pass, 20 images, 0.10° |
| E: the widen's rung adjustment as a plain solve of 90 iterations, not 30 | 3 | fail, 23 posed, 1.21°, 20.1% | 1 (3 posed) | fail, 12 images |
| F: the widen's rung adjustment and the pool set's probe | 7 | pass, 24 posed, 0.45°, 3.0% | 3 | pass, 20 images, 0.10°, 0.1% |
| G: F and the pooled set's joint adjustment | 7 | pass, the same pick | 3 | pass, 26 images, 0.07°, 0.1% |
| schedule, for reference | 7 | fail, 24 posed, 1.09°, 12.7% | 2 | pass, 30 images, 0.10° |

- The widen's rung adjustment is the site that decides the pick (C). More iterations of the plain solve do not (E): the plain solve's loss scale is 40 noise levels of its start, and on a widened window with gross mismatches the solve stays where it started. The loss scale that narrows from solve to solve and the guard are what change it. Nothing is set aside, so the far rung's observations still move the poses.
- The probe-stage sites alone change no pick and no passing count (B), and adding them to the widen and the pool gives fewer passing candidates (A, 5, against F, 7).
- The pool set's probe as solves without decisions gives the pool a root that passes (D, F). With the plain solve the root was a pool near-field candidate at 1.93°.
- In A, D and F the pooled member is its root alone: the joint adjustment, in passes with the decisions on, starts with 49.5% of its observations under 2 px over 39 images, and all three other members fail the check. With the joint adjustment as solves without decisions (G) the pooled member holds 26 images in the manifest and 25 in the written file, each of the 25 within 5° and 5% of the extent of the reference, at a median of 0.07° and 0.1% in centre; the passing set and the pick are those of F. The schedule's pooled member held 30 in the manifest and 28 in the file.
- The joint check's inlier share reads differently on the same start. The three members' median shares under 2 px are 3%, 28% and 39% with the decisions on (F) and 96%, 83% and 84% with no decision (G), and the set's share is 49.5% against 87%. In G the two members that are dropped are dropped on how far they moved, 7.1% and 9.0% of the extent in centre against the 5% bar, and both read above the 50% inlier bar; the member that is kept reads 0.25° and 0.4% of movement. With nothing set aside the solve fits a member that does not agree, so on this capture the check separates the members by movement and not by inliers.

**Decision.** The widen's rung adjustment, the pool set's probe and the pooled set's joint adjustment run the passes' solves with no decision between them. The probe-stage sites stay one plain solve. The evidence for the joint adjustment is one capture's pooled member.

**Check.** The twelve captures of the check above, run again with the three changes, against the run before them. The first eight have an approved reference. The times are from a shared host and are rough. A pooled member's image count is the manifest's, which still counts an image the joint check dropped on its own; the written file holds fewer where that happened (below the table).

| capture | candidates passing, before / after | pick before | pick after | pooled member before | pooled member after | seed time, s |
|---|---|---|---|---|---|---|
| `KerryPark480` | 2 / 7 | fail, 0.73°, 19.4%, +0.2% | pass, 0.45°, 3.0%, +0.0% | fail, 12 images, 1.93° | pass, 26 images, 0.07° | 130 / 446 |
| `KerryPark360` | 17 / 18 | pass, 0.26°, 0.9%, −0.1% | pass, 0.34°, 0.3%, +0.0% | pass, 29 images, 0.49° | pass, 48 images, 0.69° | 94 / 190 |
| `SeoulBull` | 3 / 3 | pass, 0.20°, 0.1%, +2.3% | the same | none | none | 16 / 76 |
| `fleetws` | 12 / 13 | pass, 0.31°, 0.5%, +1.2% | pass, 0.16°, 0.1%, +2.6% | pass, 21 images, 0.24° | pass, 25 images, 0.11° | 50 / 84 |
| `DnDTabletop` | 11 / 14 | pass, 0.36°, 0.2%, −2.6% | pass, 0.09°, 0.1%, +3.8% | fail, 20 images, 0.26° | fail, 5 images, 1.17° | 110 / 684 |
| `MurdoSmallAntiqueCat` | 12 / 17 | pass, 0.23°, 0.1%, −3.3% | pass, 0.31°, 0.1%, −3.4% | fail, 15 images, 14.82° | pass, 15 images, 0.42° | 83 / 191 |
| `OmniHilltop` | 24 / 27 | pass, 0.14°, 0.7%, +1.1% | pass, 0.11°, 0.6%, +1.0% | fail, 89 images, 1.49°, 5.6% | pass, 53 images, 0.81°, 2.4% | 152 / 565 |
| `OmniTemple1` | 11 / 11 | fail, 10 posed, 0.82°, 5.8%, +0.9% | fail, 14 posed, 4.72°, 7.8%, −18.3% | pass, 28 images, 0.95° | pass, 49 images, 0.59° | 82 / 205 |
| `20240915_071403318` | 18 / 22 | pass, 0.44°, 0.2%, +0.5% | pass, 0.59°, 0.3%, +1.2% | pass, 28 images, 0.32° | pass, 28 images, 0.62° | 151 / 414 |
| `MossyRailing` | 8 / 6 | pass, 0.24°, 0.1%, −1.1% | pass, 0.24°, 0.2%, −1.4% | fail, 50 images, 0.25° | fail, 68 images, 0.50° | 102 / 396 |
| `20250907_000422554` | 24 / 29 | fail, 1.80°, 0.2%, −16.4% | pass, 0.14°, 0.1%, +1.7% | pass, 41 images, 0.24° | pass, 38 images, 0.35° | 435 / 1097 |
| `20250712_204251146` | 15 / 17 | fail, 0.27°, 0.1%, −9.0% | pass, 0.21°, 0.9%, −4.7% | fail, 52 images, 0.39° | fail, 52 images, 0.33° | 168 / 368 |

The pick passes on 11 of the 12 against 8, and the candidates passing sum to 184 against 157. These are worse:

- `OmniTemple1`'s pick. It failed on centre alone (0.82°, 5.8%, focal 0.9% long, 10 posed) and fails on all three bars after (4.72°, 7.8%, focal 18.3% short, 14 posed). It is the same seed group, `[44, 45, 46, 61, 66]`, and the same 8-image probe. Before, its widen stopped at 10 images, the scan read 42.2% at the 545.8 px rung against 35.1% at 474.6 px, and the release and the spline rung ended at 551.9 px. After, the widen reaches 14 images, the scan reads 41.8% at 474.6 px against 41.0% at 545.8 px and takes the lower rung, the release to 573 px is refused as outside the scan's basin, the spline rung (567.7 px equivalent) is refused for the same reason, and the candidate is committed at 474.6 px.
- `MossyRailing` has 6 candidates passing against 8, with a pick that is the same to within 0.3 points.
- `DnDTabletop`'s pooled member holds 5 images against 20, and fails the bars in both runs (on focal, 12.7% short, before; on rotation after). It is a different group: the pool's best group is a root and one member, where it was a root and four.
- The pooled member's median rotation error is higher on four more captures, with the same verdict on each: `KerryPark360` (0.49° to 0.69°), `20240915_071403318` (0.32° to 0.62°), `MossyRailing` (0.25° to 0.50°) and `20250907_000422554` (0.24° to 0.35°, on 38 images against 41). It is lower on six, and the pooled member passes on 8 of the 11 captures that have one against 5. The pool set's probe and the joint adjustment both changed between the two runs, so this does not separate them.
- Of the picks that pass in both runs, three have a higher rotation error, by up to 0.15° (`20240915_071403318`), and two a larger focal error: `fleetws` from 1.2% to 2.6% long and `DnDTabletop` from 2.6% short to 3.8% long.
- The seed takes longer on every capture, from 1.7 times (`fleetws`) to 6.2 times (`DnDTabletop`), and three times over the twelve (4716 s against 1573 s): each rung of the widen runs several solves of 30 iterations where it ran one.

Images in the pooled member's written file, before / after, where it differs from the manifest's count in either run: `KerryPark480` 10 / 25, `KerryPark360` 21 / 41, `fleetws` 19 / 25, `OmniHilltop` 81 / 45, `OmniTemple1` 26 / 33, `20240915_071403318` 24 / 28, `20250907_000422554` 40 / 38, `20250712_204251146` 52 / 51. `OmniTemple1`'s joint adjustment after the change drops two members and 16 single images, and four of its five remaining members fail the check of the second adjustment, which drops nothing.

## A release that leaves the scan's range (2026-12-23)

**Question.** The release stopped when a round moved the focal more than 15% from the scan's winner. On `OmniTemple1` the refits read 41.8% at the 474.6 px rung and 41.0% at 545.8 px, the lower rung won, and the release's walk to 573 px (reference near 588 px) was refused; `20250907_000422554` is the same case ([above](#the-guard-the-whole-fleet-and-the-flat-scan-bar-2026-12-22)). Is there a reading of the scan and the walk that tells such a walk from the upward escape the limit is there to stop?

**Method.** The scans and releases of the fleet's captures that have a reference were recorded with the pool off, with the scripts as they stood, and those of `20250907_000422554` also with the scripts that produced its tie. The scans of five captures recorded the day before (`20240618_001255975~2`, `20240906_081206935`, `20240915_071403318`, `MossyRailing` and `MurdoSmallAntiqueCat`) are read as well, so those five are counted twice. Each coarse scan was replayed: every rung refit at the refit budget, and a free release, without the 15% limit, walked from each. For each walk from the winner the replay records the focal and the inlier fraction of every round, counted over the winner's rows, and the rows that are inliers in one state and not in the other. The reference focal is the scored reference's.

**Readings.** Of 356 scans, the walk from the winner leaves the 15% range on 31.

- 14 never settle (none of the three rounds moves the focal by under 1%). 13 end further from the reference, most by several times the focal: `20240618_001255975~2` scans from the top rung go from +71% to +706% and beyond with a fraction that rises 3.5 to 7.5 points. A rising fraction alone therefore does not qualify a walk. The other one, `fleetws` scan 0007 (4 images, 1000 rows), goes from −23.0% to +17.9% and gains 13.6 points, 14.3 standard errors, and its third round still moves the focal by 3%.
- 17 settle. Their gain over the winner, in points of inlier fraction and in standard errors of the winner's fraction (`sqrt(p (1 - p) / rows)`), with the focal error before and after:

| capture, scan | gain, points | standard errors | focal error, kept before → walk |
|---|---|---|---|
| `20250907_000422554` (earlier scripts), 0030 | +15.8 | 16.2 | −16.4% → +2.8% |
| `20250907_000422554`, 0001 | +6.1 | 8.5 | −16.4% → −1.5% |
| `20250907_000422554` (earlier scripts), 0001 | +5.3 | 7.9 | −16.4% → −0.8% |
| `OmniTemple1`, 0001 | +4.7 | 4.2 | −19.3% → −2.3% |
| `KerryPark480`, 0006 (3 images, 625 rows) | +5.9 | 3.1 | −12.9% → +0.6% |
| `20250907_000742129`, 0025 | +2.1 | 2.3 | −4.7% → +15.3% |
| `20240618_001255975~2`, 0043 | +1.3 | 1.7 | +1% → −4.8% |
| `20250712_204251146`, 0031 | +1.2 | 1.1 | −2.3% → −15.3% |
| `20240618_001255975~2`, 0001 (recorded twice) | +0.7 | 1.0 | −2.1% → +14.8% |
| `OmniCoast`, 0037 (3 images, 257 rows) | +2.7 | 0.9 | −18% → +0.4% |
| `DnDTabletop`, 0019 | +0.3 | 0.6 | +17.9% → +40.5% |
| `20240614_203547691`, 0038 | +0.4 | 0.5 | +8% → +5.9% |
| `20240614_224422531`, 0017 | +0.1 | 0.1 | −14.6% → +1.8% |
| `20240614_225938434`, 0040 | −0.4 | −0.6 | +72.7% → +100.1% |
| `MurdoSmallAntiqueCat`, 0030 | −1.1 | −1.8 | −8.5% → +19% |
| `fleetws`, 0019 (2 images, 268 rows) | −3.4 | −1.8 | +1.9% → +30% |

The five walks that gain over 3 standard errors all end within 3% of the reference. Of the others, three would also have ended nearer (`OmniCoast`, `20240614_224422531`, `20240614_203547691`) and the rest further, and nothing read here tells those apart. A paired test on the rows that change state does not separate either: it reads 3.3 for `20240618_001255975~2` scan 0001 and 4.4 for `OmniTemple1`. Walks from every rung of a scan ending at one focal does not separate: on `20240618_001255975~2` scan 0001 the walks from every rung all end 14 to 15% over the reference.

**Rules compared**, each applied to all 356 scans: the scans whose kept focal changes, and how many of those end nearer the reference or further from it.

| rule for keeping a walk that left | changed | nearer | further |
|---|---|---|---|
| always | 29 | 9 | 20 |
| settled | 15 | 8 | 7 |
| settled, gain over the half-point tie | 11 | 6 | 5 |
| settled, paired test over 3 | 9 | 5 | 4 |
| settled, gain over 2 standard errors | 6 | 5 | 1 |
| settled, gain over 3 standard errors | 5 | 5 | 0 |
| settled, gain over 4 standard errors | 4 | 4 | 0 |

**Chosen.** A walk that leaves the range is kept when it settled and gains over 3 standard errors (`RELEASE_LEAVE_SIGMAS`). The margin is narrow: the largest gain among the settled walks it refuses is 2.3 standard errors and the smallest among those it keeps is 3.1.

**Fourteen-capture check.** The eight captures with an approved reference and six others, seeded with the rule and compared with the fleet run before it (`widen` scripts). The rule keeps a walk on three captures, one candidate on each, and every other committed candidate reads the same in both logs; a refused walk prints the rounds it was followed through and changes nothing else: `OmniTemple1` (574.0 px, +4.7 points, 4.3 standard errors), `KerryPark480` (137.0 px, +5.9 points, 3.1) and `20250907_000422554` (739.8 px, +6.1 points, 8.5).

| capture | candidates within the pass bars, before → after | pick before | pick after |
|---|---|---|---|
| `OmniTemple1` (approved) | 11 → 12 of 49 | fail: 4.72°, centre 7.8%, focal −18.3% | pass: 0.42°, 2.8%, +0.6% |
| `KerryPark480` (approved) | 7 → 8 of 31 | pass: 0.45°, 3.0%, 0.0% | the same |
| `20250907_000422554` | 29 → 30 of 78 | pass: 0.14°, 0.1%, +1.7% | the same |

The other eleven are unchanged in their pick and their count: `DnDTabletop`, `KerryPark360`, `MurdoSmallAntiqueCat`, `OmniHilltop`, `SeoulBull` and `fleetws` (approved, all passing), `20240618_001255975~2` (passing), and `20240614_224422531` (focal −5.6%), `20240702_224718414` (1.62°), `20240915_073428267` (focal −18.1%) and `20250712_202131684` (focal −14.6%), which fail as before. No result is worse. The pick passes on 8 of the 8 approved captures, against 7 before. The two picks that stay 14 to 18% short are not this case: on neither does the release from the winner leave the 15% range.

## The pooled file's tracks and image counts (2026-12-23)

**Question.** The joint adjustment of a pooled or merged set sets nothing aside, so the file written from it held every joint track with a stored error of zero, and the manifest's posed count included the images the joint check dropped singly. What does the file hold when it is written from the observations under the adjustment's own inlier bound, and does anything downstream change?

**The joint check's inlier gate.** Over the fleet run before this change, 198 members were read at the first joint adjustment on 36 captures. A member is called within when its own candidate is within 1° and 5% in centre of the reference; 193 of the 198 have a scored candidate. The 123 members within read a median inlier share of 0.92 (lowest 0.24, tenth percentile 0.70); the 70 outside read 0.88 (lowest 0.15, tenth percentile 0.63). The 0.5 gate alone, without the movement rule, drops four members: two within (2 and 7 images) and two outside (1 image at 1.88°, and 6 images at 5.2% in centre). The movement rule drops 31 of the 193, and one of the five without a scored candidate. The gate is kept as it is; it separates nothing at this bar and no other bar on the share does.

**The written file.** Fourteen captures seeded before and after. The pooled member of each, with the adjustment's inlier bound and what the file holds of what the adjustment was given:

| capture | bound, px | points written | observations written | posed in the manifest, before → after |
|---|---|---|---|---|
| `20240614_224422531` | 1.1 | 4022 of 4046 | 12092 of 12359 | 28 → 28 |
| `20240618_001255975~2` | 2.1 | 9130 of 9775 | 24769 of 29040 | 89 → 85 |
| `20240702_224718414` | 2.4 | 3691 of 3909 | 9838 of 10579 | 33 → 31 |
| `20240915_073428267` | 2.5 | 3572 of 3619 | 9257 of 9537 | 21 → 20 |
| `20250712_202131684` | 3.1 | 3102 of 3127 | 13561 of 14153 | 62 → 59 |
| `20250907_000422554` | 1.9 | 6099 of 6282 | 19479 of 20458 | 38 → 38 |
| `DnDTabletop` | 2.0 | 823 of 883 | 1662 of 1805 | 5 → 5 |
| `KerryPark360` | 4.4 | 3773 of 3927 | 10661 of 11364 | 48 → 41 |
| `KerryPark480` | 0.4 | 1237 of 1379 | 3156 of 3598 | 26 → 25 |
| `MurdoSmallAntiqueCat` | 3.4 | 2743 of 2798 | 6329 of 6499 | 15 → 15 |
| `OmniHilltop` | 5.0 | 4625 of 4734 | 16770 of 17439 | 53 → 45 |
| `OmniTemple1` | 6.4 | 2223 of 2497 | 7537 of 8343 | 49 → 33 |
| `fleetws` | 2.8 | 2449 of 2985 | 6810 of 8209 | 25 → 25 |

`SeoulBull` commits no pooled member. The file leaves out 1 to 18% of the points and 2 to 17% of the observations. The posed count now equals the images the file holds. On all fourteen captures the pick, its errors against the reference and the count of candidates within the pass bars are the same before and after.

**Whole fleet.** All 43 captures seeded with the release rule and the pooled file's selection, compared with the fleet run before both. Three captures change, the three on which the rule keeps a walk: `OmniTemple1`'s pick passes (0.42°, centre 2.8%, focal +0.6%, from 4.72°, 7.8%, −18.3%) and it, `KerryPark480` and `20250907_000422554` each gain one candidate within the pass bars. On every other capture the pick's verdict and errors and the count of candidates within the bars are the same.

| | before | after |
|---|---|---|
| approved references (8): pick within the pass bars | 7 | 8 |
| approved: candidates within the bars | 110 of 385 | 112 of 385 |
| unapproved references (31): pick within the bars | 19 | 19 |
| unapproved: candidates within the bars | 499 of 2303 | 500 of 2303 |
| unapproved: pick focal more than 5% short | 4 | 4 |

## Every group of the pool as a candidate (2026-12-31)

**Question.** The final adjustment of the relaxed members raised the number of them within the pass bars but lowered the number of captures whose pooled candidate is, because the pool wrote its best group only. Does writing more groups, or measuring the agreement weights again, bring the right ones back?

**Method.** The pool's comparison, groups and joint adjustments were run again from the stored candidates of two fleet runs, one before the final adjustment and one after. The best group's result equals the stored pooled candidate on every capture. 39 captures have a reference; 37 of them grow a group. Fixed before measuring: first the captures with a pooled candidate within the pass bars, then the images of the largest candidate of any kind within them (placed within 5° and 5%), summed over the 39, then the cost.

| groups written | captures with one within the bars, before / after | largest, summed, before / after | candidates written, after | outside the bars, after | added time, after |
|---|---|---|---|---|---|
| the best | 19 / 16 | 1032 / 969 | 37 | 21 | |
| the best two | 25 / 25 | 1121 / 1042 | 72 | 36 | 53 s |
| the best three | 30 / 29 | 1144 / 1061 | 103 | 55 | 78 s |
| all of up to four | 30 / 29 | 1151 / 1072 | 125 | 68 | 92 s |
| all of up to eight | 30 / 29 | 1155 / 1073 | 171 | 102 | 117 s |
| all of up to four, the added ones with three or more members | 26 / 26 | 1151 / 1072 | 96 | 53 | 77 s |
| the best, weights measured again | – / 15 | – / 944 | 37 | 22 | |
| the best two, weights measured again | – / 24 | – / 1030 | 72 | 38 | 53 s |
| all of up to four, weights measured again | – / 29 | – / 1041 | 125 | 70 | 91 s |

"Before" and "after" are the two runs. The time is summed over the 39 captures, on a shared host.

- By rank, the groups within the bars after the final adjustment are 16 of 37, 20 of 35, 12 of 31 and 9 of 22; before it, 19 of 37, 15 of 36, 17 of 32 and 7 of 25. The score orders the groups and does not separate the right ones from the wrong ones.
- On 20 of the 29 captures the largest pooled candidate within the bars holds more images than any other kind of candidate within them; on 11 of the 20 it is the best group's. So writing the other groups gives a larger answer on 9 captures: on five no pooled candidate was within the bars, and on four the best group's was smaller. Of the 41 added candidates within the bars, 11 pose only images that one written candidate of another kind within the bars already poses.
- On one capture the reference holds none of the images of the four groups, so they cannot be judged. They are counted as outside the bars: 64 of the 68 are measured to be outside.
- With all four groups written the summed largest candidate is still 79 images lower after the final adjustment than before it. Two captures account for 112 of the loss: on one a group of 140 images ends with a median rotation of 2.98°, where one of 127 passed, and on the other a group that passed with 63 images has one member exchanged and another member as its root, and ends at 29 images and 1.30° after the check drops two members that are right. The first is made by the joint adjustment and not by the group: its merged poses start at 0.33°, and the second of the joint adjustment's two solves turns three members away from the rest by about 14°. The groups hold no larger share of members with wrong poses than before (165 of 743 against 185 of 642).
- The groups share no member. Of the 88 groups ranked second to fourth, 65 share too few images with the best group to be compared with it (or none), 22 disagree with it and 1 agrees.
- The weights measured on the adjusted members are 1 for a near/far agreement, 0.38 for near/near and 0.34 for far/far, against 1, 0.5 and 0.3 in use. Each capture was judged with the weights of the other 38, which stay within 0.30 to 0.50 and 0.31 to 0.37. They gain no capture.
- Choosing one group by the merge itself does not do as well as writing them: the group whose members' focals spread least is within the bars on 21 captures and the one with the largest share of inliers at the start on 19, but the largest candidates then sum to 861 and 854 images.

**Check.** Ten of the captures seeded end to end give the pooled candidates of the table, and every finite, near-field and relaxed candidate is unchanged. Nine of them grow a group; a pooled candidate is within the bars on 8 of the nine, where it was on 3.

**Decision.** Every group is written, at most four as before, and the weights stay.

## The second solve of a joint adjustment (2026-12-31)

**Question.** When the check after a joint adjustment's first solve refuses a member or an image, the group is solved once more without it. Does it matter whether the second solve starts from the points as the members were merged, or from the points the first solve ended with?

**Method.** `joint_merge` runs over every group of up to four per capture, grown again from the stored candidates of the fleet run after the final adjustment, with the points taken from the merge and with the points carried. 37 captures give 125 groups. 46 take one solve and are identical in the two. 79 take two, and 76 of those have a reference that can judge them.

| second solve starts from | the merged points | the first solve's points |
|---|---|---|
| groups within the pass bars, of 76 | 33 | 34 |
| images placed within 5° and 5%, of 2227 | 1722 | 1742 |
| largest candidate of any kind within the bars, summed over 39 captures | 1072 | 1154 |
| groups with a member that fails the second check, of 79 | 6 | 0 |

- The largest change is one group of 141 images. Its merged poses are 0.33° from the reference. From the merged points the second solve turns three members by about 14° and ends at 2.98° with 110 of 140 images right; from the carried points it ends at 0.16° with all 140 right. This group accounts for the whole gain in the third row. No group leaves the pass bars.
- Without that group the count of right images falls by 10: five other groups gain 12 images and four lose 22. A group of 20 images outside the bars goes from 18 right images to none, one within the bars from 20 to 18, and two outside them lose one image each. Of the groups whose count does not change, one outside the bars goes from 0.46° to 0.70°, and two go up in centre error, one within the bars from 0.3% to 0.5% and one outside them from 0.2% to 0.7%.
- The loss of 18 images is chance. With the merged centres moved by 1e-6 to 1e-3 of the group's extent, twelve times, the carried points give 18 right images each time, and the merged points give 18 ten times, 10 once and none once.
- The loss of 2 images is not chance at small movements: the nine starts moved by 1e-6 to 1e-4 repeat it, and the three moved by 1e-3 give 20 right images either way. The first solve ends with these two images misplaced. The second solve stays at that state when it is given its points, and from the merged points it happens to leave it.
- No point is without a position after a first solve, in any of the groups.

**The cover's merge.** The cover (`SFMTOOL_RELAX_COVER`) calls the same function with the pick as the root and the camera held. Sets grown from each capture's first qualified candidate over its stored relaxed members, through the cover's gate, give 24 merges, 13 of them with a second solve. 10 of the 13 are within the bars either way, the right images go from 377 to 378, and no merge loses one; the 11 with one solve are identical.

**Check.** Three captures seeded end to end write the pooled candidates of the replay, six of them on two captures, the group of 141 images among them. The third grows no group. The other 155 candidates are identical to those of the stored run.
