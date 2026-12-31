# Seed Hypothesis Loop

The seed stage develops and commits a SET of candidate reconstructions.
A candidate is one full seed exploration (probe, widen, photometric
verify, focal scan, release) over an admitted cluster selection. The
first pass admits the whole selection; each later pass admits the
coverage complement of everything the candidates before it claimed.
Every distinct finalist of every pass commits, and the loop chooses
between none of them: the product is the set.

## Coarse admission

The loader admits the N coarsest clusters of the file's selection, N
being the cluster budget (`SFMTOOL_SEED_RUNG1`, default 3000; an
explicit `0` keeps every cluster). A cluster's coarseness is its widest
member's patch half-extent in image pixels, read off the stored member
affines with no `.sift` access: half the file's refine radius times the
mean of the member affine's two column norms. Any member over the bar
qualifies the cluster.

The bar is stated as a POPULATION, not a threshold: rank by radius
descending with cluster id ascending among ties, keep the first N. A
threshold lets the kept population span orders of magnitude across a
fleet, so runs at one bar are not one working set. When N is at least
the cluster count the cut is a no-op and the handle stays exactly as
loaded.

Coarse features are the alias-free evidence. On a repeating scene
texture (a tiled floor, a brick wall, a railing) fine features match
self-consistently at false lattice offsets, and the aliased basin is
internally clean and can outnumber the true one. A feature wider than
the repeat period cannot alias that way, so the coarse admission is the
admission on which basin structure is legible.

## Member order

The loader reads every cluster's members in the selection's
[canonical member order](../features/cluster-selection.md#orders), which
depends only on the members' content: the cluster's stored reference
member first, then the others by image index, then by keypoint position.
The selection computes the order (`MatchesFile.canonical_member_order()`),
and the loader indexes every member column with it before any stage reads
one. Every selection the loop solves on (the coarse cut, a coverage
complement, a group-local re-admission) is repackaged in that order, and
the referee's observation arrays carry it too. The order a file lists
members in is therefore never read by a solver:

- a stage that takes one observation per cluster as its reference ray
  (`core_parallax`, which measures each point's widest angle from that ray)
  takes the stored reference member when its frame is posed, and otherwise
  the posed member of lowest image index;
- the bundle adjustments, which stop at an evaluation cap and sum their
  rows in observation order, see one row order for one file content.

Permuting the members of every cluster of a file leaves the product
bit-identical ([measurements](seed-hypothesis-loop-measurements.md#pick-stability-after-the-deterministic-fixes-2026-10-09)).

## Capture-level measurements

The pairwise focal vote, and where escalation confirms one the
camera-model verdict, is computed once over the FULL admission's pair
graph (the population as it stood before the coarse cut), before any
pass runs. Every candidate reads the same vote. The vote is a property
of the capture, not of a candidate: it is the independent referee each
release is measured against, so no pass re-derives it from its own
restricted pair graph.

Each pair's vote is read over `SFMTOOL_VOTE_DRAWS` RANSAC draws (default
5) and is the log-space median of its draws
([focal-vote.md](focal-vote.md#draws-per-pair)), so the referee does not
follow one draw's sample sequence. The ray-space pair inits that choose
the rotation core's gauge pair and each fisheye seed group's starting
pair read the same way: a pair's parallax and cheiral count are the
medians over that many draws, and its pose is the draw at the median
parallax. One draw per pair moved `SeoulBull`'s vote between 251 and 323
px over seeds 0 to 9 of one file; five draws move it between 245 and 298
px, and it settles slowly with more draws (254 to 290 px at nine)
([measurements](seed-hypothesis-loop-measurements.md#pick-stability-after-the-deterministic-fixes-2026-10-09)).

## Coverage claim

A committed candidate claims the image area its retained structure
samples, at the resolution the evidence itself samples it.

The retained structure is every cluster with a finite triangulated
position in the released geometry's full triangulation. The claim is
TRANSITIVE over cluster membership: a retained cluster is an explained
3D point, so its members stamp in **every** image they appear in, posed
or not. A candidate that poses a handful of a long capture's frames
still claims its structure's footprint capture-wide.

The claim is an occupancy grid per image, not a pixel bitmap. Each
image's cell size is the median nearest-neighbour distance among the
retained members' keypoints in that image: coverage measured at the
spacing the matcher actually sampled the scene, fine on dense texture
and coarse on sparse, with the pixel scale of the capture divided out.
A cell holding at least one retained member's keypoint is claimed.
Images with fewer than two retained members claim nothing (no spacing
exists to measure). Claims accumulate across committed candidates as a
per-image union of claimed cells (each candidate stamps into its own
grid geometry; a later test evaluates against every accumulated grid).

## Complement admission

The next pass admits the source selection minus the claimed clusters. A
cluster is claimed when more than half of its members fall in claimed
cells of their images. The complement is expressed as a cluster-id
restriction of the stage's selection handle (`select_clusters` with
`restrict_cluster_ids`, see
[cluster-selection.md](../features/cluster-selection.md)), so a
complement is itself an ordinary derived selection: it carries
provenance, and every stage downstream reads it exactly like the
unrestricted one. No stage applies a claim predicate of its own; the
selection file is the admission.

## Loop

The first pass explores the full admission. The loop then derives the
claims of every candidate that pass committed, forms the complement
selection, and explores it. The claim ORDERS the complement queue and
never gates it: it decides where the next admission starts, not whether
there is one, so no candidate's footprint can veto a group.

The loop ends when the complement is not a new admission (it is empty,
or nothing was claimed at all), when a pass produces no reconstruction
(no seed group, or every release posed no image), or at the candidate
budget. The budget is a resource bound, not a judgment: the generator
has no opinion about which candidates are worth keeping, and the cap
only bounds what a pathological capture can cost.

Termination is structural while the claim map only accumulates: a
committed candidate claims at least the clusters whose members it
retained, so the complement strictly shrinks with every committed pass.

### Pull contract

Candidate production is a SOURCE, and the loop above is what a consumer
that pulls from it without judging sees. The source yields one PASS at
a time: that pass's committed candidates, in commit order. The
accumulated set, the accumulated claims and the pass index are the
source's own state, which a consumer reads between pulls. The coverage
complement is formed at the HEAD of a pull rather than at the tail of
the pass that stamped the claims it stands on, so a consumer that stops
pulling never pays for an admission it does not explore.

Each committed candidate's claim stands on its own: the per-image grid
map is derivable from that candidate's retained clusters alone, and the
working claim map is the union of a chosen set of such maps. The
cluster test ORs over every grid an image carries, so the map answers
the same question whichever order the members' claims entered it. A
consumer therefore withdraws a member's claim by leaving that member
out of the union it hands back, and a member whose frames were cut
restates its claim by re-counting its retained clusters on the frames
the cut left: a cluster the surviving frames no longer see twice is no
longer an explained point, and stops claiming.

The budget is a parameter of the source with the semantics above. A
consumer that passes no budget gets an uncapped source and owns the
stop, including the termination guarantee claim withdrawal costs; the
driving consumer and its stopping rules are
[seed-drive.md](seed-drive.md).

## Group-local re-admission

Each attempt re-admits clusters for its own image set: the seed groups'
frames plus everything covisible with them in the attempt's own graph.
A group of five frames on its own would rank coarseness off five
viewpoints and leave the widen ladder nothing beyond them; its covisible
neighbourhood is the part of the capture the seed can grow into.

Over that image set the `n_local` coarsest clusters are kept, with
coarseness measured ON THOSE IMAGES (a cluster's widest member there,
which is the question the window's own solve depends on), eligibility
the loader's span bar counted on the same images, and the same stable
ordering the capture-wide cut uses. The selection is derived from the
PRE-cut handle, so a group can reach clusters the capture-wide cut
dropped. Admitted clusters keep their FULL member lists, so a frame
outside the neighbourhood still contributes wherever it sees one: the
neighbourhood bounds what the ranking is measured on, not what the solve
may reach. `n_local` is the capture budget unless
`SFMTOOL_SEED_LOCAL_ADMISSION` overrides it. An image set that carries
nothing eligible leaves the attempt on its own working set.

## Choice among seed groups

A pass explores its admission as a ladder of ATTEMPTS, one per working set
(the admission itself, then successively thinned ones). An attempt takes up
to 8 seed groups in covisibility order. On a parallax-poor capture it first
tries the rotation core, and a rotation core that clears the commit bar is
the attempt's outcome. Otherwise every seed group is probed at the probe
focal before any of them is judged. The probe focal is the raw pairwise
focal vote, with no bias correction; under an equidistant context it is the
verdict's equidistant focal, and with no vote it is `0.9 * max(w, h)`. It is
not a rung of the [focal scan's lattice](#focal-scan); snapping it to the
nearest rung is proposed in
[seed-probe-lattice-amendment.md](../../drafts/seed-probe-lattice-amendment.md).

- A probe is MEASURABLE when its inlier fraction (2 px) reaches
  `max(15%, 0.5 * best)`, where `best` is the highest inlier fraction over
  every group's probe in the attempt. The gate therefore does not depend on
  which groups were probed before it.
- Every measurable probe whose core parallax clears the near-static gate is
  finished: widened, photometrically verified, and checked against the
  commit bar ([Rank](#rank)).

The attempt's outcome is the finished group that the OUTCOME ORDER puts
first among those that clear the commit bar. When none clears it, the
outcome is the first by the same order among the starved outcomes (kept
frames or reach under the bar), then the near-static and the unmeasurable
fallbacks. The outcome order compares, in turn:

1. exploration reach, higher first: the share of the pass's images the
   posed set is connected to in the pass's own covisibility graph (8 shared
   clusters to an edge);
2. kept frames after the photometric verify, more first;
3. the median reprojection residual of the posed observations with a
   triangulated point, at the probe focal, lower first;
4. the seed group's image names, sorted, compared lexicographically, first
   first.

Every term is a property of the finished outcome, so the order the groups
were tried in decides nothing.

The rotation core is also the fallback of the ladder's first attempt (the
admission itself; thinned working sets never try it). When no seed group
clears the commit bar and none has left a starved outcome, that attempt
tries the rotation core after the seed groups if it has not tried it
already, on any capture rather than only a parallax-poor one. A rotation
core that clears the commit bar is the attempt's outcome; otherwise its
finished outcome, or its probe when its parallax is under the near-static
gate, joins the fallbacks above.

The cost of the outcome order is the widen and verify of groups a
first-come rule would not have reached; the probe and finish memos carry a
group that a later pass repeats at no further cost. The candidates a pass
commits are still the ladder's finalists (below), pulled from the source
one pass at a time ([Pull contract](#pull-contract)); the order only decides
which finished group stands for an attempt.

## Focal scan

The focal scan reads the posed geometry's inlier fraction at a series of
fixed focals, and its results set the scan spread that orders a pass's
attempts, the focal the release starts from, and the `edge_scan` flag. An
inlier fraction here, as for a probe and a release round, is counted from
what the adjustment step returns
([point-subset-adjustment.md](point-subset-adjustment.md#the-adjustment-step)):
the adjusted observations whose residual norm is under 2 px, over the step's
inlier denominator, the observations
of the posed images that the adjustment's selection keeps when every cluster
counts as triangulated and a cluster seen in one posed image is kept too. The
step's own inlier count is within five noise levels of each adjusted state,
a bound that widens with the misfit, so the seed counts under one bound in
pixels, which compares between candidates, focals and stages. An observation
of a point the adjustment set aside has no residual and is not an inlier. The
seed's selection is at most 3000 clusters (`SFMTOOL_MAX_CL`) and 250
observations per image (`SFMTOOL_OBS_PER_IMG`), in admission-rank order. The posed set does not change during a scan or a
release, so every focal is scored over the same denominator.

Each fixed-focal reading of a scan is one result of the adjustment step at
several focals
([point-subset-adjustment.md](point-subset-adjustment.md#the-adjustment-step-at-several-focals)).
Every focal starts from the attempt's poses, which were solved at the probe
focal: the translations are multiplied by the focal over the probe focal,
every cluster is triangulated again from its observations in the posed
images, and the adjustment runs with the camera held. The focals that share
a budget (the window, the refit band) are evaluated in one call, in
parallel, and a focal's reading is the same whichever focals are evaluated
with it.

**Which adjustments run in passes.** The adjustment step runs in passes,
which between solves set aside the observations and points that do not fit
at the noise level they measure and resect the images few of whose
observations fit
([bundle-adjustment.md § The passes](bundle-adjustment.md#the-passes)). The
spline rung runs in passes: it releases a lens on a state that is near its
answer, and mismatched observations left in the solve would bend the lens.
The rotation core's settling adjustment also
runs in passes: its start has translations resected against a first
triangulation and rows that are off by tens to hundreds of pixels, and one
solve over all of them ends at its iteration budget far from a fit.

The readings of a focal scan and the release rounds run the passes' solves
with no decision between them: each pass measures the noise level and solves
at the passes' loss scale and guard, and no observation or point is set
aside between solves, no image is resected and the points are not placed
again first. The scan ranks focals by their inlier fractions and the release
compares each round's fraction with the winner's, so every one of those
adjustments is given the same observations and its inliers are counted over
all of them, at the residuals of its last solve. One part of the fit still
reads the adjustment's own noise level: each solve's guard leaves out of that
solve an observation 20 noise levels or more from where the solve starts,
and the loss scale is in noise levels too. An observation the guard leaves
out is tested again by the next solve's guard and is counted like any other.
The guard stays on: with it off, a reading whose solve does not converge
within its iterations counts a small share of the observations a converged
one does, and the replayed scans end further from the reference focal on four
of five captures
([measurements](seed-hypothesis-loop-measurements.md#the-guard-the-whole-fleet-and-the-flat-scan-bar-2026-12-22)).
The decisions read
their bounds in the noise level of the state they judge. An adjustment whose
consensus fits more tightly measures a lower noise level, sets aside more of
the remaining observations, stops following them, and counts fewer
observations under 2 px than one that fits everything loosely; and an
adjustment at a wrong focal can set aside the observations that show the
focal is wrong. With the decisions on, the first candidate's scan and release
on five phone captures ended 2% to 26% under the reference focal, and the
release rounds' fractions fell from round to round as the fit tightened, so the
release kept the scan's rung; with them off the same five end within 5% of it
([measurements](seed-hypothesis-loop-measurements.md#scan-and-release-over-every-observation-2026-12-22)).

The adjustment after each rung of the widen also runs the passes' solves with
no decision between them. A rung is added so that its observations disagree
with the structure and correct it, so none of them may be set aside and the
image may not be resected back onto the structure. One plain solve does not
do this on a widened window that holds gross mismatches: its loss scale, 40
noise levels of the start, is wide enough that the mismatches hold the state
where it started, and three times the iterations give the same result. The
loss scale that narrows from solve to solve and the guard let the solves
leave the mismatches, while every observation of the rung stays in every
solve. Two adjustments of the pool, which builds a candidate from several
relaxed members, run the same way for the same reason: the adjustment of a
pool set's probe, which becomes the root the other members are gated
against, and the joint adjustment of a pooled set, whose members are then
checked on their shares of inliers over every observation given. The file
written from the joint adjustment holds the observations whose residual is
under that adjustment's own inlier bound, five noise levels at the adjusted
state, the points with at least two such observations, and each point's
mean residual as its stored error; its manifest entry counts the images the
file holds
([measurements](seed-hypothesis-loop-measurements.md#the-pooled-files-tracks-and-image-counts-2026-12-23)).
On a
two-fisheye rig capture 7 candidates are within the pass bars with these
three adjustments run this way and 2 with one plain solve at the first two
and the passes with their decisions at the third. Each of these adjustments
is several solves, and over twelve captures the seed takes about three times
as long as with one plain solve per rung
([measurements](seed-hypothesis-loop-measurements.md#the-widen-and-the-pool-as-solves-without-decisions-2026-12-22)).

Every
other adjustment before the scan is one plain solve over every selected
observation, with nothing set aside and no image resected (the passes with
one pass and every decision step off): a window seed from a factorization or
a ray pair, the adjustment after every third image of the growth loop, and
the adjustment of a grown probe of the capture.
There the cameras may still be misplaced, and the observations the passes
would set aside are the ones that show it. With these three as solves
without decisions as well, the same rig capture has 5 candidates within the
bars rather than 7, so they stay plain.

**Lattice.** The scan's focals are rungs of one lattice per capture,
`max(w, h) * 1.15^k` px for integer `k`, kept inside the scan band (the
field-of-view band of [focal-vote.md](focal-vote.md) under an equidistant
context; the pinhole plausibility floor `0.3 * max(w, h)` and no upper bound
otherwise). The structure-free focal (the pinhole vote, the equidistant
verdict, or the nominal probe focal when there is no vote) chooses only the
WINDOW: the 5 rungs nearest it, shifted to stay inside the band. A vote that
moves by less than half a step from its nearest rung moves no scanned focal,
and two votes either side of a midpoint scan windows that share 4 rungs.
The scan spread, the difference between the highest and the lowest inlier
fraction of the window's rungs, is measured over this window. It orders
the pass's attempts ([Ladder dedup](#ladder-dedup)) and is recorded with
each candidate; no bar is set on it, and neither the commit bar nor
qualification reads its size.

**Extension.** The release's scan starts from the window's readings at a
light adjustment budget. They are the readings the scan spread is
measured over, from the same poses, posed set, selection and budget, so an
attempt whose spread was measured keeps them and the release does not
evaluate the window again. When the best rung is at an end of the window, the scan
adds the next rung past that end and repeats, until the best rung is
interior, 3 rungs have been added on that side, or the band ends. A window
that only sat too low or too high is extended past its peak this way.

**Winner.** The REFIT BAND is every rung of the extended scan within 5
points of inlier fraction of the best rung and at most 2 rungs from it, so
at most 5 rungs. Each is refit at a heavier adjustment budget, and the best
refit wins. The structure-free focal breaks a tie only: among the refits
within half a point of the best one (`SFMTOOL_REFIT_TIE`, default 0.005), the
rung nearest it in log-focal wins. Because the tied rungs are lattice rungs,
the vote moves the winner only by crossing the log-midpoint of two of them.

**Release.** The release walks the focal from the winner with a free-focal
adjustment, at most three rounds, and stops when the focal moves by under
1% or goes below the focal floor. It keeps the latest round whose inlier
fraction is within half a point of the best seen, the winner's own
included. The winner is a lattice rung rather than an optimum in focal, so
on a flat-topped scan a walk that ties it is kept, and a walk that loses to
it by more than the tie is not. The release reads the same
`SFMTOOL_REFIT_TIE`.

A walk is expected to stay within 15% of the winner, one lattice step. A
walk that leaves that range is followed to its end, and the state it kept
stands only when both of these hold; otherwise the release keeps the state
it had before the walk left:

- the walk settled, meaning a round moved the focal by under 1%. A walk
  into the affine collapse does not settle: its focal grows every round;
- the kept state's inlier fraction exceeds the winner's by more than
  `RELEASE_LEAVE_SIGMAS` (3) standard errors of the winner's fraction,
  `sqrt(p (1 - p) / rows)`, both fractions counted over the same rows.

The scan's ranking can be off by a rung: two neighbouring rungs whose
refits tie are told apart by the structure-free focal only, and the release
from the wrong one then moves more than a step. Over the fleet's replayed
scans the rule keeps five such walks, each ending nearer the reference
focal, and no walk that ends further from it
([measurements](seed-hypothesis-loop-measurements.md#a-release-that-leaves-the-scans-range-2026-12-23)).

The half-point tie and the release's tying-step rule were set on the two
ground-truth captures, `SeoulBull` and `KerryPark480`
([measurements](seed-hypothesis-loop-measurements.md#pick-stability-after-milestone-b-2026-10-09)).
Across the eight captures with an approved ground truth, the seed's pick
with these rules and the other pick-stability changes agrees with the
ground truth on 8 of 8, against 4 of 8 for the scripts before the changes
on the same files
([measurements](seed-hypothesis-loop-measurements.md#pick-against-the-ground-truth-captures-2026-10-09)).
The scan takes part in one of the four changed verdicts: on `DnDTabletop`,
where the choice among seed groups also changes the first candidate, the
pick released 5.8% over the true focal before, from the vote's refit point,
and 1.3% under it after, from a lattice rung. No pick fails on its focal
after.

**`edge_scan`.** The flag is set when the extended scan still peaks at its
top rung and rises to it monotonically (no drop of more than half a point),
which is the upward affine escape: the inlier fraction keeps improving as
the focal grows, so the structure does not bound the focal from above. A
peak at the bottom rung sets no flag.

## Ladder dedup

A pass runs its exploration over successively thinned working sets and
ends with several finalists. They are ranked by score (scan spread,
then coverage: posed count times capture reach, saturated at 60%; an
attempt with fewer kept frames than the commit bar's posed count has no
scan and a spread of zero) and de-duplicated: a finalist
whose relative rotations agree with an already-kept one within the
pose-noise scale (median relative-rotation disagreement at or below 5°
over the frames they both pose) collapses into it, and the better-scored
copy stands for both. Finalists with disjoint posed sets, or fewer than
two shared frames, never collapse.

That is dedup, not judgment: it removes one answer found twice and never
chooses between two different ones. Everything surviving it commits.

## The pool

With `SFMTOOL_SEED_POOL=1` (off by default) the seed also builds candidates
from small sets of images. It covers the capture with overlapping sets of up
to 20 images, walked over the covisibility graph, and solves each set twice: a
finite near-field candidate, and a rotation-only fit relaxed up to the
fill-in, on a more compact set of its own. Two candidates
that share enough posed images are compared on their poses there, and
candidates that agree are grown into groups, each in one merged frame. A group
has at least two members, a candidate belongs to at most one group, and at
most `MAX_GROUPS` (4) groups are grown. Groups are ordered by the summed
weight of their members' agreements (`scripts/seed_pool.py`).

Every group is adjusted jointly and committed as a `pooled` candidate of its
own. The agreement compares poses and reads no focal, so several candidates
with the same wrong focal can agree and outweigh a group that is right, and
the order of the groups does not say which one is right: the second, third and
fourth groups are within the pass bars about as often as the first
([measurements](seed-hypothesis-loop-measurements.md#every-group-of-the-pool-as-a-candidate-2026-12-31)).
Two groups share no member but may pose some of the same images, in the same
or in another geometry. The manifest's `pool` block lists the groups in order,
and `pooled` lists the index of each one's candidate in the same order; a group
whose adjustment fails has an entry with no file, and the others are still
written. The `pooled` candidates have no focal scan, do not qualify and are not
measured by the evaluation battery.

The joint adjustment (`joint_merge` in `scripts/seed_cover.py`) solves a group,
checks each member's images against the result, and when the check refuses a
member or a single image, solves once more without them. The second solve starts
at the state the first ended in: its poses, its camera and its points. The
points' positions in the merged frame do not belong to the adjusted poses, and
a solve started from the two together can turn members away from the rest
([measurements](seed-hypothesis-loop-measurements.md#the-second-solve-of-a-joint-adjustment-2026-12-31)).
The second solve's tracks are joined again from the kept members, so a point
that only refused members or images held is left out, and two points that only
a refused member joined both start where the joined point ended. Every point of
a joint adjustment is a finite position in both solves: the members' points at
infinity are left out of it, and none becomes a direction. A point the first
solve leaves without a position is not given to the second. The check after the
second solve is recorded and refuses nothing.

## Rank

Each committed candidate records its released focal, released inlier
fraction, capture-level coverage reach, scan spread, confidence flags,
and the log-focal distance between its release and the bias-corrected
capture-level vote. A candidate QUALIFIES when the structure-trust gates
all hold: the commit bar's posed count, a focal scan having run on the
candidate (the rotation-only, merged, pooled and relaxed members have none
and do not qualify), the release inside the corrected vote band, and no
edge-scan or near-static-seed verdict. The commit bar's posed count is
`min(8, cap - 1)` kept frames for the core cap `SFMTOOL_SCAN_CAP`
(default 8, so 7 frames): the probe grows a seed group to the cap, and a
bar equal to the cap fails on the first frame lost in growth.

The commit bar that decides whether an attempt's outcome commits and whether
the ladder stops early is that posed count and an exploration reach of 60% on
the pass's own covisibility graph. The reach part steers exploration only: an outcome under it
is not refused but kept as one of the attempt's fallbacks, which the outcome
order compares by reach first, and the pass goes on to thinner working sets.
Qualification does not read reach. Reach says how much of the capture a solve
connects to, not whether the solve is right: a window that does not fix the
focal and a sound one can connect to the same share of a capture. A seed
window of a few frames on a capture of a few hundred
images connects to a tenth of it or less, and on smaller captures the
candidates' readings spread across the range, so a bar on reach would refuse
every candidate of a large capture and sit beside some candidate's reading on
the others. The recorded coverage reach, which the manifest carries and the
`narrow_reach` flag reads (set under 30%, and not a blocking flag), is measured
on the CAPTURE-LEVEL covisibility graph, the full admission's, for every candidate
alike, so a complement's smaller admission does not deflate the answer for a
solve that genuinely spans the capture.

The rank is the recorded order of the set: the first qualified candidate
first, commit order otherwise. It is ADVISORY and decides nothing.
Ranking, refusal and trimming belong to the selection pass that reads
the stored evaluation evidence, see
[seed-candidate-evaluation.md](seed-candidate-evaluation.md).

The pick is sensitive to sub-percent changes in the member shapes of the
cluster-patches file it reads: on `KerryPark480`, moving under 0.4% of the
kept members to shapes of higher ZNCC changes which candidates are committed
and which pass against the ground truth, and two such files that differ in a
few dozen members give a first qualified candidate that fails and one that
passes
([measurements](../patch/cluster-patch-refinement-measurements.md#subset-with-the-loop-as-the-default-2026-10-09)).
The rank does not cause it: the first candidate is the first pass's, and the
change enters that candidate's own exploration and reaches every later pass
through the complement queue
([measurements](seed-hypothesis-loop-measurements.md#pick-stability-under-small-changes-to-the-cluster-file-2026-10-09)).
Member order, the vote's single draw per pair, the commit bar equal to the
core cap, a scan grid centred on the vote, the first-tried choice among seed
groups and a resection floor read on every trim round do not reach it: each is
replaced by the rule its section above states, the last by the trim rule of
[rotation-locked-resection.md](rotation-locked-resection.md#mechanism). On the
22 perturbed files of the two ground-truth captures the first candidate
changes on 10
([measurements](seed-hypothesis-loop-measurements.md#reach-and-retry-floors-without-a-fixed-count-2026-10-10)):
on `KerryPark480` the dropped members change which skeleton images the
rotation core resects and which frames the widen admits, and on `SeoulBull`
they cost one seed group a frame, which leaves its reach under another
group's, and the outcome order puts that group first. Those
stages read the evidence the dropped members carried, and a first candidate
that never moves under a 0.3% change of the cluster file is not a goal of
this stage.

None of the signals qualification and the rank read compares a candidate's
photographs resampled into its patches. A photometric candidate score that
gates qualification and orders the rank is proposed in
[seed-photometric-candidate-score.md](../../drafts/seed-photometric-candidate-score.md).

## Product

`sfmr/candidate_solves/` is the product: one `h<NN>.sfmr` per committed
member and a `manifest.json` naming them, self-contained, with no other
file to read and no stamp in any path. Members are the finite
candidates, the rotation-only far-field layers, the relaxed siblings
those layers commit (see
[seed-relaxation.md](seed-relaxation.md)), and, when it runs, the candidates
of [the pool](#the-pool), in commit order.

A member's release is release-grade: poses and points, no consensus
bitmaps and no patch frames. The artifacts are written under the
capture's own camera model, so a fisheye capture's members densify and
reproject through the equidistant context, never the pinhole default,
and a member carrying a released lens stamps that lens.

Because a release carries no patch frames, nothing reads its patches before
the choice or moves the chosen member's patches to a finer resolution after
it. A cluster file written with `--piecewise` stores per-cell displacements
([cluster-patch-refinement.md](../patch/cluster-patch-refinement.md#piecewise-refinement)),
and [cell-plane-normals.md](../patch/cell-plane-normals.md) turns them into
patch normals once poses exist, but the seed reads neither. Frames built from
them behind a precision gate are proposed in
[cell-plane-normal-precision-gate.md](../../drafts/cell-plane-normal-precision-gate.md), a photometric score that reads them in
[seed-photometric-candidate-score.md](../../drafts/seed-photometric-candidate-score.md), and the
coarse and fine resolutions the score and the chosen member use in
[two-tier-patch-density.md](../../drafts/two-tier-patch-density.md).

The manifest carries the run's stamp, the coarse admission's population
figures, the vote block with the admission the referee measured on, the
advisory rank's first entry, and one entry per member: its model, its
camera and focals, its metrics and flags, the admission its solve ran
on, the frames it was seeded from and the frames it posed, and the
evaluation block the battery attached (see
[seed-candidate-evaluation.md](seed-candidate-evaluation.md)).

The directory is replaced whole. Releases are written into a staging
sibling as they are committed, the manifest joins them there, and only
then is the destination removed and the staging directory renamed onto
it. A reader therefore sees the previous product, or nothing, or this
one, and never a partial set or a manifest naming a release that is not
there.
