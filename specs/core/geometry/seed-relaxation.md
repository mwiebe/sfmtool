# Seed Relaxation

A rotation-only member claims bearing without range: one rotation per frame,
every camera centre at one point, and one direction per cluster its model
explains. The observations that model REFUSED are the near points, and over a
frame pair they carry the pair's baseline. The relaxation turns those refused
rows into camera centres and finite depths, fills the result in from the source
clusters the member's admission never held, reads a lens on it, and ships it as
a member beside the original.

The rung runs on every committed rotation-only member, at group scope and at
capture scope alike. It changes nothing about the member it reads: the
rotation-only entry, its release file and its channels stand, and the relaxed
member is a new entry.

## Release the lens on the bearings

A pure rotation between two frames maps rays to rays, with no depth in the map,
so the bearings a rotation-only member already carries are by themselves
evidence about the lens. Reading them costs one adjustment with every point
marked at infinity, which freezes every translation and leaves the rotations,
the focal and a radial spline in the solve.

The reading is taken only where the member's base chart is the chart it
corrects. A fisheye chart is a nominal design target a real lens misses by
shape no focal absorbs, and a release over that field corrects a chart that is
wrong by construction. A perspective chart is what a rectilinear lens is built
to be: such a member is either nearly right already, or wrong in a way its
admission (mostly refused rows, which is to say parallax) cannot tell apart
from a focal error, and the release would shorten the focal to absorb the
parallax. So the gate is the base chart.

Where the gate opens, the member's base camera is promoted to its base's
radial-spline model with an all-zero spline. That promotion is the same map bit
for bit; what it does is allocate the coefficient slots the release needs. The
solve releases the focal and the spline together, since under the
centre-anchored gauge the spline cannot express a central-scale correction. On
success the released camera and the refined rotations are both adopted, and
every cached ray and the member's angular bound are re-derived through the new
camera. A solve that raises, or that comes back with no finite residual, is a
refusal: the base camera stands and the record says so.

## Read baselines from the refused rows

The graph is the member's covisibility graph over its WHOLE admission: its own
inlier rows plus the observations the rotation model refused. A pair fit that
reads only the inlier set has no parallax residue to anchor on. Two frames are
an edge when they share at least the rotation channel's own floor of clusters.

With the member's rotations held, the baseline `b = c_j - c_i` is coplanar with
every point's two world rays: `b . (u_i x u_j) = 0`. The normal `u_i x u_j` has
norm `sin(parallax angle)`, so a row's weight is literally how much baseline
that point saw, and a row inside the member's own angular consensus bound
carries none: inside the bound the two rays are the same ray. Those rows are
DROPPED rather than down-weighted. An edge with fewer than three rows past the
bound states no direction and is not an edge.

The direction is the null space of the retained rows, refitted on its own best
fraction for the trim rounds the pipeline's rotation fits use. Its sign is
fixed by cheirality: with one centre at the origin and the other at `+d`, the
direction that puts more points in front of both cameras is the one kept.

Each edge is trusted in proportion to how much baseline its rows saw and how
cleanly one direction explains them: the count of rows past the bound,
discounted by the null space's own conditioning and by the cheirality majority.
All three come out of the edge's own solve, and the whole graph is one call of
[the baseline-direction operation](baseline-direction.md).

## Read the relative scale off the depths

A direction fixes a pair's geometry only up to how long its baseline is, so the
two-view depths the pair's own solve implies are in units of THAT baseline. A
cluster two edges both see from the same frame therefore carries two depths for
one world distance, and their ratio is the ratio of the two baselines. That is
the relative scale the directions cannot state, and it is read off the same
rows the direction was read from: the rows past the member's angular bound that
triangulate in front of both cameras.

The whole graph is one fit of `log z(edge, frame, cluster) = D(frame, cluster)
- x(edge)`, with `x` the log baseline length and `D` the log world depth. There
are as many `D` as clusters seen, and they are eliminated rather than solved
for -- each sits at its own weighted mean over the rows that saw it -- which
leaves a system in the edges alone whose operator is a pass over the rows and
never a matrix. Rows are reweighted for a fixed number of rounds by the inverse
of their own residual, floored at the median residual, so a wild depth stops
carrying the fit. An edge that shares no cluster with any other edge states
nothing relative and is left without a length rather than given one.

## Average the translations

The centres minimize `sum_ij w_ij || P_ij (c_j - c_i) ||^2 + a_ij (d_ij . (c_j
- c_i) - s L_ij)^2` -- the part of each baseline that is NOT along its measured
direction, and the part that is against the length the depths measured -- under
two gauges: the scale gauge `sum_ij w_ij d_ij . (c_j - c_i) = sum_ij w_ij` and
the shift gauge `sum_j c_j = 0`. Those are exactly the two freedoms the
pairwise readings cannot see, so fixing them adds nothing and removes the
collapse to a point. The lengths are RELATIVE, so the scale `s` that turns them
into distances is an unknown of the fit and is eliminated: the length half
states proportions and never a gauge. An edge without a length has `a_ij = 0`
and constrains only its direction.

Each half is reweighted for a fixed number of rounds by the inverse of that
edge's own residual in that half, so an edge whose direction or whose length
the rest of the graph contradicts stops carrying the solve. The floor of each
reweighting is the median residual of its own half, which is the graph's own
scale rather than a number set here.

The averaging runs over the largest connected component of the graph the
baselines describe, and solves the one part of it whose relative scale the
edges fix ([which frames are solved](translation-averaging.md#which-frames-are-solved)).
Every frame of that part is placed at once: no frame is chained onto a single
neighbour, so a short baseline cannot set the scale of everything past it. The
component's other frames are LOOSE and get no centre here. They stay unplaced,
like the frames outside the component, until the graduated structure resects
them ([below](#graduate-and-adjust)).

### The constellation is what the form sends to zero

The objective is a quadratic form on the stacked centres, and the true centres
send it to zero: at them every baseline's perpendicular part vanishes and its
along part is exactly its relative length. So the solve is `argmin x' B x`
under the scale gauge, read off the form's own spectrum, rather than a linear
system posed against `B`. Where the form is positive definite the two are the
same answer. Where it is singular they are opposites, because the
pseudo-inverse returns the part of the answer ORTHOGONAL to the null space,
which is the one part the measurement does not carry.

How many directions the form leaves null is the graph's own reading, counted at
the numerical rank tolerance and nothing set here. One of them is the
constellation. A graph whose baselines all point the same way, which is what a
camera moving along a straight line produces, leaves one more per free spacing:
the perpendicular part is empty for every arrangement of the cameras along the
line, so only the total scale is fixed by the gauge, and six exactly colinear
directions leave five null directions where a general graph leaves one. The
relative lengths remove exactly those, because moving a camera along the line
changes the along part even when it leaves the perpendicular part alone.

**The null space is the constellation only when the whole of it is shared.** A
frame whose edges do not between them fix where it sits -- one edge and no
length for it is enough -- moves freely at no cost, and a constellation read off
a null space containing that motion would put the frame at no distance in
particular. Such a frame is outside the part that is solved, which is chosen
from the graph before any arithmetic on the directions, so it cannot change the
centres of the others. A part whose own null space holds more than its scale has
no solution ([the answer is the null
space](translation-averaging.md#the-answer-is-the-null-space)), and then no
frame is placed.

The relaxation's census holds what each member's own form said: the largest
eigenvalue, the two smallest as fractions of it, their ratio, how many
directions were left free, which frames were loose and whether the centres were
read off the null space -- once for the directions alone and once with the
lengths in -- beside how many edges stated a length at all. The number of edges
the centres place backwards, the median residual and the median length along the
direction are over the edges between placed frames. A graph with no solution
refuses the member, and its reason in the census says whether a direction was
left free with no length stated.

## Fix the orientation

Pairwise directions determine the constellation up to the point reflection
`c -> -c`. That reflection is exact: the angular least-squares estimate is
linear in the centres and its matrix does not contain them, so negating every
centre negates every point and every depth and changes nothing else. One pass
therefore describes both orientations, and the second is arithmetic that is
already known.

Structure sitting in FRONT of the cameras is the one physical statement that
separates them. The bit is read as a cheirality vote over the observations of
every cluster two placed frames see, each cluster weighted by its own widest
ray pair: a cluster's cheirality statement is worth exactly the parallax it was
measured with, and a cluster inside the member's bound is a bearing whose depth
sign is a coin toss. A negative vote reflects the constellation. The vote per
observation and the unweighted front fraction's distance from a half are both
recorded beside the verdict.

## Graduate and adjust

Every cluster the placed frames see is estimated by angular least squares and
admitted as FINITE when its own widest pair of rays subtends more than the
member's angular bound and it lands in front of every camera that sees it. The
rest stay bearings.

The averaging gives the centres up to scale, so which unit they are in says
nothing about the scene. The first round puts them in the scene's own unit as
soon as its points are estimated: the centres and the points are divided by the
median distance from a placed frame to a point it sees, one reading per
observation. Every later stage keeps that unit, so multiplying every starting
centre by one factor gives the same member, up to rounding. The estimation and
the resection scale with the centres and need no unit; the adjustment does. It
damps each coordinate of a point by a multiple of that coordinate's curvature,
or of `1e-12` px² per squared unit where the curvature is less, and the
curvature falls as the square of the point's distance. A point whose rays fit
best at infinity moves further off at every step, and where it meets that least
curvature depends on the unit. The start is far from the solution and the solve
can end at its iteration budget, and a difference there is then still in the
poses at the end. The pose estimate behind the images the late release's passes
resect also reads the unit, where the lengths are small.

The median is over distances to points and not over distances between centres,
because a rotation-only member can come from a camera that mostly turned in
place, whose centres nearly all sit at one point. One misplaced centre moves few
of the readings in a member of many frames. In a member of three to six it can
move the median several times over, which is little against the hundreds of
millions of units at which the least curvature acts. Where no point is finite
there is no such distance, and the centres stay in the averaging's unit. Both
rounds' adjustments then hold directions alone, which state nothing about a
frame's translation, so they leave every translation as it was in any unit. A
point the fill-in then finds finite is adjusted in the averaging's unit.

The unit removes the scale and not the sensitivity of the solve to its start.
A change in the last digits of the centres, a factor of `1 + 1e-9` or any
factor that is not a power of two, can still move a member whose solve is far
from converged.

Any frame the graduated structure can resect is then placed, rotation locked,
and the structure re-estimated; the adjustment follows, over the member's whole
admission on the placed frames, with the at-infinity points marked so they stay
directions and contribute rotation only.

A second round repeats the graduation and the adjustment, because a point the
first round could not place may clear the bar once the centres have moved.
Each round's adjustment is one plain solve over every observation, with
nothing set aside and no frame resected
([bundle-adjustment.md § The passes](bundle-adjustment.md#the-passes), one
pass with every decision step off): the centres come from pairwise directions
on a rotation-only start and may be misplaced, and the observations that fit
worst are the ones that show where.

The round KEPT is the one whose own admission it reprojects through best. A
later round adds frames and points, but it can also chase a re-estimation the
geometry did not support, so the choice is a reading and not a preference.

## Fill in clusters by radius

A seed candidate is built from a small number of large-radius clusters, and
every stage above reads only that admission. The clusters it left behind are
not worse evidence, they are FINER evidence: a smaller feature localizes
better, and the reason it was dropped is that the bootstrap needed an unaliased
basin.

The identity between a member observation and a source-file member is exact and
needs no geometry: both carry the image index and the feature index, so a
member row is a file row by `(image, feature)`. A CANDIDATE is a source cluster
that at least two placed frames see and that the member's admission never held.
Its radius is the seed's own reading, the refine radius times the mean of the
stored affine's two column norms, a cluster taking its widest member's, so
"radius" means here what it meant when the admission was drawn.

Candidates are banded by radius in units of the member's own admission floor,
the smallest radius its admission holds. The bands are octaves down from that
floor, and the top band is open above it: a member's admission is a group-local
top-N over its own images rather than a capture-wide radius bar, so a cluster
coarser than the floor can be outside it, and it is the coarsest evidence
there is. How many octaves the grid runs to is a fleet-derived constant, the
pooled first percentile of candidate radius over the floor, and it ships with
its derivation so a later fleet re-derives it rather than re-tuning it. A
per-member percentile would change the band count per member and make two runs
of the same member incomparable.

The join, the candidate rule, the radius reading and the band each candidate
falls in are one operation:
[source clusters](../analysis/source-clusters.md), which the relaxation calls
once per member with the band grid it derived from that constant.

A band admits its WHOLE population: every candidate whose radius falls between
its edges. There is no count to choose, because the population a band stands
for is the band. A count admits a fraction of a band instead, and which
fraction differs per member, since a member's supply within one octave is a
property of its own capture: the same number is one member's whole band and a
small part of another's, so what it keeps is a sub-band nothing states. What
bounds the work is the member's own candidate supply and the number of bands.
A caller that has to bound it by something else may set an absolute count per
band; the band is then taken coarsest first with the cluster id breaking ties,
which is the order the whole band is admitted in anyway, so the result stays a
stable function of the file.

Per band, in order from coarsest to finest: the band's clusters are estimated
at the current poses and lens, admitted finite under the same three rules the
graduation uses plus a reprojection bound of 4 px (the adjustment that follows
sets nothing aside, so a point that reprojects worse is kept out before it
joins), and then one adjustment, a plain solve as in the rounds above, runs over
the extended state with the LENS HELD. Holding the lens is the point of running
it between the bands: the band that just joined is absorbed by the geometry and
not by the camera, the next band is resected against refined structure, and the
lens is asked once, at the end, on all of the evidence.

The added rows join the member's admission and stay OUTSIDE its membership, so
the member's own inlier set -- which every reference-free reading of the
rotation-only member is taken on -- is unchanged. Their cluster ids are the
extended member's own and continue after the member's; they are not ids of the
source selection.

## Reconcile the points that rest on one measurement

A feature detector emits one stored feature per dominant orientation it finds
at a detection, so one corner at one scale enters the feature file two, three
or four times at the same pixel and the same affine scale. The matching gives
every descriptor to at most one cluster, so those rows are matched into
DIFFERENT clusters, and the state then tracks several points resting on one
physical measurement. Nothing below can tell them apart: each reads as an
independent track, so a rule that thins observations sees several fragile
points where the evidence states one.

The relation is read per image. Two rows are ONE DETECTION when their stored
pixels are bit-identical, which is the detector's own statement that it found
one place twice, and it needs no tolerance. Two rows of DIFFERENT clusters at
distinct pixels are one place when their centres are within a fraction of the
SMALLER row's refined unit scale and their feature radii agree to a tenth of
the larger. Both readings are the ones the hand-over already takes: the feature
radius off the stored affine, the refined unit scale that radius over the
refine radius. A fixed pixel bar would not be a scale statement, since the same
bar is a fraction of a coarse feature's unit scale and several times a fine
one's; stated in unit scales the relation reads the same in every band. The
fraction is read off a measured population and ships with that derivation, so a
later reading re-derives it rather than re-tuning it, and the radius agreement
is the bar that keeps the relation about one place rather than about a feature
sitting inside a coarser one, which is the hand-over's relation and not this
one.

A TANGLE is a connected component over that relation, and its UNION TRACK is one
ray per distinct detection over every row of every member. The union is solved
at the state's own poses and lens, floored at the member's angular consensus
bound with the cheirality refusal on, which is the same point estimation every
other stage takes. Deduplicating by detection is what makes it one ray: the
several rows at one detection are one measurement under several orientations,
and left in they would vote two or three times for the same ray.

Each tangle is then decided on what the union says against what the state already
held:

* Where the union's rays are one ray to within the member's own bound it
  measures a direction and no depth. The tangle MERGES to that bearing, and doing
  so costs nothing, because there was no depth to disagree about.
* Where the union solves finite, explains the union's own rows at least as well
  as the separate points did, and leaves every finite member within its own
  depth uncertainty of it, the tangle MERGES to that point. The residual test is
  PAIRED against the state's own fit with the member's consensus tolerance in
  pixels as its floor, and the position test is that same tolerance carried to
  depth through each member's own widest ray pair, `depth * tol / sin(theta)`.
  Neither is an absolute bound and neither is set here.
* Where the union fails one of those, each member's EXCLUSIVE detections are
  dropped in turn and the rest resolved. Where a removal restores a finite
  union under the bar the union was judged on, that member is what the
  arithmetic votes against: it is CULLED and the rest merge. This is
  drop-one-and-resolve, the shape the cheirality-minority prune already uses,
  and the best such removal is the one taken.
* Where no single removal reconciles the union the tangle is REFUSED. It is left
  exactly as it stood and counted, so the stages below read it as they would
  have. A tangle the arithmetic cannot settle is not a tangle to guess at.

A merged tangle keeps ONE point, the member with the most observations, and that
point takes the union's own solution. Every row of the tangle names it, so the
merged track carries the union of the members' observations; the duplicate rows
on one detection leave the member's admission, keeping the row on the largest
cluster, because they are the same measurement and not further evidence. A
culled member's rows leave the admission too. The retired rows leave on the
same footing as the ones a point estimation refused: neither the adjustments
below nor the writer reads them again.

The stage runs between the fill-in and the hand-over, so everything below reads
merged tracks. The hand-over's two-observation sweep judges a track that
carries every detection its members held rather than several short ones; the
re-estimation's cheirality refusal takes its minority vote over more evidence;
and a tangle of three points is thinned as one point rather than as three
unchecked pairs.

Every reading comes off the state's own rows and the affine the member already
carries, so the stage reads the member and the state alone. Where the state
holds no observations, where the member states no affine shapes, or where the
source file states no refine radius, it REFUSES: the unit scale the relation is
stated in is then unstated, and a guess at it would merge tracks on a number
nobody measured. A refusal changes nothing and says why.

## Retire a coarse observation a finer tracked one covers

Once the bands are in, the features that carried the bootstrap are no longer
the best evidence at the place they sit. A feature whose support spans many
image pixels averages over whatever detail lies under it, and where that detail
is at more than one depth its own triangulated depth is a blend of them. The
finer features the fill-in brought in state that detail directly, so the member
is handed over to them.

The reading is per OBSERVATION and not per cluster, because a footprint is a
thing in one image: the same cluster is a wide feature on the frame that sees
it close and a narrow one on the frame that sees it far. An observation's
FEATURE RADIUS is the fill-in's own reading of its stored affine, the refine
radius times the mean of the affine's two column norms. Its REFINED UNIT SCALE
is that radius divided by the refine radius, one unit of the grid the matching
refined the affine on, and its FOOTPRINT is the patch cloud's own half-extent
multiplier of that unit scale. Those are two different units: the refine grid
measures on a wider disk than the surfel occupies, and the footprint the rule
judges is the one the surfel occupies, so a feature that sits outside
everything a reader can see never retires anything.

An observation is retired where another observation, in the SAME image and on
another cluster the state holds, has its centre inside that footprint and a
feature radius at least ONE BAND finer. One band is the ratio the band grid is
already cut on, so the bar costs no constant of its own. The scale test is what
makes this a statement about evidence rather than about crowding: once the fine
bands are in they are dense enough that nearly every feature has something
smaller somewhere inside it, so a containment rule without it fires almost
everywhere and takes the fill-in with the bootstrap.

The flag is read once, against the state as it stands, and a row is flagged by
the EXISTENCE of a cover rather than by any particular one, so the order the
rows are visited in cannot change what is retired and a cover that is itself
retired is no less a cover.

A point whose surviving observations then number fewer than two is dropped, and
its survivors with it, which is the writer's own rule restated here so that
nothing downstream reads a row whose point the writer would not keep. The
retired observations leave the member's admission on the same footing as the
ones a point estimation refused: neither the adjustments below nor the writer
reads them again.

One adjustment over what is left closes the stage, with the LENS HELD, so the
geometry absorbs the hand-over before the lens is asked on all of the evidence.
It is a plain solve as between the bands, since the member is not at its answer
yet: the late release, where it runs, and the
[final adjustment](#adjust-the-poses-and-the-points-in-passes) come after it.
Where nothing was retired there is nothing to absorb and the state is handed
straight back.

Both units come off the affine the state already carries, so the stage reads
the member and the state alone: no workspace, no feature directory and no
second file enter it, and the same member relaxes the same way wherever its
arrays are held. Where the state holds no observations, where the member states
no affine shapes, or where the source file states no refine radius, the stage
REFUSES: the footprint is then unstated, and a guess at it would retire
evidence on a number nobody measured. A refusal changes nothing and says why.

## Release the lens when the finite count clears the settling bar

The late release is one adjustment over the filled-in state with the focal and
the spline both open. By then the near points have depth and the parallax is
explained by the geometry instead of being pushed into the focal.

On the fisheye chart it always runs: that family's released focal is settled
from the first reading. On the perspective chart it runs only when the filled
state's finite-point count clears the SETTLING BAR -- a fleet-derived count
below which a member's released focal is still moving from band to band by more
than the focal vote's own spread. The bar is a population statement about how
much finite evidence a lens reading needs, and it ships with its derivation
beside the ring constant.

The knot count is per chart: the fisheye chart's is wider than the seed's own,
the perspective chart's is the seed's. Before the solve, the current lens is
RE-EXPRESSED on a spline of that knot count. The spline correction enters the
map linearly, so the coefficients that make a k-knot camera reproduce a given
map are one linear least squares over the basis, and the basis columns are read
from the model itself. A camera re-expressed this way starts where it ended
rather than at the base model, and a base camera re-expressed at any knot count
gives exactly zeros.

A release that raises, that finds no spline domain, or that comes back with no
finite residual is a refusal: the previous camera and state stand.

## Re-estimate every point

The two adjustments that release the lens, on the bearings and on the relaxed
state, run in passes, which set observations and points aside, and a point set
aside is not solved with the poses and the lens it is written beside; a point
that graduated on rays that do not cross carries a depth nobody measured. Both are re-read in
one pass at the final poses and the final lens, before anything is written.

Every point is re-estimated by least-squares midpoint over its own observing
rays. The angular floor is the pixel bar carried through the equivalent focal
of the camera in use, so the bound moves with the lens the state settled under.
A point whose widest ray pair does not clear that floor becomes a bearing, so
does one that lands behind a camera that sees it, and so does a single-view
point -- whose direction is nonetheless measured, and is its own observation's
ray.

A point lands behind a camera when the observations that state it disagree, and
that disagreement is usually one observation's: a revisit frame's wrong match
puts the point behind itself while every other view of it agrees. The refusal
is therefore read PER OBSERVATION. Where the observations that see the point
behind them are a strict minority, they are dropped and the survivors are
re-read; the point keeps the depth its agreeing views measured, and the
observations it refused leave the member's admission. Nothing downstream reads
them again: not the adjustment held between the bands, not the late release,
not the final adjustment, and not the writer, so the released file states a
point over the observations it was solved on and no others. Where they are not
a minority the point is the bearing it always was and its observations stand.

The pass, and the per-ring estimation of the fill-in, are the point
estimation operation with the relaxation's settings
([triangulation-rules.md](../reconstruction/triangulation-rules.md)).

## Adjust the poses and the points in passes

Whether or not the late release ran, the member then gets one last adjustment
of its poses and its points, with the LENS HELD. The plain solves before it
leave two errors in the poses. A mismatched observation pulls on them, since a
plain solve sets nothing aside. And a point that was marked a bearing while the
poses were still off stays a bearing through every solve, holding the cameras
that see it to a direction its rays do not agree on.

This adjustment is [the passes](bundle-adjustment.md#the-passes) at their
defaults, over the member's whole admission on the placed frames, with the
[free
points](bundle-adjustment.md#free-points-inverse-depth-and-the-storage-decision)
crossing. The passes set observations and points aside at the noise level they
measure, and read them again after each solve. The crossing solves each point
in inverse depth and stores it as a position or as a bearing by its own
observations, so a point marked wrongly no longer constrains the poses. A
member that carries both errors needs both: with the marks held, the passes fit
the poses to the bearings, and one plain solve with the points crossing still
follows the mismatches.

The observations of a point seen once are left out. Such a point is its own
ray, so its residual is zero at any poses, and where a member holds many of
them the passes read a noise level near zero, set every other observation aside
at it and end degenerate.

The lens is held because nothing after this stage reads it again, and a focal
released here drifts on a member whose parallax does not fix it.

What the adjustment decides about the evidence is a reading at its own noise
level and takes nothing out of the member:

* An OBSERVATION set aside stays in its point's track. The written file and the
  manifest's inlier fraction count it at its residual, and a later adjustment
  of the file decides on it again.
* A STUCK image, one whose pose does not fit its own observations, stays in the
  member at the pose the passes ended with, and the record names it.
* A POINT set aside was left out of the last solve, or was set aside by the
  decisions after it, so it is estimated again at the final poses under
  [the rules above](#re-estimate-every-point), its cheirality prune included,
  which is the one way an observation leaves the member here.

A point seen once is estimated again with them, and every other point keeps the
position or bearing the adjustment gave it.

An adjustment that raises, that ends degenerate, or that has no finite residual
is a refusal: the re-estimated state stands and the record says why. Otherwise
the record holds how the passes ended and after how many, the noise level, how
many observations and points were set aside, how many points crossed each way,
and the stuck images.

## State a depth only where one was measured

The re-estimation asks whether a point's rays cross at all, and the final
adjustment stores a point as a position where its observations fit one better
than a bearing. The angular floor states that two rays are DISTINGUISHABLE,
which is not the same as saying that the crossing is placed: a ray pair barely
past the floor crosses at a depth the same pixel bar moves by most of the
distance to the point, so the member would ship a position it cannot tell from
any other position along the ray. This stage reads that error and withdraws the
depth claim wherever the error swallows the depth, a depth the final adjustment
gave included. It is the last of the geometry stages, so what it reads are the
poses, the lens and the depths the member ships.

Per finite point, at the final geometry:

* `theta_max` is the widest angle between any pair of its own world rays, the
  statistic the floor rule already reads;
* `eps` is the point's own median reprojection residual in pixels, floored at
  the member's median over its finite points, so a two-observation track that
  happens to fit is not trusted below what the member as a whole achieves;
* `u = eps / (f_eq * sin theta_max)` is the RELATIVE depth uncertainty, the
  pixel error carried through the equivalent focal of the camera in use and
  divided by the parallax that has to resolve it;
* `du = u * |Z|` is that error at the point's own depth `Z`, its median depth
  over the cameras that see it.

The comparison is made at the point's own depth and not at any population
depth. Two points of equal relative uncertainty at different distances carry
different absolute errors, and it is the absolute one that decides whether a
point can be placed.

The bound is the member's own local support radius. The CONFIDENT HALF is the
finite points whose `u` is at or below its median; the radius is the median
distance to the TWELFTH nearest neighbour inside that half, and twelve is the
neighbourhood count the patch embed and the ARS normal estimator already read a
point's local surface in, so the length costs no constant of its own and means
here what it means wherever else a neighbourhood is read. That radius is the
size of the patch of surface a point belongs to, measured where depth is best
determined. A point whose depth error is larger than it cannot be placed inside
its own neighbourhood: whatever surface it samples, it is not a sample of that
surface at a known position.

A point past the bound becomes a BEARING, at `w = 0` and pointing along the
normalised mean of its own world rays. Nothing is deleted. Every point and
every observation the state holds is still in it, the point keeps its direction
and still constrains rotation, and what is withdrawn is the depth claim alone,
so a reading that later measures the point again finds all of its evidence
where it was.

Everything the rule reads is the member's own: its residuals, its rays, its
equivalent focal and the spacing of its own confident points. No absolute
length and no capture-level constant enters it, and the bound moves with the
member because the population it is read on is the member's.

Where the state holds no observations, where it states no finite point, where
the member states no equivalent focal, or where the confident half is smaller
than the neighbourhood the radius is read in, the stage REFUSES: the bound is
then unstated, and a guess at it would withdraw a measurement on a number
nobody made. A refusal changes nothing and says why.

## Report the runaway frames

Per frame, the distance to its nearest other centre, read WITHIN its own
sensor, divided by the member's own median of that distance. On a rig the
nearest camera to a left frame is its own right frame a few centimetres away,
which is the rig's baseline and not the capture's sampling, so a spacing read
across sensors would report the wrong quantity; on a single-camera capture the
two readings are the same. A frame at 1.0 sits where its neighbours do; a frame
far above it is somewhere else.

Nothing is trimmed on this reading. It is recorded, per frame and in aggregate,
and the decision is the reader's.

## Product

A relaxed member is committed through the same seam every hypothesis passes
through, so it gets a manifest entry, a release file beside the others and its
arrays in the members sidecar. Its model is `relaxed`, it names the
rotation-only member it came from, and it copies that member's scope. The
rotation-only entry gains a back-pointer to it, or, where the chain refused,
the reason.

The release carries the relaxed camera, the placed poses, the finite points and
the bearings, with the bearings stated homogeneously at `w = 0`. The
observations a point estimation pruned are not in it. Its metadata records the
released and chart focals, the spline and its domain, the early release's
verdict, the orientation and the two readings behind it, the fill-in per band,
the reconciliation's counts, the hand-over's counts and the depth reading's
counts where they ran, how the final adjustment ended and what it set aside,
the late release's verdict with its knot count, the finite and at-infinity
point counts as the depth reading left them, and the runaway aggregates. A
member either stage held or refused on carries the metadata it would have
carried without that stage, and the manifest entry is where the holding or the
refusal is recorded. The writer keeps a point only where at least two of its
observations survive, so a single-view bearing from the re-estimation is not in
the file; the record states how many those were.

The relaxed member is measured by the candidate battery on the FINITE channels,
beside its rotation-only source, so a selection pass arbitrates between the two
on their channels rather than on which model was fit.

## Determinism and options

Nothing in the chain samples, and no stage reads a clock into a record: the
same member and the same source file produce the same arrays, bit for bit. Every
ordering is stable -- edges in frame order, candidates by radius with the
cluster id breaking ties, bands coarsest first.

The rung has a kill switch, and with it off every product is byte-identical to
a run from before the rung existed. The reconciliation, the hand-over and the
depth reading have one each of their own, and with any of them off every
product is byte-identical to a
run from before that stage existed. An absolute count per band, the fisheye
knot count and a per-stage trace are the only other options; the band grid, the
settling bar and the reconciliation's positional fraction are derived constants
and are not tunable, the footprint multiplier is the patch cloud's own
sizing policy, read in refined unit scales, rather than a reading of this
chain's, and the depth reading's neighbourhood is the same neighbourhood the
patch embed and the ARS normals read.
