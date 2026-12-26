# Known gaps

Major gaps and errors found during development that were judged too complex or too
time-consuming to fix when they were found, and remain to be fixed. Each entry says what
fails, how to reproduce it, the evidence, what was tried, and why it was left. Remove an
entry when it is fixed (the commit fixing it says so).

Each entry's figure is drawn from its repro by `tools/gap_figures.py` (two are sketches, and
say so): what kentron builds wrongly is marked in red, and what it fails to build is dashed.

Smaller differences on the public corpus are tracked by the corpus runs themselves; this
log is for the root causes behind them that need real work.

## Fillets

### A rim chain narrowing to nothing: its last section started at another vertex

*Found 2026-12-22 (test `a_rim_chain_rolls_over_where_its_wall_narrows_to_nothing`,
ignored).*

No figure: the difference is a sliver of 0.078 and a flat of 0.413 in area.

A chain of rounds rolling over where its wall narrows to nothing is cut by a wedge, a ruled
loft through the 9 rolled sections. Each closed section's start vertex is chosen by
kentron's own rule (`pieces::set40::best_start`). On the last section, where the round narrows to
nothing and its vertices crowd together, the rule picks a different start from the earlier
rule (the vertex nearest the previous section's start): (−15.000005, 11, 10.495) against
(−15.00001, 11, 10). The wedge comes out 24.281749 against 24.279902, and the result has an
extra flat face (0.413), a sliver (0.078) and a face split in two; its volume is right.

- **Repro:** the test in `crates/kentron/src/blend/mod.rs`.
- **Evidence:** with the start nearest the previous section's put back after
  the loft's own choice, the wedge and the result are as before.
- **Needed:** a start rule that stays stable where a section's vertices crowd together
  (a section shrinking to nothing), within kentron's own rule.

### Rounds on a loft's edges, a tool's cut lost where it ends tangent

*Found 2026-12-23 (`pot_lid_stand/test.py` of mono0926's 3d-modeling in the public corpus).*

No figure: the rounds missing or off are 2 in radius on a part 160 long.

A smooth loft whose 10 `"|Z or |X or |Y"` edges are rounded with radius 2. Rounded together,
the network of rounds (304234.332 for four of them) is refused: the bottom arc at z = 0 has
a pcurve on the loft's valley face straying 6.25e-6 from it, against an edge tolerance of
1e-7, which the validity check's 9 samples do not catch on the loft itself, but do once
the network shortens that edge onto the stray stretch. Rounded one edge at a time instead,
each edge's rolling tool is cut from the solid in turn, and where a tool's round ends
tangent to an earlier round, the section ending there is placed by an ill-conditioned
refinement: 6.4e-7 or 2.58e-6 from the vertex, by inputs differing by 1e-12, either side
of the 1e-6 within which the vertex counts as met. Past it the section is dropped, every
region of both operands classified outside, and the cut returns the solid unchanged and
sound, unnoticed. So which rounds are made depends on the edges' order and on rounding in
the loft:

- in one order the two 80-long side edges at z = 0 get no round;
- in another, those are exact (by `tools/brute.py`'s rolling ball), but the bottom edge's
  round is off at all 63 samples, by up to 1.99;
- with edges {0, 6, 7, 8}, edge 6 before 8, edge 8's cut removes nothing or 195.19 as the
  loft's poles differ by 7e-12.

- **Repro:** the corpus script; its loft with `fillet(2.0)` on edges {0, 6, 7, 8}.
- **Needed:** loft pcurves within their edge's tolerance (or the tolerance raised to
  what they are); a section's tangent end placed by a well-conditioned rule; and a rolling
  tool that removes nothing reported, not passed over.

### Two edges of a hook rounded differently in one order and the other

*Found 2026-12-23 (`snap_fit.py` of tommasobbianchi's 3dprint-pipeline in the public corpus).*

No figure: the two results differ by 0.16 in volume, both valid.

A snap-fit hook's 9 `"|Y"` edges rounded with radius 0.5. Under the hook's tip face, 0.2
wide, are a convex edge (the tip's top) and a concave one (under the tip), whose round's
contact would fall off the tip face. Rounded with the concave edge first, its round rides
the tip's rim (volume 167.9098, area 284.825). Rounded with the convex edge first, that
edge takes the run-over path, and the concave edge then gets an ordinary corner (168.0677,
283.246). Which comes first follows the order the selector lists the edges, which follows
the union's face order: since the box's faces are listed bottom, top, sides (2026-12), the
convex edge comes first.

- **Repro:** the corpus script; or its 9 edges given to `fillet` in sorted and reversed
  order (the same two results on both orders of the box faces).
- **Needed:** edges rounded together giving one result whatever their order: the concave
  round's ride on the rim decided with the convex round known, not before it.

### A fillet run on past an edge's end that turns back, decided by a failed search

*Found 2026-12-22 (test `a_fillet_does_not_carry_on_where_the_next_edge_turns_back`, ignored).*

No figure: the shapes differ only by small rounds at a pocket's corners.

A block with a pocket, its rim's two short edges rounded (R 1), then one long rim edge:
past its ends the edge goes on into the earlier rounds' arcs on the pocket's wall, tangent,
and on down the pocket's corners. The fillet should stay on its own edge (no torus, the
pocket's corners not rounded). Before rounding the edge, `blend::with_earlier_fillets`
puts the earlier rounds back, in the order it found them, and seeks the edge again in the
result (`find_edge`). There is no explicit rule for this case: the expected result comes
only from that search failing, which it does with the earlier rounds put back in one order
and not in the other. The order follows the order the shape lists its edges, which follows
the box's face order: since the box's faces are listed bottom, top, sides (2026-12), the
search succeeds, the edges are rounded together, and a torus appears.

- **Repro:** the test in `crates/kentron/src/blend/mod.rs`.
- **Evidence:** the earlier rounds put back in the other order (or the box's faces listed
  −X, +X, −Y, +Y, −Z, +Z): the search fails and the test passes; the volume check before
  it passes either way.
- **Needed:** an explicit rule for an edge whose tangent continuation turns into an earlier
  round, telling it from a pocket's floor edges rounded one at a time (the same
  arrangement, concave), where putting the earlier round back is wanted.

### Chamfers of constant throat where the faces' angle varies along the edge

*Found 2026-11-09.*

OCCT's throat chamfers (`chamf_throat`, and `chamf_throat_with_penetration`, whose section
is a right-angled triangle with its apex `offset` inside a face) keep the throat constant
along the edge, so where the faces' angle changes along it, the distances along the faces
change too. kentron has no such chamfer: the DRAW commands turn the throat into two
constant distances, from the section at the edge's middle. That is exact where the angle is
the same all along (planes; a cylinder or a cone on a plane square to its axis: OCCT's
`bug28828_1`, `_8`–`_14`, `_17`–`_20` pass) and wrong elsewhere.

- **Repro:** OCCT's `tests/bugs/modalg_7/bug28828_2`, `_7` (a cylinder fused to a box
  tilted by 20°: the section is an ellipse), `_4` (two crossing cylinders), `_15`, `_16`
  (a box cutting through a cylinder: the edges end on the box's side).
- **Evidence:** volumes 73867.1 (OCCT 73885.9), 73772.4 (73900.4), 46677.8 (46724.8),
  50761.7 (50822.7); `_16` needs `explode` of a compound in OCCT's order of the
  generated edges.
- **Needed:** a chamfer whose distances along the faces are solved at every section from
  the throat, not given; kentron's chamfers are built from distances. About a day's work.
- **Also:** on NURBS faces, kentron's chamfer of constant distances is not exact: `_6` (a
  NURBS-converted cylinder on a plane) gives 73604.55, where Pappus gives 73604.344 for the
  triangle revolved, and kentron gets 73604.344 on the same faces unconverted. (OCCT's
  test expects 73604.1, and OCCT 8.1's DRAW gives 73670.6.) `_21` (a NURBS cone) is off
  by 4.4 in 446 298.

### A top loop filleted by more than the rounds it runs over

*Found 2026-11-22.*

![A box's top loop rounded by more than its upright rounds: kentron's corner beside CadQuery's](known-gaps/overround.svg)

A prism whose outline has rounded corners of radius ρ, its top loop (one tangent chain of
lines and arcs) filleted by r > ρ: no ball of radius r rolls round an arc of radius ρ
square to it. kentron rounds the straight runs as cylinders and each corner arc as a short
surface of revolution, and the two cylinders at a corner run on past it and cross: a crease
along the corner's diagonal (0.06 to 0.56 rad), with no tangent plane along it, which
`fillet` must not leave. OCCT's corner is smooth (its worst turn between neighbouring
normals, 0.047 rad, stays put as the spacing goes from 0.017 to 0.002: an approximation's
kink, not a crease).

- **Repro:** the figure's script, or the conformance suite's
  `fillets/top-loop-bigger-than-corner-rounds` (2 of its 20 cases pass; the others fail
  its no-crease check, by 5–8 creases or by 8–16 of about 400 scan points landing on the
  crease edges, with no normal).
- **Evidence:** on its case `227a…` (a pentagon, ρ 0.842, r 1.720) OCCT 8.1 gives volume
  564.896, area 404.868, one B-spline face at each corner from the top down to h − r; kentron
  565.150, 405.320.
- **Needed:** at each corner, sections taken not square to an edge but along a smooth curve
  leading round the corner from one straight run to the next, the ball touching the top and
  the faces round the corner; the straight cylinders stop short of it. A few days' work.

### Two rounds across a rib, a strip narrower than the classifying distance apart

*Found 2026-11-29.*

![A sketch of a rib's top in section: the exact strip between the two rounds, and kentron's second round run on over it to the first, meeting it in a crease](known-gaps/strip.svg)

A rib w wide with both top edges rounded by r just under w/2 keeps a flat strip d = w − 2r
wide between the rounds, tangent to both. The rounds are cut one after the other as tools
of a boolean. Cutting the second, its cylinder lies within d²/2r of the top all across the
strip (1e-13 for d 3e-7), and the strip's other edge, where the first round meets the top,
lies on that cylinder and within the classifying distance (1e-6) of the tool's face: the
strip is taken as lying on the cylinder, and the second round runs on over it to the first.
The solid is valid and within 1e-13 of the exact one, but where the rounds meet they make
a crease of d/r (3.8e-7 rad for d 3e-7, r 0.78), so the boundary has no normal there,
where the exact one has the top's.

- **Repro:** a box 1.5673627036553257 × 9.377949662697683 × 2.3427862842234513, its two
  long top edges (y = 9.3779…, along z) filleted by w/2 − d/2: 7 faces (the exact solid
  has 8). The conformance suite's `fillets/rib-radius-just-under-half-width` (7 of its 10
  cases fail clause B31, `properties::normals` giving none at the strip's edges).
- **Evidence:** by d, at that width: 1e-7, 3e-7, 1e-6, 1.3e-6 swallowed (7 faces);
  2e-6 and up kept, the normals at the strip's edges the top's. `properties::normals` also
  counts a face whose surface's foot of the point lies within the classifying distance of
  its boundary, outside it, as holding the point, so it finds a crease up to 1e-6 from the
  rounds' meeting edge too.
- **Fixed on the way:** an edge across a face that a fillet's cylinder touches was given
  its vertices at the edge's sample nearest the touch, not at the touch, when the sample
  fell within the tolerance of the cylinder (up to √(2r·1e-7) off, 1.5e-7 here): the edge
  between the first round and the top was 1.5e-7 off its own line, its tolerance 2.2e-7.
- **Needed:** a boolean that resolves a face narrower than its classifying distance between
  faces tangent to it, or fillets of such pairs built without the boolean (the rounds and
  the strip in one cut). Making the query count such a crease as smooth would only hide it.

### A vertex of four faces with no inscribed ball, rounded as if it had one

*Found 2026-12-02.*

![A sketch of a pyramid on a rectangle with every edge rounded: kentron keeps the apex a point, where the faces' planes moved in by the radius meet apart; the right shape splits the apex into a short ridge rounded by a cylinder closed by sphere patches](known-gaps/apex-ridge.svg)

brep-bench's `fillet/rectangular-pyramid-all-edges`: the pyramid on the rectangle from
(−10, −6, 0) to (10, 6, 0) with its apex at (0, 0, 12), all eight edges rounded to 3/2. The
rectangle has no inscribed circle, so no ball touches all four faces at the apex: the planes
3/2 inside the long faces meet lower than those inside the short ones. The right solid is the
pyramid shrunk by 3/2 (a hip roof, its apex a short ridge) grown by 3/2. kentron's fillet
rounds the apex as one corner: 851.4455 where the right volume is 848.6910. Its offset
inwards with the intersection join (`offset::shape(…, −1.5, Join::Intersection)`) keeps the
apex a point too: 253.40 where the hip roof holds 245.74.

- **Repro:** the bench case, with `blend::fillet` on all eight edges; or `offset::shape` by
  −1.5 with `Join::Intersection`.
- **Worked round:** in the bench's kentron case, the hip roof is built from its corners in
  closed form and grown with `offset::shape` (arc join), which is exact.
- **Needed:** a corner of more than three faces whose moved surfaces do not meet in one
  point split along the edges they do meet in, in the fillet's corner filling and in the
  offset's intersection join alike.

### A round riding the rim of a steeply leaning hole, left a plain round

*Found 2026-12-26.*

No figure: the difference is about 0.4 in a volume of 1422.

A wall on a plate with a hole through it leaning down towards the plate, its rim nearer the
wall's foot than the fillet's radius: the ball should ride the rim there. Leaning by 4° to
12° it does. At 15° and 20° the ride fails and the foot is rounded straight through as if
there were no hole, adding 5.794249 where the ride adds less, and **nothing says so**:
`validity::check` finds no fault.

- **Repro:** `a_round_at_a_walls_foot_rides_the_rim_of_a_hole_leaning_through_the_wall` in
  `crates/kentron/src/blend/runover/mod.rs` with 15° or 20° for its 8°.
- **Evidence:** at 15° the pieces built in `by_booleans` do not close; at 20° their open end
  is not planar.
- **Needed:** those pieces closed at steep leans; and, whatever the ride does, a refusal in
  place of the plain round where the ball would run into the hole.

### A round riding a rim along a curved foot, its sections not refined

*Found 2026-12-26.*

No figure: the error is 2.55e-3 in a volume of 3828.

Riding a hole's rim at the foot of a turned wall, the round is interpolated through a fixed
64 sections round the foot (`directly` in `crates/kentron/src/blend/runover/mod.rs`), of
which each stretch on the rim gets about six.

- **Repro:** brep-conformance's `fillets` family `fillet-rides-a-hole-rim-in-a-turned-wall`.
- **Evidence:** the volume's error by the number of sections: 32, +0.84; 64, +2.55e-3; 128,
  −1.87e-3; 256, −9.4e-5; 512, −6.4e-6.
- **Needed:** the surface checked midway between sections and sections added until it holds to
  a stated tolerance. Not a larger fixed number, which only moves the error.

## Offsets and shells

### A revolved profile's offset cut along its seam plane

*Found 2026-11-09.*

Partial solids of revolution whose side planes move off a pole or apex on the axis are
offset as the whole solid of revolution's offset cut by the side planes' moved
half-spaces (offset/revolved.rs): moving the faces one by one, keeping the topology,
cannot drop the pole. One case still fails: OCCT's `tests/offset/faces_type_i/F3`, an
ellipse-and-polyline profile revolved 270° and hollowed by 1 inwards, open at the side
where the revolution starts. The boolean cutting the offset revolution by the moved wedge
misses: swept from the open side (its seam on the plane cut along) it leaves the solid
whole; swept from the other, it leaves 11497.9 and an unsound solid, where the exact inner
solid is 9585.3. The thick solid then fails ("an offset leaving nothing").

- **Repro:** `tests/offset/faces_type_i/F3`; the same profile revolved 90° (`E8`) and
  cut by planes on the far side of the seam works.
- **Evidence:** the exact wall is 3570.082 (Pappus' theorem on the profile and its offset,
  the moved side plane integrated over the angle); OCCT builds no wall (its result is the
  source, in OCCT 8.1 too).
- **Tried:** sweeping the revolution from a profile turned into the middle of the turn
  the solid leaves out (seam away from both planes): the booleans then miss in other cases
  too (E8, shape_type_i A5).
- **Needed:** the boolean of the offset revolution (an offset surface of a surface of
  revolution) and a plane through its axis made reliable.
- **Also:** `faces_type_i/B5` (a 270° cone, both side planes removed, outwards) is 3.4e-5
  off the exact 282.0365: the moved cone face's area is 5e-5 too large.

### Wire offsets around a ragged end of tiny sharp turns

*Found 2026-11-09.*

An open wire (one B-spline) ending in a cluster of tiny, sharply turning stretches (cut
at curvature extrema into pieces 0.02 long, curved tighter than the offset distance): their
offsets fan out into swallowtails crossing nearly tangentially, and the contour is not cut
where they cross. The parts closing the contour there pass a hair (3e-4 of the distance)
inside the round of a neighbouring point, so they were dropped and the offset was empty;
they are now taken where nothing else closes the contour, and the result is close but not
exact.

- **Repro:** OCCT's `tests/offset/wire_unclosed_outside_0_005/B6`, `_0_025/B6`,
  `_0_075/B6` (`offset_wire_058.brep` offset by 0.5%, 2.5%, 7.5% of its length); also
  `tests/bugs/modalg_1/buc60782_3` (`buc60782c.brep`'s outline offset by 10), where an edge
  leaves the vertex (-240.859, -516.552) backwards in a tiny hook and kentron's contour
  comes 1.1e-4 nearer the outline than 10 there.
- **Evidence:** the points within the distance (`tools/brute.py wire`, the wire sampled
  200 000 times) bound one loop of length 3316.33, 2582.695, 3127.914 (OCCT 3316.27,
  2582.56, 3127.75); kentron's 3316.78, 2586.91, 3142.06, its contour straying from that
  boundary at the ragged end (up to 0.69 at 2.5%) and lying on it elsewhere.
- **Needed:** the crossings of the swallowtails resolved there (where the raw contour's
  pieces cross nearly tangentially), or the envelope found as the boundary of the union of
  discs.

### A meridian's offset folded where it bends tighter than the wall

*Found 2026-12-23 (test `a_dome_meeting_its_axis_at_an_angle_hollowed`, ignored).*

No figure: the fold is smaller than the wall of 0.3, on a lid 26 in diameter.

A lid revolved from a spline is hollowed 0.3 inwards. Near (4.17, 25.2) the spline bends
towards the inside with a radius down to 0.112, less than the wall: its parallel curve folds
into a swallowtail there, which the cavity (the points 0.3 or more from the dome and the
wall) does not have. kentron leaves the fold in: the solid's inner face runs through itself,
and the validity check does not see it. The volume comes out 197.0377 for 196.7767.

- **Repro:** the test in `crates/kentron/src/offset/shape.rs`.
- **Evidence:** the meridian's erosion by 0.3, sliced (two resolutions agreeing to 2e-4),
  gives 196.7767. The raw parallel curve, its fold's signed volume counted, gives 197.0377,
  kentron's number. A meridian without tight bends
  (`a_smooth_dome_meeting_its_axis_at_an_angle_hollowed`) has its value by quadrature.
- **Tried:** nothing yet.
- **Needed:** the offset of a surface of revolution cut where its meridian's parallel curve
  crosses itself, the swallowtail dropped; and a validity check that sees a face running
  through itself.

### A lip's cavity left sharp where it should be round

*Found 2026-12-23 (test `a_lip_narrowing_down_a_wall_hollowed_past_its_apex`, ignored).*

No figure: the difference is 3.05 in volume on a block of 60 x 40 x 20.

A block with a conical lip on its back wall is hollowed inwards by 3, open at the top,
joined by arcs. The edge where the lip leaves the wall is re-entrant, so the cavity is round
about it, as a ball of 3 rolls there. The pipe about that edge has a radius above the edge's
own at its vertex and folds on itself; kentron keeps the walls' sharp corner in its place,
and the solid is 3.05 too large (16810.055 for 16807.008).

- **Repro:** the test in `crates/kentron/src/offset/shape.rs`;
  `a_lip_hollowed_past_its_apex_keeps_no_more_than_its_sharp_corner` holds the bound kept now.
- **Evidence:** the block and the lip less the cavity, whose part behind the lip (the points
  3 or more from the wall, the mouth's edge and the cone) is 5.8887 by quadrature, 5.882 by
  counting cells of 0.025.
- **Tried:** nothing yet.
- **Needed:** the pipe about an edge curved tighter than the wall cut where it folds, and its
  sound part kept as the cavity's wall.

### Sliver faces in shells found by distance

*Found 2026-11-08.*

![A chamfered box shelled: kentron leaves three sliver faces at each corner of the cavity](known-gaps/sliver.svg)

Shells and offsets that fall back on the points-within-the-distance construction
(`offset/within.rs`, used where faces vanish) have the right volume and are valid, but
their faces can come out split into thin slivers near the corners of the cavity.

- **Repro:** `box(20, 20, 20).edges().chamfer(2).faces(">Z").shell(-3)` gives 123 faces
  against 43 (volume 4482.848, exact), and a 60×40×25 block with vertical edges filleted 5
  and top edges filleted 2, `faces("<Z").shell(-3)`, gives 43 faces against 27.
- **Cause:** the cell containing the cavity leaks into the corner regions in thin slivers
  (about 0.015 thick) where the moved faces' sheets nearly meet. The slivers' faces lie on
  the right planes, folded back on themselves, and do not merge.
- **Tried:** deciding tiny cells by the neighbours they share faces with, and growing every
  planar sheet past its face. Neither changed anything.
- **Matters because:** selectors such as `faces(">Z")` on the result can pick up slivers.

## Features

### Extruding up to a curved face that not every ray meets

*Found 2026-11-08 (`anniedoris_synthetic_cadquery/docs_examples/example24.py`).*

![A slot cut up to a socket: kentron cuts on past the socket, CadQuery only up to it](known-gaps/upto.svg)

`cutBlind(face)` / `extrude(face)` up to a curved face (pykentron's `Solid.dprism`) splits
the profile's prism, extruded far, by the face's whole surface, and keeps the piece touching
the profile. Where some of the profile's rays miss the face, that piece runs on along them
for the whole length, cutting whatever it passes. OCCT cuts only along the rays that meet
the face (the face itself, as trimmed), up to it, and leaves the others alone.

- **Repro:** example24: a slot 2 wide from z −3 to 7 at x = 6, cut up to the spherical
  cavity's face (r 5, trimmed at the box's top, z = 3). kentron removes 41.35 (through the
  shaft above the box), CadQuery 15.43.
- **Evidence:** a Monte Carlo count of the solid's points along the slot's rays that meet
  the face, between x = 6 and it, gives 15.54 ± 0.09.
- **Needed:** the face's shadow on the profile's plane (its edges' projections and its
  silhouette), to keep only the rays meeting it; a face that rays cross twice (as here, a
  sphere) rules out sweeping the face back instead.

### Removing all the fillets of a rounded box

*Found 2026-11-07 (usd-brep's `TestSmRemoveFilletNurbsPlanes`, the `expect: not_done` case
`usd_brep::cpp_fillets::remove_fillets_of_a_nurbs_box`).*

![The fillets of a rounded box removed: kentron leaves no faces where the box is expected](known-gaps/rounded.svg)

`defeature::remove_faces` of every fillet of a box rounded on all its edges leaves no faces,
where SMLib, OCCT and sampling all give the box back.

- **Cause:** all the fillets are one feature, connected at the corners, and `defeature.rs`
  carries the faces round a feature over it as cells: with the feature everywhere, there is
  nothing round it to carry.
- **Needed:** removing a feature that surrounds the faces it should extend.

## Booleans

### Boxes a hair apart, their corners just over the classifying distance from each other

*Found 2026-11-30.*

![A sketch of two boxes' corners a hair apart: two vertices just over the classifying distance apart joined by a near-zero edge; two top edges 5e-8 apart in a face but 1e-6 off it, not merged, the sliver between them lost](known-gaps/hair-apart.svg)

Two boxes whose faces are 1e-8 to 1e-5 apart. Two of the conformance suite's
`booleans/tolerance/box-faces-a-hair-apart` cases still fail; the other 38 pass:

- **84c5e4c9: the mesh of a ∩ b is open (clause B23).** The B-rep is valid, but it has
  near-zero edges: one with a range of 0, others about 1e-6 long. They come from vertices
  1.000001e-6 apart. Each vertex lies within the classifying distance (1e-6) of the other's
  edge, but the two are just over that distance from each other, so they are never merged.
- **b2a6bede: a ∪ b, a ∩ b and b ∩ a are not closed (a ∩ b is 41.80, against an exact
  62.70).** One pair of x-faces is 1e-6 apart, exactly the classifying distance, and the
  other pair is 1e-5 apart, exactly the looser retry's distance. On a's face at x = 0, b's
  top edge and a's top edge are 5e-8 apart within the face. Their 3D distance includes the
  1e-6 offset from the face, √(1e-12 + 2.5e-15) > 1e-6, so neither the edges nor their end
  vertices (about 1.0000017e-6 apart) are merged. The face is then split into a 5e-8 sliver,
  `split_face_exact` finds no regions in it, and the face goes missing.

- **Repro:** the case's boxes, both axis-aligned. 84c5e4c9: a 5.261331864251177 ×
  3.4843622612766625 × 4.580383266685546 at the origin; b 5.261332865251177 ×
  3.4843613112766625 × 4.580383166685546 at (−1e-9, 1e-6, 0). b2a6bede: a
  4.266370500267566 × 4.757442155656715 × 3.0892308946410303; b 4.2663595002675665 ×
  4.757442005656715 × 3.08923094464103 at (1e-6, 5e-8, −1e-7).
- **Tried:**
  - Merging the two ends of any piece shorter than the tolerance. It fixes 84c5e4c9 but
    breaks the swapped union of aeecbbfa (also in this family).
  - A vertex-merge radius of twice the classifying distance. It made things worse.
- **Fixed on the way:** booleans used to loosen their operands' tolerances in place. A
  repeated a ∩ b then gave a different volume, and an a ∩ b run after a failed a ∪ b came out
  open. The operands are now left as they were. Also, the swapped retry now runs after a
  first attempt that failed but built loosely.
- **Needed:** decide whether two edges or vertices that both lie on a face coincide by their
  distance within that face, not by their full 3D distance, which includes their offsets of
  up to the classifying distance from the face. That touches vertex merging,
  coincident-piece detection and face splitting.

### Gyroid lattice cells meeting at a corner

*Found 2026-11-08.*

![Four plates of a gyroid cell meeting at a corner: in kentron's union a piece of a side strip is left out](known-gaps/gyroid.svg)

LatticeQuery's gyroid unit cell is a union of eight thickened plates, some a hundred-
millionth apart. The union of any two of them that touch is right, in either order, as is
what they have in common; so are the first six in turn. The whole cell is not: where four
plates meet at a corner of the cell, their side strips meet 1e-8 apart, and the union leaves
out a piece of one strip, 0.22 by 0.05, so that the solid is open there.

- **Repro:** the plates `g000`, `g110`, `g001` and `g011` of `lq/topologies/gyroid.py`
  (see `test_gyroid_plates_a_hundred_millionth_apart` in
  `crates/pykentron/tests/test_against_cadquery.py` for building them), unioned in turn.
  The corner is (10, 10, 10), the piece left out about (9.87, 9.84, 10.01). LatticeQuery's
  `gyroid.py`, `tpms_test.py` and `hetero-shwarz.py` (a Schwarz-P cell) build, and are not
  valid.
- **Evidence:** the edges round that piece are used by one face or three. Which faces go
  wrong moves with differences in the plates of 1e-8 and less.
- **Also:** CadQuery's own unions of these plates are wrong: a brute-force count puts the
  first two plates' common part at 0.0027, not 0.18.
- **Needed:** coincidence handling for several faces within tolerance of one another at a
  point.

### Plates filled through loops with no widest direction

*Found 2026-12-22 (LatticeQuery's `schwartz-d.py` and `hetero-shwarz.py` in the public
corpus; CadQuery's `Ex101_InterpPlate.py` differs too).*

No figure: the surfaces differ by less than one part in a hundred of their area.

`interpPlate` fits its surface over a plane through the loop's points, with an axis in that
plane along the loop's widest direction. A loop as wide every way (the hexagonal skew loops
of the Schwarz D surface) has no widest direction, and which of the tied ones is taken
changes the fitted surface: the Schwarz D plate's area is 193.110 in kentron, 192.809 in
CadQuery. Booleans of many such plates, already within tolerance of one another along
their rims, then come out differently: in the gyroid test
(`test_gyroid_plates_a_hundred_millionth_apart`) two plates have 0.0028 in common where they
meet along two of the axes, 0.0032 along the third. Which lattices fail moves with how the
plate samples its edges: with 1.2 times the points asked for (until 2026-12-23; the areas
above are from then) the Schwarz D lattice failed; with the points asked for it builds.

- **Repro:** `d_unit_cell(cq.Location(), 1.6, 20)` of LatticeQuery's
  `lq/topologies/schwartz.py`: its first plate's area against CadQuery's.
- **Needed:** a plate fit that does not depend on the axis it is fitted in (or a rule for
  ties from the loop's own shape). Matching an earlier result decided by rounding is not.

### Sweeps along separately fitted copies of one curve

*Found 2026-10-24; still failing 2026-11-08 (`jhnphm_spiral_lamp/lamp.py`).*

Two sweeps along B-splines fitted separately to the same parametric spiral, over
different ranges, have faces that should coincide but differ by 1e-9 to 1e-4 (the frames'
error times the 30 mm profile). Their union is not valid (52 faces against 37, with edges
bounding 1, 3, 4 or 6 faces where the arm lies in the hub's channel; 61 faces and 2 solids
when found), and the spiral lamp's later fillet fails on the invalid solid ("a fillet edge
must bound two faces, it bounds 4").

- **Tried:** a geometric test of partial coincidence (grid points with their feet inside
  the other face all within 1e-6). It catches only some pairs, and accepting 1e-4 would be
  unsafe. Reverted.

### Bevel gears trimmed by cones, decided by rounding

*Found 2026-12-24.*

No figure: the repro needs the package cq_gears, and which gears fail changes with rounding.

cq_gears builds a bevel gear from spline faces approximated through points (its teeth's
flanks, tips and roots), sews them, and cuts the ends with cones. Some of these cuts keep or
lose a tooth's worth too much, or leave an open or empty result, and some of the wrong solids
pass the validity check.

- **Repro:** `BevelGear(module=1.0, teeth_number=t, cone_angle=a, face_width=t / 5,
  helix_angle=h, bore_d=4.0)` for t in 12, 15, 19, 23, 25, 31, 37, a in 35, 45 and h in 0,
  15, 20, 30, -25.
- **Evidence:** of the 70 gears 15 failed or were invalid before, and 17 after, the splines'
  solver was rewritten, whose curves differ from the old ones by rounding only; 31 differ
  between the two. Volumes that should not depend on the hand of the helix do: t = 25, a = 45
  gives 1556.48 or 1467.0.
- **Needed:** find which decision of the cut hangs on rounding (the cones pass close by the
  ends of the approximated faces). Not looked into yet.

### Windows united with the walls they were cut for, decided by rounding

*Found 2026-12-24.*

No figure: the result differs by a few faces missing from one window, and only for some
roundings of the input.

A house's walls, cut by its window openings, are united with the windows that fill them, so
that many faces and spline edges coincide. For one rounding of the input the union loses
three faces and is open (volume 179171.32 for 179370.12), without an error.

- **Repro:** `example/house/house_plate.py` of medicationforall's cqfantasy (in the corpus),
  the last union of `House.build_body`. It depends on the last digits of the spline edges:
  they moved by less than 2e-9 when the splines' solver was rewritten.
- **Evidence:** the kernel before that rewrite fails alike on the same input. Moving the windows by up to 4e-11
  in 21 steps, only the unmoved one fails; 25 such steps on the input as it was before all
  succeed.
- **Needed:** find which decision between the coinciding spline edges hangs on rounding.

### Nearly coincident prisms with a seam inside a shallow crossing's band

*Found 2026-11-25.*

No figure: the error is a crescent 4.5e-5 in volume, too thin to see.

Two prisms on the same circle (radius 3, height 4), one moved across by 3e-6, cross at
two points at very shallow angles; within about ±1e-3 of the radius around each crossing
their sides are within tolerance of each other. With both circles' seams at 0° (away
from the crossings) every boolean is right (8adabf5, test
`prisms_on_a_circle_and_the_same_moved_a_hair` and its neighbours in `boolean/mod.rs`).
With both seams 30° from a crossing, the short face piece between a seam and the crossing
is sampled as lying on the other face, and the intersection comes out off by one crescent
(4.5e-5).

- **Repro:** the circle-prism test above with both prisms' seams turned to 30° from a
  crossing.
- **Needed:** classification of a face piece that lies within tolerance of the other
  face only over part of its length (decided from where it leaves the band, not from its
  samples). Not in brep-conformance.

### Twisted prisms passing through each other with the same section

*Found 2026-11-08 (`mryndzionek_cadquery_plaground/screw_cap_container.py`).*

![Two twisted prisms crossing where their sections coincide: kentron's intersection is an open shell](known-gaps/twisted.svg)

A knurl tool is the union of two sets of 12 triangular prisms extruded with a twist of +40°
and −40° (`placeSketch(...).twistExtrude`). A prism of one set and one of the other, whose
twists bring them to the same angle at some height, have identical sections there and pass
through each other in a small lens around it. kentron's booleans of such a pair are wrong:
their intersection comes out −6.78 (0.0022 from the same BREPs in Rust), and the union of
the two sets is invalid with 224.4 of volume, against 103.9 for the two sets apart. So the
knurled cap is cut to 252 of volume, invalid, against CadQuery's 4804.

- **Repro:** `knurl()` in the script's `util.py` with height 10, radius 26.75, cut angle
  120, depth 0.5, twist 40 and 12 prisms. The smallest case is two prisms: the one starting
  at −60° and the one at 0°, which coincide at z = 7.5.
- **Evidence:** their section is a closed network of 9 edges about 1 long round the
  coinciding section. CadQuery calls the pair touching (common volume 0, distance 1e-15),
  but its own union of the two sets is empty, so it is no reference either. Points sampled
  inside both prisms give the lens 0.1305 ± 0.0003 of volume, where a prism's is 4.33.
- **Needed:** handling of faces that coincide only along a section (a curve of tangency
  sweeping through), on B-spline ruled surfaces.
- **Also** (2026-12-22, `mryndzionek_cadquery_plaground/stash_adapter.py`): the same knurl
  with 36 prisms a set. One prism of each set, crossing, unite to 56.86 of volume, invalid,
  more than the two's 39.07 (CadQuery: 38.53, valid). The script's result depends on how
  the invalid union of the 36 comes out, which differences of 1e-14 in fitted curves change.

### Mirrored free-form faces meeting the mirror plane almost square

*Found 2026-11-08.*

![A plate united with its mirror image: kentron keeps fragments of the side faces inside the solid](known-gaps/mirrored.svg)

*Since 2026-12-22 `interpPlate` fits the plate in another axis (see "Plates filled through
loops with no widest direction"), and the union comes out short instead: area 31.028, 35
faces, against 31.589 from the brute force. The figure was drawn before.*

A union of a solid with its mirror image, where a free-form face meets the mirror plane at
nearly a right angle, keeps fragments of faces inside the other solid. Their intersection
curve lies in the mirror plane, and there the face and its mirror image cross at only 1e-2 to
1e-3 rad.

- **Repro:** LatticeQuery's `lattice_scripts/hetero-shwarz.py` (one Schwarz-P cell, size
  3.98, thickness 0.9). Its first step is enough: `s000 = schwartz_p_000(0.9, 1.99)` (an
  `interpPlate` face thickened by ±0.45 and unioned) placed at (0.995, 0.995, 0.995), then
  `s000.union(s000.mirror("ZY", (1.99, 0, 0)))`.
- **Evidence:** the union's area is 31.732 on kentron (41 faces), against 31.589 from a
  brute force on kentron's own two halves (a fine mesh of one half, each triangle near the
  plane classified by OCCT against the other half). Classifying every face of the result
  against both halves finds four fragments, 0.036 and 0.034 of area each side, lying up to
  3.6e-3 inside the other half; that accounts for the whole 0.14 surplus. CadQuery's result
  is wrong there too (31.583, with 0.14 of face inside and some missing). The whole cell,
  after four more such unions, comes to 119.288 on kentron against CadQuery's 116.379. The
  volumes are within 0.1%.
- **Cause, as far as found:** the halves' offset faces (A0 and its mirror image B0) cross
  in the plane x = 1.99, along y from 0 to 0.094 near (1.99, y, 1.444). That stretch is
  nearly tangent; it ends at a point where the faces are tangent and a second, slanting
  branch of A0 ∩ B0 crosses it. `march::trace` does trace that branch in the plane: a
  318-point chain at x = 1.99, kept as a section, its tangent stretches at its ends.
  But `boolean::section` of the two faces yields only a 1.85e-5 piece of it at the
  corner. So the curve is lost after marching, where the traced sections are cut to the
  faces. Face A0 is then not split, and `clean_components` joins A0's regions inside
  and outside B0 into one group of 21. Its majority vote (Outside) then overrides the four
  regions classified Inside on their own.
- **Where it is lost (found 2026-11-08, later):** in `Graph::intersect_faces` the chain
  gets no vertices to cut it at. That needs one where it leaves the faces at (1.99, 0.094,
  1.442) and one at their corner, (1.99, 0.0002, 1.4449). At the first, the faces touch:
  the two crossings there (edge 1 of A0 meeting B0, and its mirror image meeting A0) were
  found 4e-5 apart, off the plane, so the chain passes each only near. Such a point was kept
  only when two arcs pass it, and here the slanting branch's arcs end 0.006 short, its
  touching stretch dropped. At the corner the two crossings lie about 1e-5 off the surfaces,
  and were rejected before any test. (The part choosing the points was replaced on
  2026-12-24, `boolean/intersect/stretches.rs` and `pieces/set46`; these details not traced
  again.) Tried: keeping a point passed only near once wherever the chain leaves either face
  there (its points just before and after it on opposite sides of a face's boundary). Both
  near-duplicate vertices were then kept at the same parameter, and the
  union came out invalid (volume 5.47 of 7.95). Kept neither.
- **Needed:** each such pair found as one vertex. The point where an edge and its mirror
  image cross the plane is an edge–edge crossing, better conditioned than either
  edge–face crossing: find it so, and have `share_vertices` merge the edge–face crossings
  near it. Likewise at the corner. Then the chain's near passes there can be kept (once
  each, where it leaves a face), and the corner's points need to be allowed off the
  surfaces by as far as the touching faces put them.

### Section edges under-report their tolerance

*Found 2026-10-23; not re-checked since (bug32945 still passes as it stands).*

![A sketch of a fitted section curve straying from the surfaces' intersection by more than its edge's tolerance](known-gaps/tolerance.svg)

Fitted B-spline section curves stray from their surfaces between fit points by more than
the tolerance recorded for them (the teapot spout: 5.75e-7 against 1e-7), so a later
boolean may not find them on the surface.

- **Tried:** recording the true deviation by dense sampling. It is correct, but it fails
  OCCT's tolerance checks in bug32945 and buc60555_1, whose real gaps are larger.
- **Needed:** tighter section fitting, so that the true deviation is small.

### A cylinder ending just short of or past where it touches a torus

*Found 2026-11-25.*

![A torus and a cylinder of its tube's radius ending 0.01 short of the meridian plane where they touch: kentron's union leaves the cylinder out, CadQuery's has both](known-gaps/meridian.svg)

A cylinder of a torus's tube radius, its axis touching the torus's centre circle, touches
the torus along that meridian circle. With the cylinder's end exactly in the meridian
plane, or more than about 0.2 from it, booleans are right (eb48531). With the end between
about 0.01 and 0.2 short of or past that plane, its circle is not on the torus within
tolerance but crosses it at a very shallow angle, about s^2/(2Rr) for a shift s
(1e-6 to 1e-3 rad). The crossing vertex snaps to the cylinder's seam vertex, about 2e-4
from the true crossing, and the thin crescent of the end disc between its circle and the
section (at most 5e-4 wide) is lost when the face is split.

- **Repro:** torus R 12.8, r 3.315 about Z at height 3.7227; a cylinder of radius 3.315
  along -Y through (12.8, *, 3.7227), length 16.885, its end at Y = -0.01 (`scene_meridian`
  in `tools/gap_figures.py`).
- **Evidence:** union 2776.558, valid, where the volumes give 3073.43 (CadQuery 3073.428):
  the torus alone. The common part and the difference have the right volumes (286.076,
  2490.483) but are invalid; at shifts of ±0.1 all three are invalid with the right
  volumes. In the tube-and-shell cases of the same fix, B, C and D fail in this band, A
  and E pass; B's common part at -0.01 comes out empty against 35.1.
- **Needed:** vertices at shallow crossings placed at the true crossing rather than snapped
  to a nearby vertex, and face splitting that keeps slivers thinner than the snapping
  distance. Not a contained change.

### Parts within tolerance of touching along a torus and a cylinder

*Found 2026-11-25.*

A compressor housing's outlet (a tube shelled from a cylinder of the volute's tube radius,
cut by the inner torus) and its volute (the top of a torus shell, cut by the cylinder)
touch along pieces of the inner torus and of the cylinder; touching exactly, they are right
(f56f435). Moved a little apart or into each other, booleans go wrong where the surfaces
are within tolerance of each other without coinciding: where the volute's flat bottom
(z = ro/2) meets the cylinder, the torus's section circle is tangent to the cylinder's
straight line and stays within 1e-6 of it for |y| < 4.5e-3, so an outlet end vertex at
y = -1e-3 lands on both and the split circle edge is taken the long way round (a disc face
of area 327); with the outlet's end 1e-3 into the volute, the tube's end lies where the
cylinder and the torus are within tolerance (y^2/2R < 1e-6).

- **Repro:** `~/prj/kentron-local/compressor/shifted.py` (`scene_outlet` in
  `tools/gap_figures.py`): R 12.8, tube radius 3.315, wall 0.3377, outlet moved by ±1e-3
  along its axis.
- **Evidence:** outlet 1e-3 away: union 265.30 and invalid where the parts' volumes give
  446.07 (CadQuery 446.0717), volute − outlet 174.85 and invalid (355.6). Outlet 1e-3 in:
  outlet − volute invalid (90.48; CadQuery 90.454). Moved 0.1 into the volute along the
  tube, or 1e-3 across it, 1e-3 up, 0.1 down: also invalid or wrong, on main before
  f56f435 too. The Rust-built operands pass the 1e-3-away case; CadQuery's revolved tori
  (not free-form, but met along traced sections) fail it.
- **Needed:** handling of surfaces that are within tolerance of each other near a boundary
  without coinciding (vertices and edge splits decided consistently on both), not a
  contained change.

### A body of revolution standing on a loft's end, tangent to its side

*Found 2026-12-23 (`p51_propeller.py` of Roger-random's cadquery_tests in the public corpus).*

No figure: the result looks right; three of its edges bound one face only.

A blade lofted from a circle through two ellipses, united with half an ellipsoid whose
rim is the loft's top edge, so that the two sides touch along that edge. Depending on where
the loft's seam meets the edge, the union cuts the ellipse at a place where nothing
crosses, 24.9000808 long on one side against 24.9000797 on the other, and three edges are
left open.

- **Repro:** `Workplane().circle(5).workplane(50).ellipse(3, 12, 30).workplane(105)
  .ellipse(2, 12, 20).loft()`, then on `faces(">Z").workplane()` turned by 20°:
  `lineTo(2, 0).ellipseArc(2, 12, 0, 180).close().revolve(180, (0, 0, 0), (1, 0, 0))`.
- **Evidence:** with the circle turned in steps of 15° the union fails for about a quarter
  of the places of the seam, in lofts of two sections and of three, and as often in builds
  before 2026-12-22, whose seam merely lay elsewhere in this model.
- **Needed:** where two faces touch along a common edge, their intersection beside it taken
  as that edge and not cut where the walk along it strays.

### The part of a whole plane outside what it meets

*Found 2026-11-22.*

![A diagram: OCCT keeps both parts of a whole plane crossing a box, the square inside it and the plane round it; kentron builds only the square](known-gaps/whole-plane.svg)

A face without edges on an unbounded surface (a whole plane, as `make::whole_face` makes),
split by a section loop, has a bounded part inside the loop and an unbounded part outside it: the plane with a
hole, bounded by no outer edge. OCCT's result has both parts. kentron
(`split::split_face_exact`) builds regions only from an outer loop, so the hole loops are dropped and only the part inside is built.
Splitting a solid by such a plane, and the common part and difference of a solid and the
half-space of one, are right (they use only the part inside); what keeps the outside part
is not.

- **Repro:** `cells(&[block, half_space(whole plane)])` for a 2 x 2 x 2 box and the plane
  z = 1 (see `a_box_with_a_half_space_of_a_whole_plane` in `boolean/cells.rs`): the cell
  of the half-space outside the box comes out with no face on the plane, its volume -3.85.
  `cells(&[block, whole plane])` has no cell for the plane outside the box. A union of the
  box and the half-space is broken the same way, and a whole plane met by nothing (no
  loops at all, which `PerformAreas` keeps whole) is dropped.
- **Needed:** a region of holes only (no outer loop) on an infinite face, through
  `split_face_exact`, the regions' interior points (outside every hole) and the faces built from
  them.

### A plane meeting a surface of linear extrusion nearly tangent along an edge

*Found 2026-11-26.*

No figure: the solids are `sweep::solid`'s sweeps of a ball-end mill, built with a
test-only variant of its face-by-face construction that pykentron does not reach, and the
same configuration rebuilt from CadQuery primitives (a box and a disc extruded aslant) unites
correctly, so a figure of it would not show the failure.

Two moves of a ball-end mill (radius 3, its cylinder up to 30 above its tip) from
neighbouring passes of a raster: the first slid level, its top swept into a plane stadium at
z = 25; the second starting with its top disc in that same plane and slid down aslant by
about 2.2°, so the half of its top's rim that the slide carries under the top sweeps a
surface of linear extrusion (lines along the slide through the half circle) meeting the
plane z = 25 at about 2° along the rim, which is an edge of both the disc and that face and
lies on the first solid's top face. `boolean::union` of the two leaves the shell open: the
rim's arc outside the first solid (from (0, 5, 25) to (−2.83, 3, 25)) is used by the
second's top disc only, the extrusion face beyond the first solid's side plane y = 3 having
been dropped.

- **Repro:** `a_plane_meeting_an_extrusion_nearly_tangent_united` in
  `sweep/solid/tests.rs` (ignored; run with `--ignored`): with f(x, y) = −5 + 4 sin(πx/50)
  sin(πy/40), the mill's tip slid from (−5, 0, f) to (0, 0, f) and from (0, 2, f) to
  (−5, 2, f), each built by `exact::ball_end_slid_extruded` (the top's rim slid as a
  `Surface::Extrusion`), then `boolean::union` and `validity::check`.
- **Evidence:** the union is not closed ("used 1 times forward and 0 times reversed" at the
  rim arc above), with 14 faces and volume 1800.46; with the rim slid as the exact B-spline
  surface (its rational arc times the slide) the union is valid, with 17 faces and volume
  2347.948. In brep-bench's cnc/ball-end-surface-raster, built with the extrusion, every
  pass united alone but 32 pairs of passes one or two apart did not; between passes 0 and
  1 the failing pairs of moves are the five that meet near x = 0, 50 and 100, where the
  surface's value is −5 at every y, so that both moves' tops reach the plane z = 25. A box with its top at z = 25
  united with the second sweep alone is valid, as is a box united with a disc extruded aslant
  through its top's plane: the failure needs the first sweep's stadium top and side planes.
- **Tried:** the B-spline surface for the slid rim (now what `sweep::solid` builds, so the
  bench case passes); nothing in the boolean.
- **Needed:** find where the extrusion face's piece outside the other solid is classified
  inside it (its points near the rim lie within a few hundredths of the other solid's top
  plane), and why the B-spline surface of the same shape is classified right.

## Pipes

### Off-centre profiles on spline spines

The original discrete frame caused area and volume errors for four off-centre circles in
the conformance suite's `sweeps-spline` family. The affected cases were
`sweeps-spline-f2d6165ee5ac4de8`, `-ccbaf688c6919a89`, `-f9c64ebd735e4a5a` and
`-3a5dbf72e3e87953`. Small errors in the frame angle move the profile's centre around
the spine. Centred profiles are less sensitive to this effect.

`Guide::Discrete` now uses the adaptive parallel transport of the default guide, seeded
from the starting tangent and without a closing twist. The previous benchmark results
predate this change.

### Coils of many turns on one spine edge, sampled too coarsely

*Found 2026-12-26.*

No figure: the surface is at most 1.7e-2 off.

`pipe_along` (`crates/kentron/src/sweep/pipe.rs`) samples the spine at most 512 times per
edge, however many turns it makes.

- **Repro:** brep-bench's `sweep/helical-pipe-forty-turns`: volume 7919.340 for 7920.644.
- **Tried:** the limit held for each whole turn of the edge's tangent instead. The coil is
  then true (7920.642), its STEP file 27 MB for 3.3 MB; but an M6 thread of some twenty turns
  cut to length by a box (the public corpus's `EmreSab_SharedFolder/knife_handle.py`) comes
  out invalid, its volume −290.5 for 95.89. Taken out again.
- **Needed:** the cause of that failing cut found first; then the limit per turn.

## Sweeps of solids

### A cube's edges swept onto one surface, their faces' order round an edge decided by rounding

*Found 2026-12-22 (test `a_cube_turned_whole_about_its_diagonal`, ignored).*

No figure: the result is refused, not built wrongly.

A cube turned whole about its diagonal: its edges sweep sheets that lie on top of one
another along six edges of the swept product. Splitting the product into cells,
`boolean::volume::Sides::around_edges` orders the faces round each edge by the angle they
leave it at, angles within 1e-7 re-sorted by where each face is a small step in. There
the overlapping sheets' step-in angles differ by only 1e-14 to 1.6e-13, so rounding in each
face's parametrization (its loop's start corner and direction) decides their order, and
which half-faces pair into shells. With the cube's faces as made since 2026-12 the cells
hold 22.51 of the swept 37.02 and the sweep is refused ("a sweep running into itself");
with each face's loop starting one corner later the volumes add up.

- **Repro:** the test in `crates/kentron/src/sweep/solid/tests.rs`.
- **Tried:** counting overlapping sheets once (`counted_once`) gives 33.02 of 37.02.
- **Needed:** faces that coincide round an edge recognised as one (merged before the cells
  are formed), not ordered by angles that only rounding tells apart.

### Turns whose copies of the tool touch on the axis

*Found 2026-11-26.*

No figure: `sweep::solid` has no pykentron binding, and the repro is a Rust test.

`sweep::solid` takes a turn about an axis meeting the tool: the tool's points on the axis
stand still, and its product (the body, `W` at the end and the sheets `W`'s boundary sweeps)
runs into itself round the axis, where it is split into pieces and the pieces it winds round
kept. Where the axis pierces a face at a point where the face's normal runs along it, every
copy of the face is tangent to the others there. A rod turned about a line square to it
through it is split right now (its volume within 3e-9 of brep-bench's reference); a cone
turned about a line through it, and a cube turned whole about its long diagonal (the three
edges at each corner on the axis sweeping one cone), are not: the split
(`boolean::enclosed_solids_at_once`) finds no pieces, or pieces whose volumes do not add up
to the product's. They are refused, not returned running into itself.

- **Repro:** `a_cube_turned_whole_about_its_diagonal` in
  `crates/kentron/src/sweep/solid/tests.rs` (accepting a refusal); brep-bench's
  `swept/cone-spun-about-a-line-through-it` ("a sweep running into itself, not split into
  pieces") and `swept/cube-spun-on-its-diagonal-inside-a-block`.
- **Evidence:** the cube's product is valid; its split finds pieces adding up to 33.517 of
  the product's 37.021 (brep-bench's swept void is 14.510). Before the planar side faces and
  finer overlap steps of e6005d4, the rod failed the same way (two pieces of 0.114 each,
  wound round twice, against a product of 42.237).
- **More (2026-12-02):** the cone fails whatever the turn: turned 10°, its pieces counted as
  often as they are wound round hold 0.049 of the product's 94.58 (150°: 71.67 of 325.19);
  so too with its axis square to the turn's, and as a frustum (no apex). A cylinder of the
  cone's length and its base's radius, placed alike, is swept right. Cones turned about a
  line missing them fail too, earlier: with an apex, following where the motion grazes the
  cone ("a curve the fits do not close on", or "a point that does not settle on the curve"),
  where the grazing curve runs to the apex; as a frustum, at the folds ("a sweep folding over
  itself"). Probe: kentron-local `fold-probe` (`foldprobe cone`, with `TOP`, `OFF`, `EL`,
  `ANG`, `CYL` in the environment).
- **Tried:** exact elementary side faces; general surfaces of revolution instead (no change);
  splitting one sheet after another when the split at once fails (the same pieces).
- **Needed:** the split taking faces tangent at a point they all pass through, and several
  coincident cones from one corner; or a construction keeping the copies apart there (the
  tool cut by a plane through the axis, each piece's sweep made apart and united, which
  needs the union to take sweeps sharing faces on that plane).

### Screws of a tool without straight edges whose product is not resolved, returned as it is

*Found 2026-11-26; narrowed 2026-11-27.*

No figure: `sweep::solid` has no pykentron binding, and the repro is a Rust probe.

Where a screw's product runs into itself, `sweep::solid` splits it into pieces
(`boolean::enclosed_solids_at_once`, then one face after another where that finds no
pieces or pieces holding less than the product), takes each piece's winding from
`PointClassifier::winding`, and keeps those wound round at least once; it checks that the
pieces' volumes, each counted as often as it is wound round, add up to the product's. Where
they do not, a turn is refused, but a screw hands back the product as it is: a solid running
into itself, whose volume counts what is covered twice twice. Screws of two whole turns or
more are swept by turns (`by_turns` in `sweep/solid/product.rs`, stretches of at most a
turn, each resolved strictly).

The windings came out wrong on the B-spline strips straight edges sweep (where a point's
foot on a long strip, found from its samples, could settle off it). Since the strips are kept with the segment and
screw they are swept from (`geometry::screw_strip`: feet, ray hits and sections on the exact
helicoid), the bar of the old repro below resolves, 1¼ turns as a whole: 929.128119, the
union of two one-turn sweeps overlapping by a quarter turn to the last digit printed (before:
pieces holding 929.13 against the product's 1147.76). What is left is a tool whose
edges are not straight, its strips the general B-splines.

- **Repro:** brep-bench's `swept/spheroid-wheel-screwed-through-rod` (a spheroid wheel
  turned about x by −(90° + atan(2π·4.75/30)), centred at (10.5, 0, 0), screwed about z,
  lead 30, from −90° to 330°). Old repro, now resolved: the box 4.5 ≤ x ≤ 12, |y| ≤ 8,
  |z| ≤ 0.45 screwed about z, lead 1, from −π to −π + 1.25·2π.
- **Evidence:** the spheroid's product (14 faces, 4403.98) split all at once gives one
  piece, counted as 5423.38; handed back as it is, the cut from the rod still matches the
  reference (the boolean takes the product right).
- **Why not refused:** refusing breaks the passing spheroid case.
- **Needed:** feet and ray hits on the general strips as sure as on the straight ones: a
  strip of any profile curve kept with its curve and screw (the foot is still a search along
  the screw, the profile's nearest point a curve projection), or the winding check in
  `boolean/classify.rs` made to take a sheet it now loses.

### Products folding over themselves, open along the folds' paths

*Found 2026-12-01.*

No figure: `sweep::solid` has no pykentron binding, and the repro is a Rust probe.

Where a curve bounding `W` sweeps a surface that folds (the motion turning past the direction
along the curve), `split_folds` cuts the curve at the fold, and `staged_sweep` leaves the
sheet past the fold out of the product (`sheets_inside`: it lies inside the swept set). But
the fold point's path is an edge of both sheets, so without the sheet past the fold the
product is open along it, and splitting it (`resolved`) drops every face that cannot be closed
across it: no pieces. The screws of a spline bar are refused ("a sweep folding over itself
(3 folds …): a sweep running into itself, not split into pieces").

- **Repro:** brep-bench's `swept/spline-bar-screwed-through-rod` and its ten-times-larger
  case (every other kernel there passes them); one turn of it, the screw from −90° to 270°,
  fails alike in about 2.6 s.
- **Evidence:** one turn's product, those sheets left out: 44 faces, 10 edges used once,
  along the fold points' helices (radii 11.090 and 11.231), not valid. With them kept: 52
  faces, every edge used twice, valid, but split one face after another (the split all at
  once, `fuse::cells`, gives nothing for these faces) still leaves 6 faces unclosed.
- **Tried** (2026-12-01; patch in kentron-local `fold-experiment-2026-12-01.patch`): keeping
  the sheets past the folds; leaving out sections lying along both faces' boundaries, or
  along one face's edge where the other is tangent to it (the sheets either side of a fold
  touch along its path and are found meeting in dozens of fragments); splitting coincident
  B-spline edges of the two operands at each other's split points (`split_coincident` takes
  lines, circles and ellipses only). Faces 11 loose → 6.
- **Needed:** the union one sheet after another to take an operand's edge and the
  accumulated union's copy of it, lying on one another whole as a general B-spline, as one
  edge (split alike, built once); then the remaining fragments of the tangent sections.

### A thin torus tumbled: meshed open where its sweep's self-crossings end

*Found 2026-12-02.*

No figure: `sweep::solid` has no pykentron binding, and the repro is a Rust test.

The torus sweep (`sweep/solid/canal.rs`) builds brep-bench's `swept/tumbling-torus-thin`
valid, its volume and area within 4e-9 and 2e-9 of the reference
(`a_thin_torus_tumbled`), but the case is graded wrong. Where a curve the sweep runs through
itself along ends at a point where its two points meet (a swallowtail's point), two faces
meet at a vertex in a cusp, along two edges; `meshing::triangulate` puts that vertex at many
points a few 1e-15 apart in the triangles fanned to it, so 52 of the mesh's edges are left
unmatched (the bench's check joins vertices only where they are equal). The bench measures
the STEP file first, but its measurer, inverting each edge's points onto its face's surface
by Newton's method (it reads no pcurves), loses one face of a band patch there ("a loop
whose path on its surface breaks"), so it falls back to the mesh.

- **Repro:** `a_thin_torus_tumbled` in `crates/kentron/src/sweep/solid/tests.rs`, meshed
  as the brep-bench runner meshes (deflection the smaller of 1e-4 of the size and 1/200 of
  volume over area); brep-bench's `harness/mass` on its STEP.
- **Evidence:** the fold point near (3.96099, 1.47993, 1.66282): one vertex (tolerance
  5.6e-6, the sewing's), two edges, two faces.
- **Also:** the thicker `swept/tumbling-torus` (tube 0.5, no settled reference) now gets past
  dividing its faces but is left unsewn along some 20 pairs of crossing edges.
- **Needed:** the mesher to take one point for a vertex in every face's fan at a cusp; and
  faces at a swallowtail point that a reader without pcurves follows (each patch's surface
  not meeting itself where its loops run).
- **Fragile at the half turn (2026-12-02):** `a_torus_tumbled_through_half_a_turn` passed
  on one machine and failed on CI ("its boundary not closed where it runs through itself").
  Moving the torus by k·1e-13 in x, k from −20 to 20, it failed for 17 of the 41 before the
  steps wandering near a swallowtail's point were left out, 29 after, and 6 since the cut
  from that point is no longer made when a side of its face is nearer than the cut's reach
  into the curve's inside (the point lies ~1.5e-6 in w from the side w = 5). Of the 6, 4
  fail dividing a face: the crossing curve, nearly along that side as it nears the point,
  ends on the side at a glancing angle, and lengthening it 1e-5 along its tangent does not
  carry it across. Pushing every such end out across its side made all 41 fail.

## STEP

### A B-spline face closed but not periodic, its rims crossing the closing

*Found 2026-11-27.*

![A sketch: a rim's pcurve on a surface closed in v should run past the closing, but runs back down the square](known-gaps/closing-seam.svg)

A face on a B-spline surface closed in v (its first and last rows of poles the same) but
not periodic, bounded by two circles that start away from the closing and so cross it. The
file gives no pcurves, and projecting a circle onto the surface does not carry v on across
the closing: the pcurve runs from the vertex down to v = 0 and back up. The face reads
inside out and its neighbours' edges do not pair.

- **Repro:** NIST's `nist_ctc_02_asme1_ap203.stp` (brep-conformance's `step/read-nist`);
  faces 63 and 369 as read.
- **Evidence:** `InvertedFace` on face 63, `NotClosed` on two edges; volume 42,051,797
  as read.
- **Needed:** closed surfaces parameterized across their closing while reading (the
  surface made periodic where its ends join smoothly, or the face split there).
- **Why left:** it changes how pcurves are fitted and evaluated on every closed B-spline
  surface, not the STEP reader alone.

## pykentron

### Solids from placed shells keep copies of their faces

*Found 2026-11-08 (CadQuery's `tests/test_free_functions.py::test_solid`, the one test of
its suite in `crates/pykentron/tests/cadquery_baseline.txt`).*

![A diagram: OCCT's solid holds the placed faces themselves, kentron's holds copies of them](known-gaps/copies.svg)

`solid(faces, inner_faces, history=...)` with inner faces of placed shells (boxes `moved` to
two places): the history's images do not include the solid's faces from the inner shells,
because those faces are copies, not the inputs.

- **Cause:** kentron's solids hold their shells unplaced (`make_solid` copies a placed shell),
  where OCCT's hold placed ones, so its solid's faces are the placed inputs themselves.
- **Needed:** placed shells in solids (a core invariant of the model), or a history whose
  images are not the inputs' own faces. Not worth it for this alone.
