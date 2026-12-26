# Sources of test material

Some of kentron's tests use shapes or cases taken from public projects. Each is used under
its project's licence, named here.

## Shapes written from public CadQuery scripts

Each shape is an intermediate result of running the script, saved as it was handed to an
operation.

- LatticeQuery, Copyright 2022 Nikita Letov (Apache-2.0):
  - `src/boolean/tests/mirrored_offset_faces_a.brep`
  - `src/boolean/tests/mirrored_plates_corner_a.brep`
  - `src/boolean/tests/mirrored_plates_corner_b.brep`
  - `src/boolean/tests/mirrored_walls_continuing_a.brep`
  - `src/boolean/tests/mirrored_walls_continuing_b.brep`
  - `src/boolean/tests/mirrored_walls_crossing_a.brep`
  - `src/boolean/tests/mirrored_walls_crossing_b.brep`
  - `src/boolean/tests/mirrored_walls_hinged_a.brep`
  - `src/boolean/tests/mirrored_walls_reversed_edge_a.brep`
  - `src/boolean/tests/mirrored_walls_reversed_edge_b.brep`
  - `src/boolean/tests/mirrored_walls_section_ends_a.brep`
  - `src/boolean/tests/mirrored_walls_section_ends_b.brep`
  - `src/boolean/tests/thickened_plate_flat_wall.brep`
  - `src/boolean/tests/thickened_plate_wall_edge.brep`
  - `src/boolean/tests/thickened_plate_wall_offset.brep`
- cadquery_tests, Copyright (c) 2024 Roger Cheng (MIT):
  - `src/boolean/tests/lofted_blade_a.brep`
  - `src/boolean/tests/revolved_cap_on_blade_b.brep`
  - `src/boolean/tests/square_lofted_round_a.brep`
  - `src/boolean/tests/square_lofted_round_b.brep`
- cq_warehouse, Copyright 2021 and 2022 Gumyr (Apache-2.0):
  - `src/boolean/tests/countersunk_head_a.brep`
  - `src/boolean/tests/countersunk_threaded_shank_b.brep`
  - `src/boolean/tests/disk_with_rim_holes_a.brep`
  - `src/boolean/tests/disk_with_rim_holes_b.brep`
- cqfantasy, Copyright 2024 James Adams (Apache-2.0):
  - `src/boolean/tests/stucco_blocks_side_by_side_a.brep`
  - `src/boolean/tests/stucco_blocks_side_by_side_b.brep`
- cqterrain, Copyright 2022 James Adams (Apache-2.0):
  - `src/boolean/tests/elliptic_base_a.brep`
  - `src/boolean/tests/planks_cut_to_the_ellipse_b.brep`
- gridfinity-cadquery, Copyright ©2022-2024 kmeisthax and ©2022-2024 Zach Freedman (MIT):
  - `src/blend/tests/narrowing_rim_round_a_hole.brep`
- sxhulzenstein/cadquery-scripts, Copyright (c) 2026 Dennis Schulz (MIT):
  - `src/blend/tests/three_fillets_at_a_rib_top.brep`
  - `src/boolean/tests/ring_segment_cut_by_a_disc_a.brep`
  - `src/boolean/tests/ring_segment_cut_by_a_disc_b.brep`
  - `src/boolean/tests/torus_trimmed_fillet_tool_a.brep`
  - `src/boolean/tests/torus_trimmed_fillet_tool_b.brep`
- tanius/smallopticalsorter (Unlicense), built anew with the dimensions of its
  `mechanics/tube_socket.py` and `mechanics/utilities.py`:
  - `src/boolean/tests/cylinder_cut_by_thin_slab_a.brep`: an extruded circle, radius 19,
    height 88.7
  - `src/boolean/tests/cylinder_cut_by_thin_slab_b.brep`: a box 500 × 500 × 0.001, tilted 20°

## Shapes made for the tests

Made for kentron's tests from primitives, with no third-party material:

- `src/boolean/tests/ellipse_loft_a.brep`: a loft from a 4 × 3 ellipse at z 0 to a 2 × 1.5
  ellipse at (3, 0, 10).
- `src/boolean/tests/ellipse_loft_b.brep`: a box 40 × 40 × 8, z −1 to 7.
- `src/io/step/tests/cube.step`: a 10 mm cube named `cube`, coloured red, in an assembly,
  exported by CadQuery 2.8 (its STEP writer, OCCT 7.9's, names itself in the header): a
  file as another program writes one, for the reader's test.
- `src/io/step/tests/quarter_ball_over_its_pole.step`, `src/io/step/tests/drill_point.step`,
  `src/io/step/tests/cone_without_apex_edge.step`: written by hand for the tests: a quarter ball
  of radius 10 with no seam or pole edges, a cone of radius 3 down to a vertex loop at its apex,
  and a cone of radius 6 and height 8, its side a line turned about the axis, with no edge at the
  apex (written anew 2026-12-24, in place of a file whose origin was not established).
- `src/io/tests/filleted_box_v3.bin`, `src/io/tests/filleted_box_v4.bin`: a 10 mm box with a
  hole 4 across and its upright edges rounded by 1, turned and moved, made in CadQuery 2.8 for
  the reader's test and written by OCCT's `BinTools` in its versions 3 and 4.
- `src/io/tests/box_unmeshed_v4.bin`: a box 1 × 2 × 3, made and written likewise, without a mesh.

## Shapes from generated conformance cases

Written to STEP by kentron itself while running cases that brep-conformance (MIT OR Apache-2.0,
Copyright (c) 2026 Springcraft, Inc.) generates:

- `src/io/step/tests/lemon_halved_between_its_tips.step`: a booleans/lemon-and-apple case.
- `src/io/step/tests/ball_cut_over_its_pole_across_its_seam.step`: a
  booleans/degenerate/sphere-cut-beside-or-through-a-pole case.
- `src/io/step/tests/prism_top_rounded_at_its_corner_radius.step`: a
  fillets/corner-radius-equals-round case.

## Test cases taken from public projects

The cases a test transcribes, by file:

- `src/blend/mod.rs` (`hemisphere_rim_chamfered_by_chords_and_at_an_angle`): brep-bench (MIT OR Apache-2.0, Copyright (c) 2026 the brep-bench contributors), chamfer/hemisphere-rim-two-distances and chamfer/hemisphere-rim-distance-1-angle-45
- `src/blend/mod.rs` (`a_hole_rim_rounded_in_a_ball_ends_on_the_holes_side_walls`): brep-conformance (MIT OR Apache-2.0, Copyright (c) 2026 Springcraft, Inc.), a generated fillets/hole-rim case
- `src/boolean/mod.rs` (`a_cut_records_where_its_faces_come_from`): CadQuery 2.8 (Apache-2.0) tests/test_free_functions.py:1491-1502
- `src/boolean/mod.rs`: CadQuery/cadquery-contrib examples (Thread), MIT, Copyright (c) 2018 Dave Cowden
- `src/feature.rs` (`a_post_up_to_a_dome_through_its_pole`): brep-bench (MIT OR Apache-2.0, Copyright (c) 2026 the brep-bench contributors), feature/post-up-to-dome
- `src/geometry/intersect.rs` (`coaxial_cone_and_cylinder_meet_in_circles_at_any_scale`): brep-conformance (MIT OR Apache-2.0, Copyright (c) 2026 Springcraft, Inc.), booleans/scale
- `src/loft.rs` (`a_loft_from_a_circle_all_but_a_point`): cq_warehouse (Apache-2.0, Copyright 2021 and 2022 Gumyr) src/cq_warehouse/drafting.py, its arrow heads
- `src/sweep/mod.rs` (`sections_blend_by_how_far_along_the_spine_they_stand`): CadQuery 2.8 (Apache-2.0) examples/Ex024_Sweep_With_Multiple_Sections.py, `arcSweep`
- `src/unify.rs` (`a_circle_split_by_a_seam_merged_round`): CadQuery 2.8 (Apache-2.0) tests/test_cadquery.py, `testClean`
- `src/heal.rs`: CadQuery 2.8 (Apache-2.0) tests/testdata/rational_spline.dxf
- `src/sweep/motion.rs`: brep-bench (MIT OR Apache-2.0, Copyright (c) 2026 the brep-bench contributors), swept/torus-screwed-through-rod, swept/v-wheel-screwed-through-rod, swept/torus-turned-across-block and swept/rack-cut-tooth-space
- `src/sweep/solid/tests.rs`: brep-bench (MIT OR Apache-2.0, Copyright (c) 2026 the brep-bench contributors), swept/tumbling-torus-half-turn, swept/tumbling-torus-thin and swept/tumbling-torus-crossed-reverse

### Others, by project

The figures (dimensions, positions, expected values) of these tests are the named case's; the
test code is kentron's. (Listed 2026-12-24: until then they stood without a credit.)

- brep-bench (MIT OR Apache-2.0, Copyright (c) 2026 the brep-bench contributors):
  - `src/blend/mod.rs`: `a_cube_edge_chamfered_by_a_distance_growing_along_it` (chamfer/variable-distance-edge); `a_radius_falling_to_nothing_rounds_to_a_point` (fillet/variable-radius-to-a-point); `a_semicircular_rim_chamfered_by_a_distance_growing_round_it` (chamfer/variable-distance-semicircular-rim); `chamfered_octahedron_corners_are_closed_by_squares` (chamfer/octahedron-all-edges); `rounded_octahedron_corners_are_patches_of_the_ball_touching_four_faces` (fillet/octahedron-all-edges); `rounded_rectangular_pyramid_apex_has_no_ball_touching_its_four_faces` (fillet/rectangular-pyramid-all-edges)
  - `src/blend/sections.rs`: `conic_rounds_of_a_cylinder_s_rim_are_their_sections_turned_about_its_axis` (fillet/parabolic-cylinder-rim)
  - `src/boolean/mod.rs`: `a_ball_end_mill_move_across_a_sliver_narrower_than_the_classifying_distance` (cnc/ball-end-surface-raster); `a_ball_end_mill_move_across_a_sliver_of_the_cap_before` (cnc/ball-end-surface-raster); `a_ball_end_mill_move_crossing_the_next_ones_side_beside_a_sample_of_its_edge` (cnc/ball-end-surface-raster); `a_ball_end_mill_move_ending_on_a_cap_nearly_square_to_a_cylinder` (cnc/ball-end-surface-raster); `a_column_under_part_of_a_folded_patch_met_with_a_box` (nurbs/folded-patch-notched-at-its-rim); `a_lens_a_millionth_thick` (tangent/thin-lens); `a_paraboloid_tip_a_ten_thousandth_high` (tangent/paraboloid-tip-a-ten-thousandth-high); `a_paraboloid_tip_on_a_face_united` (tangent/paraboloid-tip-on-face); `a_wedge_a_millionth_steep` (tangent/wedge-a-millionth-steep)
  - `src/defeature.rs`: `a_balls_flat_deleted` (edit/ball-flat-deleted); `a_shafts_two_flats_deleted` (edit/shaft-two-flats-deleted)
  - `src/draft.rs`: `a_box_drafted_to_a_narrow_top` (draft/box-top-drafted-away); `a_box_drafted_until_its_top_is_gone_closes_along_a_ridge` (draft/box-top-drafted-away); `an_l_block_drafted_until_its_arms_close_is_refused` (draft/l-block-sides-drafted-until-its-arms-close)
  - `src/fill.rs`: `coons_patch_of_four_lines_is_the_saddle` (fill/coons-patch-of-four-lines); `coons_patch_of_four_parabolas_caps_a_block` (fill/coons-patch-of-four-parabolas)
  - `src/offset/grown.rs`: `an_l_plate_grown_mitres_its_rounds_over_its_inner_corner` (offset/l-block-grown)
  - `src/offset/shape.rs`: `a_bored_frustum_shelled_inwards_is_sealed_below_its_opening` (shell/bored-frustum-sealed-below-its-opening); `a_cone_grown_is_rounded_at_its_apex` (offset/cone-grown); `a_drilled_plate_grown_by_its_hole_closes_it_at_any_size` (scale/drilled-plate-grown-by-its-hole-ten-times-larger); `a_drilled_plate_grown_past_its_hole_dips_over_it` (offset/drilled-plate-grown-past-its-hole); `a_flat_elliptic_cylinder_grown_is_its_parallel_body` (offset/flat-elliptic-cylinder-grown); `a_frustum_shelled_past_its_apex_is_sealed_below_its_opening` (shell/frustum-sealed-below-its-opening); `a_torus_grown_just_to_its_hole_is_a_horn_torus` (offset/torus-grown-to-its-hole); `a_torus_grown_past_its_hole_is_an_apple` (offset/torus-grown-past-its-hole); `an_oblate_spheroid_grown_is_its_parallel_body` (offset/oblate-spheroid-grown); `an_oblate_spheroid_hollowed_keeps_its_inner_parallel_body` (shell/oblate-spheroid-hollowed); `two_holes_widened_until_they_merge` (edit/holes-widened-until-merged)
  - `src/offset/thicken.rs`: `a_bent_sheet_thickened_past_its_bend` (thicken/bent-flange-past-its-bend); `a_closed_sheet_thickened_leaves_out_the_space_inside_its_offset` (thicken/sphere-skin); `a_creased_sheet_thickened_outside_its_crease_is_rounded_there` (thicken/angle-bracket-rounded); `a_frustum_thickened_along_its_slanting_normal` (thicken/cone-frustum); `a_hemisphere_thickened_to_its_centre_is_the_half_ball` (thicken/hemisphere-to-its-center); `an_offset_hemisphere_thickened_outwards` (thicken/hemisphere-both-sides); `an_open_box_thickened_outwards_is_rounded_at_its_edges_and_corners` (thicken/open-box-outward-rounded); `cups_thickened_inside_past_their_bends` (thicken/cup-past-its-bend)
  - `src/pieces/set4a_tests.rs`: `torus_tube_just_reaching_the_axis_is_a_horn_torus` (offset/torus-grown-to-its-hole)
  - `src/sweep/solid/tests.rs`: `a_ball_carried_along_a_curve_is_a_tube` (swept/ball-turned-while-slid); `a_ball_screwed_round_a_helix_tighter_than_itself` (swept/ball-screwed-round-a-tight-helix); `a_ball_screwed_round_a_helix_tighter_than_itself_larger_and_turned` (scale/ball-screwed-round-a-tight-helix-ten-times-larger); `a_ball_swung_across_its_own_centre_line` (swept/ball-swung-across-its-own-center-line); `a_bar_screwed_along_a_fine_thread` (swept/fine-thread-with-sharp-crests); `a_bar_screwed_at_a_growing_lead_over_its_own_start` (swept/square-thread-at-a-growing-lead); `a_bar_turned_partway_into_a_ring_sector` (swept/bar-swung-partway-into-ring-sector); `a_box_screwed_about_a_tilted_axis` (swept/box-screwed-inside-a-tilted-rod); `a_box_screwed_two_turns` (swept/box-screwed-inside-a-rod); `a_coin_turned_about_a_line_through_its_rim` (swept/coin-turned-about-a-line-through-its-rim); `a_cube_turned_whole_about_its_diagonal` (swept/cube-spun-on-its-diagonal-inside-a-block); `a_drum_turned_partway_is_cut_by_a_box` (swept/half-drum-swung-partway-into-ring-sector); `a_leaning_torus_pushed_down_against_its_columns` (swept/ring-pushed-in-at-a-lean); `a_pin_turned_through_a_ring_sector` (swept/pin-swung-through-ring-sector); `a_plane_meeting_an_extrusion_nearly_tangent_united` (cnc/ball-end-surface-raster); `a_ring_pushed_in_past_its_fold_cuts_as_its_sweep_does` (swept/ring-pushed-in-past-its-fold); `a_ring_turned_a_whole_turn` (swept/ring-lying-flat-turned-whole); `a_rod_spun_about_a_line_through_it` (swept/rod-spun-about-a-line-through-it); `a_rounded_block_slid_aslant` (swept/rounded-block-slid-aslant); `a_spring_pushed_through_a_plate_cuts_as_its_sweep_does` (swept/coil-spring-pushed-aslant-through-plate); `a_square_on_a_planet_carrier` (swept/square-on-a-planet-carrier); `a_square_on_a_planet_carrier_as_the_planar_cut_takes_it` (swept/square-on-a-planet-carrier); `a_torus_leaning_past_its_fold_pushed_down` (swept/ring-pushed-in-past-its-fold); `a_torus_slid_square_to_its_axis_past_its_hole` (swept/ring-slid-flat-past-its-hole); `an_end_mill_turned_about_a_line_through_its_ends` (swept/end-mill-turned-about-a-line-through-its-end); `consecutive_moves_of_a_ball_end_mill_united` (cnc/ball-end-surface-raster); `probe_tumbling_torus` (swept/tumbling-torus-near-orthogonal-thick)

- brep-conformance (MIT OR Apache-2.0, Copyright (c) 2026 Springcraft, Inc.):
  - `src/blend/mod.rs`: `a_post_foot_chamfered_on_a_ball_ends_on_the_posts_side_faces` (a generated case, chamfer-post-foot-on-a-ball-64d882b36a7a3ed2); `a_rim_round_whose_contact_never_reaches_its_end_faces_is_refused` (a generated case, fillet-hole-rims-in-a-ball-past-their-limit-645a22cbe509d8cb); `a_round_touching_its_face_beside_the_middle_of_the_edges_across_it` (a generated case, fillet-limits-9610fdb8c067f312); `fillets_over_an_l_prisms_concave_edge_swing_round_it` (a generated case, opened-l-prisms-75aab52c31985bc5 (rounded to 3 decimals))
  - `src/blend/runover/faces.rs`: `faces_sharing_an_edge_are_rounded_as_the_edge_is` (the API document's example of `fillet_faces`)
  - `src/blend/runover/mod.rs`: `a_blocks_top_round_rides_its_foot_where_its_front_is_short` (a generated case, fillet-rides-a-rim-inside-10daf60ac36276cb); `a_round_at_a_walls_foot_rides_the_rim_of_a_hole_through_the_wall` (fillets/rides-a-hole-rim); `a_turned_bosss_top_round_rides_its_foot_all_round` (a generated case, fillet-rides-a-rim-inside-turned-2edc12fa1a83c888); `a_walls_foot_round_rides_the_ledges_front_rim_and_ends_at_the_walls_ends` (a generated case, fillet-rides-a-rim-11443486f0195adb)
  - `src/blend/sections.rs`: `a_parabolic_round_of_a_box_edge_takes_a_sixth_of_the_setback_squared` (the API document's example of `fillet_conic`)
  - `src/boolean/interference.rs`: `a_box_and_a_cylinder_on_its_edge_share_a_quarter_of_the_cylinder` (the API document's example of `interference`)
  - `src/boolean/mod.rs`: `a_ball_touching_another_from_inside` (a generated case, spheres-touching-e42bbea7c26e6c31); `a_coil_cut_along_by_a_cylinder` (a generated case, helices-497d00e416dcafe6); `a_fine_thread_fused_into_a_thin_nut` (a generated case, part-nut-thin-m10-fine-860ada9e67214fbc); `a_threaded_nut_countersunk` (a generated case, part-nut-m12-b84ca89894a9f887); `coaxial_cylinders_a_hair_apart_share_the_thinner` (a generated case, coaxial-nearly-equal-3b9cc840331dd265); `crossing_cylinders_far_from_the_origin` (a generated case, far-from-origin-e903ad474781f326); `prisms_on_an_outline_and_the_same_moved_a_hair` (a generated case, spline-prisms-a4920555d4af3634)
  - `src/boolean/pristine.rs`: `boxes_a_hair_apart_left_as_they_were` (a generated case, near-coincident-boxes-aeecbbfa60ee3d5a)
  - `src/distance.rs`: `a_ball_in_a_hollow_nearly_round_it` (a generated case, islands-f2c8b40f07259e2c); `a_cone_on_its_apex_above_a_box` (a generated case, separated-84f3648247c7ad68); `a_point_nearest_the_side_of_a_frustum` (a generated case, nearest-points-de9dd85159f68488); `coaxial_cylinders_a_hair_wider_overlap` (a generated case, coaxial-nearly-equal-0ca2b7e1c3a8466c)
  - `src/draft.rs`: `a_box_top_moved_up` (the API document's example of `move_faces`)
  - `src/hidden_lines.rs`: `a_box_seen_from_a_corner_shows_nine_edges_and_hides_the_three_at_the_far_corner` (its suite's hidden-line case of the same solid (`suite/src/generate/drawing.rs`)); `a_cylinder_seen_from_above_hides_the_far_half_of_its_bottom_rim` (its suite's hidden-line case of the same solid (`suite/src/generate/drawing.rs`))
  - `src/io/step/mod.rs`: `a_half_sphere_between_meridians_read_back_by_its_face_sense` (a generated case, seams-poles-4212165a07046e15); `overlapping_spheres_united_survive_a_step_round_trip` (a generated case, sphere-sphere-5b4738be92009c78); `windings_survive_a_step_round_trip` (a generated case, thread-runout-m8-on-the-shank-a9477b02ed44f8b1 and a helices case)
  - `src/io/step/write.rs`: `prisms_on_a_periodic_outline_and_the_same_moved_a_hair_written` (a generated case, spline-prisms-6b020cd46796a72f)
  - `src/offset/grown.rs`: `an_l_plate_grown_mitres_its_rounds_over_its_inner_corner` (a generated case, offset-l-prisms-03d9c063656e65fe (second outline, rounded to 3 decimals))
  - `src/offset/shape.rs`: `a_slot_wall_pushed_across_closes_the_slot` (a generated case, closing-offsets-5a69e057ac5c9919)
  - `src/primitives.rs`: `slab_with_a_bump_in_the_middle` (the API document's example of `slab`)
  - `src/properties.rs`: `steep_height_fields_measured` (a generated case, slabs-e5ae69d6b3dd18f5); `tori_cut_by_others_boxed_tightly` (a generated case, bounding-boxes-8a39f7476c07e206)
  - `src/properties/local.rs`: `a_box_has_its_faces_normals_and_none_on_its_edges_and_corners` (the API document's example of `normal`); `a_cylinder_bends_round_its_axis` (the API document's example of `curvature`)
  - `src/raycast/tests.rs`: `box_faces` (the API document's example of `raycast`)

- CadQuery 2.8 (Apache-2.0):
  - `src/pieces/set38/correspond.rs`: `circles_and_ellipses_that_start_alike_are_not_split` (tests/test_free_functions.py:1172-1176)

- CadQuery/cadquery-contrib (MIT, Copyright (c) 2018 Dave Cowden):
  - `src/boolean/mod.rs`: `countersunk_holes_over_rounded_edges` (examples/Remote_Enclosure.py)

- cq_warehouse (Apache-2.0, Copyright 2021 and 2022 Gumyr):
  - `src/blend/mod.rs`: `rims_of_a_hollowed_loft_round_where_its_walls_change_faces` (examples/utah_teapot.py)
  - `src/offset/shape.rs`: `a_dome_meeting_its_axis_at_an_angle_hollowed` (examples/utah_teapot.py)

- LatticeQuery (Apache-2.0, Copyright 2022 Nikita Letov):
  - `src/boolean/mod.rs`: `struts_meeting_at_a_lattice_node`, `struts_meeting_square_at_their_ends_cross_at_the_points_their_sides_touch` (lq/topologies/tco.py)

- MaikBrand/3D-prints (Apache-2.0):
  - `src/blend/mod.rs`: `corners_rounded_with_balls_as_wide_as_the_top_fillets` (Sabrent_13_port_USB_hub_stand.py)

- Roger-random/cadquery_tests (MIT, Copyright (c) 2024 Roger Cheng):
  - `src/blend/mod.rs`: `a_fillet_between_cylinders_ends_on_a_leaning_floor` (lathe/tail_stock_handle.py)

- tanius/smallopticalsorter (Unlicense):
  - `src/blend/mod.rs`: `a_fillet_rolls_across_a_strip_narrower_than_it_onto_the_fillet_beyond`, `a_chain_rolls_across_a_strip_narrower_than_it_onto_the_fillet_beyond` (mechanics/plate_bracket.py)

## Licence of the brep-bench and brep-conformance cases

Both are used under the MIT licence:

> Copyright (c) 2026 the brep-bench contributors\
> Copyright (c) 2026 Springcraft, Inc.
>
> Permission is hereby granted, free of charge, to any person obtaining a copy
> of this software and associated documentation files (the "Software"), to deal
> in the Software without restriction, including without limitation the rights
> to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
> copies of the Software, and to permit persons to whom the Software is
> furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all
> copies or substantial portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
> IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
> FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
> AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
> LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
> OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
> SOFTWARE.
