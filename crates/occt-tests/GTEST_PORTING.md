# GTest porting status

Hand translations of OCCT GTests live in `tests/gtest_<toolkit>/`, one module per C++ file.
In scope: computational geometry and topology toolkits. Out of scope: TKernel (OS/collections/strings),
visualization, data exchange, OCAF, TKHLR, TKExpress.

Translation rules: tests use kentron's own API, not OCCT names; `docs/occt-mapping.md` maps
one to the other (extend it as new concepts are ported). Each module keeps the name of its
OCCT source file and each OCCT test keeps a counterpart, even when the translation is
trivial, so coverage stays traceable.

- `Handle(Geom_X)` becomes a plain owned value; `DownCast` becomes a `match` on the
  `Curve` / `Surface` enums; a null handle becomes `Option`.
- Topology operates on a `topology::Model` created in the test and passed to every call.
- `EXPECT_THROW` on a constructor becomes `assert!(...try_new(...).is_none())`; other
  exceptions become panics checked with `assert_panics!`.
- Tests relying on mutating an object through one handle and observing the change through
  another have no direct equivalent: restructure them and say so in a comment.

## Deviations from OCCT

Tests whose expectation intentionally differs from OCCT's:

| test | OCCT expects | kentron expects | why |
|---|---|---|---|
| `gtest_tkbrep::brep_tools_gtrsf_modification::tolerance_tracks_current_transformation` (shear case), `surface_located_bezier_transforms_evaluated_geometry` | tolerance unchanged (0.1); 0.2 x 4 (largest diagonal entry) | 0.1 x golden ratio; 0.2 x largest singular value | a tolerance must grow by the largest stretch (max singular value) to cover the deformed tolerance zone; OCCT uses the spectral radius |
| `gtest_tkprim::brep_prim_api_make_torus::partial_torus_{zero_to180, minus180_to_zero, 180_to360, positive_range, negative_range}`, `root_cause_height_ordering_assumption` | invalid shape | valid shape | OCCT asserts a documented limitation of its implementation; the solid is well defined |

| `gtest_tkbrep::brep_graph_compact::history_mode_records_mapping`, `history_survives_compact_with_remapped_ids` | `Compact:Remap` history events | no events; ids in the history are rewritten, `CompactReport::renumbered` counts renumbered nodes | compaction is bookkeeping, not a modeling operation |
| `gtest_tkbrep::brep_graph_deduplicate::canonicalize_surfaces_rewrites_without_history`, `history_records_merge_events` and other dedup history counts | one `Dedup:Canonicalize*` event per shared surface/curve, `Dedup:Merge*` per merged node | no event for geometry sharing; one `"deduplicate"` `Replaced` event per merged node | sharing geometry does not change any topology node |
| `gtest_tkbrep::brep_graph_deduplicate::idempotent_*` | second run may report rewrites again | second run reports none | already-shared geometry is not rewritten |
| `gtest_tkbrep::brep_graph_sparse_model::compact_remove_part_shape_empties_part`, `remove_*` | removal leaves dangling references until `CleanupRemovedReferences`; removing a part's solid retires its occurrence | `remove_node` cleans up immediately; the part stays, with no shape | no half-removed state; a part's shape is not an instance |
| `gtest_tkg3d::geom_api_extrema_curve_curve` | `Distance(i)` in solver order | extrema sorted by increasing distance | a stable, meaningful order |
| `gtest_tkg2d::geom2d_api_inter_curve_curve::intersecting_ellipses_points_lie_on_both` | roots checked with OCCT's Newton solver on a trigonometric equation | each point checked on both ellipses | same property, without porting `math_NewtonFunctionRoot` |
| `gtest_tkgeombase::extrema_pc2d_conics::circle::multiple_periods_return_every_extremum` (and every `PointCurveSearch` result) | extrema in solver order (period by period, minima first) | extrema sorted by increasing parameter | a stable, meaningful order |
| `gtest_tkbo` (every `validate_result`) | surface area within ±5000 | within 1e-4 relative | a ±5000 tolerance accepts nearly any result, and hid the two expectation bugs below |
| `gtest_tkbo::brep_algo_api_cut::complex_profile_*` (H4, H5, H8, H9, I1–I4, I7–I9) | profiles built without the `p 0 0 -1 1 0 0` their comments quote | `p` restored | the expected areas are those of the DRAW scripts, which have it (H4: 98000 with it, 95000 without) |
| `gtest_tkbo::brep_algo_api_fuse::nurbs_box_plus_narrow_box_c4`, `c5`, `b7`, `b8`, `c8`, `c9` | areas 6.75, 7.75, 6.25 | 7, 10.5, 8.5 | the tests build other boxes than the DRAW scripts they cite but kept those scripts' areas; these are the areas of the boxes built |
| `gtest_tkbo::brep_algo_api_fuse::large_prism_with_oblong_prism_right_side_j5`, `j6`, `j7` | area 180.283 | 178 | 180.283 is the DRAW script's, fusing an oblong prism with rounded ends; the test fuses a 1 x 2 x 2 box instead |
| `gtest_tkbrep::brep_graph_revisions::adding_an_instance_bumps_the_assembly` | child product's revision bumped too | only the assembly's | a product does not store its instances |
| `gtest_tkmath::bvh_box::area_degenerate_box2_d` | area of a flat rectangle: width + height (5) | 0 | OCCT's `Area` serves its surface area heuristic; kentron's `BoundingBox2::area` is the area |
| `gtest_tkg2d::geom2d_offset_curve::rational_bspline_offset_approximation_keeps_length` | length 3.1415850499856011 within 1e-6 | π within 1e-5 | the expected value carries OCCT's particular approximation error (7.6e-6 short of π, within its 1e-4 tolerance); another approximation within tolerance has another length. The check against π still catches the bug (a wrong offset) |
| `gtest_tkgeombase::project::cone_circle_parallel_axes_gives_line`, `cone_circle_opposite_normal_gives_reversed_line` | a coaxial circle of radius 2 (off the cone) maps to a `v = const` line | the circles are put on the cone | `analytic_pcurve` is for curves lying on the surface and rejects others (callers such as `unify` rely on that); OCCT's `ProjLib_Cone` projects any coaxial circle |
| `gtest_tkgeombase::project::offset_projection_preserves_distance_and_trim` | the pcurve's derivatives equal the projected tangents within 1e-9 | positions within 1e-9 only | the projection of a curve off the plane (`projected_pcurve`) is a B-spline fit within the tolerance, which bounds positions, not derivatives; OCCT builds an exact 2D offset curve here |
| `gtest_tkg3d::geom_bezier_curve::weight_array_bounds` | equal weights make a polynomial curve (`IsRational` false) | the weights are kept and reported | kentron keeps the weights it is given; the curve evaluates as the polynomial one, which is checked |
| `gtest_tkg3d::geom_trimmed_curve::copy_preserves_authored_periodic_ranges_and_ownership` (range -8..8), `gtest_tkg3d::geom_adaptor::make_curve_periodic_intervals_preserve_parameter_chart`, `gtest_tkg2d::geom2d_adaptor::make_curve_periodic_intervals_preserve_parameter_chart` (range 7..21) | a trim of a periodic curve longer than a period keeps its last parameter | the last parameter moved by whole periods into (first, first + period] | kentron's `TrimmedCurve` keeps a trim of a periodic basis within one period (documented in `TrimmedCurve::new`) |
| `gtest_tkfeat::brep_feat_make_dprism::outward_separate_feature_has_rounded_corner_volume` | volume 36h + 12·s·h² + (π/3)·s²·h³ (corners rounded on the widening side) | 36h + 12·s·h² + (4/3)·s²·h³ (195.4299 for h = 5, angle 0.05) | kentron's outward draft keeps sharp corners (a frustum of a square pyramid, whose closed form the volume matches); OCCT's rounds them |
| `gtest_tkgeomalgo::geom2d_int_ginter::semi_infinite_coincident_domains` (and point/segment counts throughout `geom2d_int_ginter`) | one overlap segment of a line bounded on one side | the line trimmed to [0, 1000] or [-1000, 0], the overlap reported by its two end points | kentron's 2D intersection reports points only; the ends checked are the same |

## Not ported

OCCT tests that check implementation details with no counterpart in kentron. Each test
module's header comment lists the ones it skips.

| test(s) | reason |
|---|---|
| `TopoDS_Builder_Test`: `TShapeFlags`, `Add_SetsModifiedFlag`, `Remove_SetsModifiedFlag`; `TopoDS_TShape_Test`: `FlagSettersGetters`, `Orientable_DifferentTypes`, `FlagsIndependent`; `TopoDS_Edge_Test`: `BUC60828_InfiniteFlag` | OCCT `TShape` bookkeeping flags (`Free`, `Modified`, `Checked`, `Infinite`, ...) |
| `TopoDS_Iterator_Test`: `OCC30708_1_InitializeWithNullShape`, `ValueThrowsWhenNotMore` | kentron has no null shapes; Rust iterators return `None` past the end |
| `BRepTools_GTrsfModificationTest`: `Curve2dAndVertexParameterPreserveParametrization`, `PolygonOnTriangulation_PreservesDeflection`; `BRepTools_TrsfModificationTest`: `ParameterlessPolygonOnTriangulationDoesNotThrow` | pcurves / mesh polylines bound to a face without a wire, vertex parameters on edges: partial topology OCCT allows and kentron's coedge model does not |
| binary round trips in `BRepTools_Test` | OCCT's binary BRep format (BinTools) |
| BRepGraph_EventBus, Lock, PermissionUpdate, MutGuard, DeferredInvalidation, CacheRegistry, LayerIterator, LayerTopoSupplement, ItemId, TypedIdDispatch | BRepGraph framework mechanics (event dispatch, locking, RAII mutation guards, plug-in layers, generic id unions) |
| BRepGraph_Reconstruct, BRepGraphInc_PopulateRegression; import-pipeline tests in BRepGraph_Build and elsewhere | conversion between BRepGraph and OCCT's TopoDS shapes, which kentron does not have |
| `BRepGraph_LayerHistory_Test`: `Absorb_*` (6) | bridge from OCCT's `BRepTools_History` keyed by `TopoDS_Shape` |
| `BRepGraph_Compact_Test`: `FindNodeStillWorksAfterCompact`, `CacheMesh_*` (3), `Compact_Preserves{DeletedItemUidHistory, ItemUidHistoryMappings}` | TopoDS bindings; the mesh cache layer; item-UID history (removal does not write history in kentron, and a `History<StableId>` is unaffected by compaction by construction) |
| `BRepGraph_Deduplicate_Test`: duplicate-pcurve tests (7), `RoundTrip_*`, `Build_SharedTFace_*`, `ParallelBuild_*`, `RestoresHistory*` (3) | coedges outside any wire; TopoDS round trips; parallel import; kentron never toggles the history's enabled flag |
| `BRepGraph_Copy_Test`: runtime mesh-cache and cache-service tests (4), `CopyBox_SharedGeometry`, `CopyGraph_PreservesSupplementAttachmentsAndUids`, `CopyGraph_NonEmptyTargetUsesSetterPathForPersistentMesh` | caches; geometry sharing between graphs (geometry is by value); OCCT's side layer for internal vertices; copy-into-non-empty is `Model::import` |
| `BRepGraph_Transform_Test`: `LocationOnly_NoCopyGeom`, `TransformNode_CopyGeomAndMesh_DropsRuntimeCache`, `PerformIntoNonEmptyTargetDoesNotMoveExistingVertices` | shared-geometry placement mode (`Shape::moved`); caches; no transform-into-target operation |
| `BRepGraph_Validate_Test`: `DocumentRootReferencedByOccurrence_Detected`, `Audit_DetectsSharedOwnedUse`, `RemoveNodeMaintainsActiveCount`, `Audit_ValidatesCoEdgeUIDs*`, `BoundsCheck_InvalidIndex` (merged into `orphan_curve_slot_is_an_error`) | root products are derived, not stored; shared slots are legal (deduplication); internal counters |
| `BRepGraph_Assembly_Test`: `Build_*AutoCreatesRootProduct`, `Add_*` (6), `ShapesView_*` (5), `LinkProducts_ParentOccurrenceMustMatchParentProduct`, `MutProduct_RAII`, `MutInvalidAssemblyDefs_*`, `NodeId_Helpers`, `UID_IsAssembly`, repeated count/relations variants | products are created explicitly, not on import; TopoDS reconstruction; occurrence-path disambiguation (kentron instances have no parent occurrence); mutation guards; id-kind helpers |
| BRepGraph_CacheMesh | the runtime mesh cache and its staleness tracking; kentron stores meshes on faces and coedges and exposes `Model::revision` for freshness checks |
| `BRepGraph_Polygon_Test`: `*_Roundtrip_*`, `Polygon3D_Captured_WhenPresent`, `VertexPointRepresentations_*`; `BRepGraph_EdgeCases_Test`: null-shape and rebuild tests, `ParallelBuild_*` | TopoDS round trips; vertex parameters on curves/surfaces (not stored in kentron); a rebuilt model is a new `Model` |
| `BRepGraph_Test`: `Reconstruct*`, `Shape_*`, `HasOriginalShape_*`, allocator, parallel-build and rebuild-UID tests, `Remove*_PrunesOrphan*`, `RemoveShapeRoot_*`, `AddPCurve_*`, `DetectToleranceConflicts_*` | TopoDS reconstruction; detaching never removes implicitly; coedges outside wires; vacuous on a box |
| `BRepGraphInc_Test`: `Populate_*`, `Reconstruct_*`, `*_RoundTrip_*` via TopoDS, `Storage_*`, `Relations_*` (reverse-index maintenance), supplement-layer routing, `ParityOrientation*` | TopoDS import/export; storage internals and the incremental reverse index; OCCT's side layer for internal/external sub-shapes |
| `BRepGraph_ShapesViewImport_Test`: `Mutable*Definition`, `MutInvalidTopologyDefs_*`, `AddWireToFace_*`, `AddWithHistory_*`, `SkipsFirstNode` and duplicates; `BRepGraph_ScenarioMatrix_Test`: reconstruct / populate round trips, `*_HasNoOriginal`, `*_ShapeReconstructsSubEdge` | mutation guards; the same edges in two wires of one face; TopoDS import and original-shape bindings |
| `BRepGraph_RefId_Test`: `RefUID_*`, `RefDomain_Stamp*`, `MutFaceRef_*`, `StaleRefUID_*` | no default/generation-tagged stable ids; stamps are for nodes only; a rebuilt model is a new `Model` |
| Geometry `Copy*` tests (copy constructors, `Copy()`, copy independence), `WeightsArray_*`, null-handle and 1-based-index checks | geometry values are plain `Clone` data; weights are `Option<&[f64]>` / `weight(i)` |
| Geom2d/Geom `*Eval` curve and surface families (AHT/T-Bezier, spirals, involute, sine wave, helix, quadric patches) | recent non-core OCCT additions; candidates for later |
| `*GridEval*`, `*Hash*`, `GeomAdaptor_Transformed*` | batch-evaluation, hashing and adaptor-caching internals |
| `BRepGraph_VersionStamp_Test`: `DefaultStamp_IsInvalid`, `IsStale_InvalidStamp_ReturnsTrue`, `IsStale_DeferredMode_TracksCorrectly`, `GenericItemUID_*`, `StampOf_RemovedUse_*`, `GraphGUID_*`, `ToGUID_*` | no default/invalid stamps (`Option<Stamp>`); deferred invalidation; stamps of use and geometry records; GUID persistence |
| `BRepGraph_MutationGen_Test`: `OwnGen_DeferredMode`, `SubtreeGen_Deferred*`, `EditorCreationRegistersOwnGeneration` | deferred invalidation; in kentron new records start at revision 0 (OCCT counts creation-time wiring as edits) |
| `GeomLib_Test`: `CancelDenominatorDerivative_*`, `ParameterArrays_*`, `DensifyArray_*`, `FuseIntervals_*`, `IsIsoLine_*`, `GTransformLine_*` | approximation-internal reparametrization and array helpers; `isIsoLine` is internal; kentron has no 2D affine transformation |
| `Hermit_Test`, `LProp_CurAndInf_Test`, AdvApp2Var_*, AppCont_ContMatrices | internals of rational approximation and of the AdvApp2Var/AppCont approximation engines; `LProp_CurAndInf` is a result container (kentron returns a sorted `Vec<CurvatureFeature>`) |
| `IntAna_IntQuadQuad_Test`: `NextCurveBoundaryConditions` | out-of-range index exceptions; curve links are `Option<(usize, bool)>` |
| GeomBndLib_*: `*_CompareWithBndLib`, `AdaptorConstructor_*`, `TrimmedCurveHandle_*`, `*_UsesBasisSpecialization`, `SamplingHelpers*` | compare OCCT's two bounding-box implementations (or its adaptor/handle entry points) with each other; kentron has one, `geometry::bounds` |
| ExtremaPC/ExtremaPC2d: `TransformedCurve_CompoundScale_*PreservesParameter`, `ScaledTransformedOffsetUsesParameterSafeFallback`; dispatcher-vs-specialist comparisons, null-handle, ownership and result-storage tests; `*RefreshesPartitionAfterMutation`, `AnalyticalDispatchCopiesPrimitiveGeometry`, `GridUtilities*`; ExtremaPC2d_DistanceFunction, ExtremaPC2d_GridEvaluator, ExtremaPC2d.hxx helpers | OCCT's transformed-curve adaptor (keeps the untransformed parameter); one search instead of per-type evaluators; evaluator caches and internal helpers |
| ExtremaPC2d_OtherCurve | needs `Geom2dEval_SineWaveCurve` (Eval families are not ported) |
| BVH_BuildQueue, BVH_QuickSorter, BVH_RadixSorter, BVH_DistanceField | internals of OCCT's tree builders (parallel build queue, sorting by Morton codes) and its voxel distance field |
| BVH_Ray | a ray type caching the inverse direction; kentron's rays are an origin and a direction (`BoundingBox::ray_interval`, `Bvh::along_ray`, tested with BVH_Tools) |
| BVH_Triangulation | OCCT's primitive set (vertices, element indices, reordering during builds); a `Bvh` is built over boxes, a triangle's being `BoundingBox::from_points` |
| C++ id mechanics in BRepGraph_NodeId/RefId/RepId (`++`, hashing across types, invalid enum values) | no Rust counterpart |


## OCCT update to 4dbfdcc (2026-11-11)

The ports were brought from OCCT 3d097a03 (2026-08-24) to 4dbfdcc448c0 (2026-11-11). Test and
line counts in the tables below are those of 4dbfdcc.

- Ported files modified upstream: their new tests are ported (or listed in the module's
  header as not ported), changed expectations followed. Kentron fixes found on the way:
  knot-aware sampling in `measure::curve_on_surface_deviation`; inflections and curvature
  extrema found exactly at knots (and none from evaluating beyond a trimmed end) in
  `props`; exact projections of offset curves onto a plane along their direction
  (`project::curve_on_plane`, `Model::pcurve_on_plane`, which now projects curves off the
  plane too); `BSplineCurve::is_g1` on periodic curves at any period; the offset of a plane
  with a reversed parameter; `math::closest_point_on_triangle` on thin triangles.
- Files of unported toolkits that changed upstream (e.g. `ShapeConstruct_ProjectCurveOnSurface`,
  `BRepFilletAPI_MakeFillet`, `BOPAlgo_PaveFiller`, `BRepOffset_MakeOffset`, the `math_*` and
  `Math*` files, `BSplCLib`/`BSplSLib`) stay unported; their counts are updated.
- Deleted upstream: all 50 `BRepGraph*`/`BRepGraphInc*` test files (OCCT removed its BRepGraph
  framework). Kentron's ports in `tests/gtest_tkbrep/brep_graph_*` test kentron's own topology
  model and are kept; their rows say "OCCT source removed at 4dbfdcc".

### Expected failures

Tests marked `#[should_panic] // expected to fail: <reason>` pass while kentron fails them,
and fail (as a reminder to drop the marker) once kentron passes. Those added at 4dbfdcc:

| test | reason |
|---|---|
| `gtest_tkgeombase::geomlib_check_curve_on_surface`: 12 residual tests at coordinates or parameters of 1e6–1e12, 2^30, 1e300 | rounding-level: OCCT forms the residual in compensated arithmetic, kentron in plain double precision |
| `gtest_tkgeombase::geomlib_check_curve_on_surface::{matching_splines_with_large_constant_coordinate, surface_residual_preserves_end_span_extrapolation}` | coordinates of 1e307 / the largest double, evaluation at v = 2^64 with degree 25: kentron's surface evaluation overflows |
| `gtest_tkgeombase::project::cone_hyperbola_projection_preserves_parameters_far` | known gap: the pcurve fit fails within 5e-5 where the hyperbola reaches 6e5 from the cone's apex |
| `gtest_tkgeombase::extrema_pc_curve::generic_adaptor_preserves_short_native_bspline_domain_tiny` | known gap: extrema within the absolute parametric tolerance (1e-9) of a domain end are put at the end, and this domain is 1e-12 long |
| `gtest_tkg3d::geom_bspline_surface::periodic_trim_uses_interior_seam_derivative` | known gap: a trim of a periodic B-spline surface ending on a knot evaluates its derivatives there from beyond the trim |
| `gtest_tkmath::gp_dir::stored_unit_components_preserve_binary_values` | rounding-level: normalizing (0, 1/√2, 1/√2) again moves its last bits |
| `gtest_tkmath::gp_torus::coefficients_quartic_part_is_rotation_invariant` | rounding-level: the quartic coefficients formed from the rotated frame differ from 1 and 2 in the last bits |
| `gtest_tkbrep::brep_tools::shared_edge_triangulations_preserve_face_normals_ascii` | known gap: the BRep reader skips meshes (as for `mod_data_bug_31946_triangle_options`) |
| `gtest_tkgeombase::project::regular_projection_near_singular_surface_derivatives` | known gap: from t = 1e-12 the projection runs as the square root of the parameter and no pcurve is fitted within the linear tolerance |
| `gtest_tkgeombase::project::projection_derivatives_include_normal_offset_curvature` | the projected pcurve is a fit within the tolerance, bounding positions, not derivatives (0.9999957 for 1 within 1e-6); OCCT evaluates the projection exactly |
| `gtest_tktopalgo::brep_check::plane_without_pcurve_is_independent_of_surface_origin` | rounding-level: plane parameters of points 1e9–1e10 from the plane's origin are off by more than 1e-7 |
| `gtest_tktopalgo::brep_check::exact_plane_distance_is_independent_of_parameter_origin` | rounding-level: pcurve poles near -2^48 are 1/16 apart in double precision |
| `gtest_tkfillet::chfi3d_is_tangent_faces::shallow_crease_fillet_and_chamfer_at_a_milliradian` | known gap: `blend` counts faces tangent where the cosine deficit of their normals is under 1e-6, so creases under about 1.4e-3 rad are refused (the threshold drives fillet propagation and is left alone) |
| `gtest_tkgeomalgo::geom_int_int_ss::offset_cylinder_plane_at_rounded_boundary_far` | known gap: with the cylinder at v in [1e6, 1e6 + 30], the section of the offset B-spline cylinder with the plane has an edge off the circle (radius 8.5 for 9) |
| `gtest_tkgeomalgo::int_patch_walking::approximation_preserves_cone_cylinder_intersection` | known gap: branch points of a cylinder (radius 97.5) and a wide cone (radius 4365) lie 1.02e-6 off the cone (OCCT: 2e-7), on the cylinder to 3e-14 |

### New upstream files

106 test files were added upstream. Those of in-scope toolkits (65) have rows in the toolkit
tables below; 26 have ports (some partial), the others are not ported, each with its reason. Skipped as out of scope (41):

| toolkit | files |
|---|---|
| TKernel | NCollection_PagedContainers, Precision, Standard_HashUtils, Standard_ReadLineBuffer, Standard_SHA256, TCollection_UtfIterator, TCollection_UtfString |
| data exchange (TKDE, TKDECascade, TKDEOBJ, TKDESTEP, TKDESTL, TKDEVRML, TKXSBase) | DE_ValidationUtils, DE_Wrapper, DEXCAF_Provider, DEOBJ_Provider, RWObj_Reader, APIHeaderSection_MakeHeader, RWStepDimTol_RWRunoutZoneDefinition, RWStepShape_RWMeasureQualification, StepAP214_ExternallyDefinedGeneralProperty, StepAP214_UnequalTolerance, STEPCAFControl_GDTProperty, STEPCAFControl_Reader, STEPCAFControl_Writer, STEPControl_ActorRead, StepData_StepReaderData, StepShape_OrientedEdge, StepToGeom, StepVisual_DraughtingModel, RWStl_Reader, VrmlAPI_CafReader, VrmlData_IndexedFaceSet, VrmlData_IndexedLineSet, VrmlData_Scene, XSAlgo_ShapeProcessor |
| OCAF (TKCDF) | LDOM |
| visualization (TKOpenGl, TKV3d) | OpenGl_Text, OpenGl_View, OpenGl_Workspace, SelectMgr_SelectableObject |
| TKHLR | Contap_HContTool, Contap_TheIWalking, HLRBRep_Curve, HLRBRep_Surface |
| TKBRep | BinTools (OCCT's binary BRep format) |

## TKMath (125 files)

| file | tests | lines | status |
|---|---|---|---|
| Bnd_B2_Test.cxx | 18 | 264 |  |
| Bnd_B3_Test.cxx | 21 | 338 |  |
| Bnd_BoundSortBox_Test.cxx | 9 | 331 |  |
| Bnd_Box2d_Test.cxx | 38 | 443 |  |
| Bnd_Box_Test.cxx | 47 | 881 |  |
| Bnd_OBB_Test.cxx | 6 | 106 |  |
| Bnd_Range_Test.cxx | 54 | 511 |  |
| Bnd_Sphere_Test.cxx | 20 | 224 |  |
| BSplCLib_Cache_Test.cxx | 9 | 616 |  |
| BSplCLib_Test.cxx | 28 | 1123 |  |
| BSplSLib_Cache_Test.cxx | 10 | 1124 |  |
| BSplSLib_Test.cxx | 11 | 223 |  |
| BVH_BinnedBuilder_Test.cxx | 14 | 298 | done (2 not ported) |
| BVH_Box_Test.cxx | 86 | 1134 | done (15 not ported: 4D, single precision, constexpr, corner setters) |
| BVH_BuildQueue_Test.cxx | 17 | 389 | not ported |
| BVH_DistanceField_Test.cxx | 1 | 133 | not ported |
| BVH_LinearBuilder_Test.cxx | 15 | 330 | done (3 not ported) |
| BVH_PairDistance_Test.cxx | 2 | 240 | done |
| BVH_QuickSorter_Test.cxx | 13 | 322 | not ported |
| BVH_RadixSorter_Test.cxx | 35 | 449 | not ported |
| BVH_Ray_Test.cxx | 19 | 268 | not ported |
| BVH_ShapeSelect_Test.cxx | 2 | 244 | done |
| BVH_SpatialMedianBuilder_Test.cxx | 15 | 398 | done (3 not ported) |
| BVH_SweepPlaneBuilder_Test.cxx | 10 | 314 | done |
| BVH_Tools_Test.cxx | 51 | 927 | done (5 single-precision not ported; projection region/indices, float and 4D parts of the 4dbfdcc tests not ported) |
| BVH_Traverse_Test.cxx | 21 | 666 | done (2 null-tree tests not ported) |
| BVH_Tree_Test.cxx | 23 | 399 | done (22 not ported: node-by-node construction) |
| BVH_Triangulation_Test.cxx | 16 | 328 | not ported |
| Convert_CircleToBSplineCurve_Test.cxx | 6 | 163 |  |
| Convert_CompBezierCurvesToBSplineCurve_Test.cxx | 10 | 289 |  |
| Convert_CompPolynomialToPoles_Test.cxx | 4 | 153 |  |
| Convert_ConeToBSplineSurface_Test.cxx | 4 | 112 |  |
| Convert_CylinderToBSplineSurface_Test.cxx | 5 | 132 |  |
| Convert_EllipseToBSplineCurve_Test.cxx | 4 | 139 |  |
| Convert_GridPolynomialToPoles_Test.cxx | 2 | 121 |  |
| Convert_HyperbolaToBSplineCurve_Test.cxx | 3 | 139 |  |
| Convert_ParabolaToBSplineCurve_Test.cxx | 3 | 100 |  |
| Convert_SphereToBSplineSurface_Test.cxx | 6 | 141 |  |
| Convert_TorusToBSplineSurface_Test.cxx | 7 | 148 |  |
| CSLib_Test.cxx | 36 | 891 |  |
| ElCLib_Test.cxx | 13 | 448 |  |
| ElSLib_Test.cxx | 11 | 334 | done (torus functions become `Torus` evaluation and `Torus::parameters`) |
| gp_Ax3_Test.cxx | 2 | 144 | done (`FromUnitAxes` not ported: no constructor from stored axes) |
| gp_Circ_Test.cxx | 8 | 96 | done |
| gp_Dir2d_Test.cxx | 14 | 138 | done |
| gp_Dir_Test.cxx | 19 | 208 | done (1 rounding-level expected failure) |
| gp_GTrsf_Test.cxx | 2 | 55 | done |
| gp_Hypr_Test.cxx | 2 | 38 | not ported (default hyperbola with infinite radii; kentron hyperbolas have no default) |
| gp_Lin_Test.cxx | 13 | 137 | done |
| gp_Mat_Test.cxx | 1 | 35 | done |
| gp_Pln_Test.cxx | 11 | 124 | done |
| gp_Pnt2d_Test.cxx | 14 | 171 | done |
| gp_Pnt_Test.cxx | 16 | 181 | done |
| gp_Quaternion_Test.cxx | 5 | 186 | done |
| gp_Torus_Test.cxx | 3 | 147 | done (OCC26746 and the rotated quartic part are expected failures) |
| gp_Trsf_Test.cxx | 3 | 96 | done (2D-to-3D conversion of a mirror not ported) |
| gp_Vec2d_Test.cxx | 17 | 180 | done |
| gp_Vec_Test.cxx | 18 | 187 | done |
| gp_XYZ_Test.cxx | 17 | 160 | done |
| math_BFGS_Test.cxx | 13 | 561 |  |
| math_BissecNewton_Test.cxx | 12 | 298 |  |
| math_BracketedRoot_Test.cxx | 14 | 244 |  |
| math_BracketMinimum_Test.cxx | 13 | 317 |  |
| math_BrentMinimum_Test.cxx | 16 | 320 |  |
| math_ComputeKronrodPointsAndWeights_Test.cxx | 1 | 36 |  |
| math_Crout_Test.cxx | 11 | 340 |  |
| math_DirectPolynomialRoots_Test.cxx | 19 | 466 |  |
| math_DoubleTab_Test.cxx | 11 | 215 |  |
| math_EigenValuesSearcher_Test.cxx | 30 | 1228 |  |
| math_FRPR_Test.cxx | 14 | 483 |  |
| math_FunctionAllRoots_Test.cxx | 16 | 417 |  |
| math_FunctionRoot_Test.cxx | 12 | 396 |  |
| math_FunctionRoots_Test.cxx | 18 | 719 |  |
| math_FunctionSetRoot_Test.cxx | 20 | 755 |  |
| math_Gauss_Test.cxx | 12 | 414 |  |
| math_GaussLeastSquare_Test.cxx | 14 | 444 |  |
| math_GlobOptMin_Test.cxx | 17 | 708 |  |
| math_Householder_Test.cxx | 10 | 330 |  |
| math_Integration_Test.cxx | 16 | 440 |  |
| math_Jacobi_Test.cxx | 11 | 367 |  |
| math_Matrix_Test.cxx | 11 | 649 |  |
| math_NewtonFunctionRoot_Test.cxx | 16 | 414 |  |
| math_NewtonFunctionSetRoot_Test.cxx | 14 | 513 |  |
| math_NewtonMinimum_Test.cxx | 15 | 528 |  |
| math_Powell_Test.cxx | 11 | 405 |  |
| math_PSO_Test.cxx | 18 | 702 |  |
| math_SVD_Test.cxx | 14 | 493 |  |
| math_TrigonometricFunctionRoots_Test.cxx | 16 | 298 |  |
| math_Uzawa_Test.cxx | 14 | 411 |  |
| math_Vector_Test.cxx | 31 | 905 |  |
| MathInteg_Comparison_Test.cxx | 21 | 628 |  |
| MathInteg_New_Test.cxx | 24 | 507 |  |
| MathInteg_Test.cxx | 60 | 1171 |  |
| MathLin_Comparison_Test.cxx | 12 | 517 |  |
| MathLin_EigenSearch_Test.cxx | 7 | 353 |  |
| MathLin_Test.cxx | 59 | 1820 |  |
| MathOpt_1D_Comparison_Test.cxx | 13 | 444 |  |
| MathOpt_1D_Test.cxx | 27 | 451 |  |
| MathOpt_FRPR_Test.cxx | 12 | 569 |  |
| MathOpt_GlobOpt_Test.cxx | 24 | 756 |  |
| MathOpt_NDim_Comparison_Test.cxx | 12 | 816 |  |
| MathOpt_NDim_Test.cxx | 25 | 931 |  |
| MathOpt_Newton_Test.cxx | 21 | 978 |  |
| MathOpt_PSO_Test.cxx | 31 | 1005 |  |
| MathPoly_Comparison_Test.cxx | 18 | 412 |  |
| MathPoly_Laguerre_Test.cxx | 21 | 478 |  |
| MathPoly_Test.cxx | 47 | 608 |  |
| MathRoot_Comparison_Test.cxx | 15 | 611 |  |
| MathRoot_Multiple_Test.cxx | 27 | 606 |  |
| MathRoot_Test.cxx | 51 | 987 |  |
| MathRoot_Trig_Test.cxx | 50 | 715 |  |
| MathSys_Comparison_Test.cxx | 24 | 1184 |  |
| MathSys_LinearAlgebra_Test.cxx | 2 | 37 | not ported (internal step of OCCT's new system solvers) |
| MathSys_LM_Test.cxx | 30 | 1091 |  |
| MathSys_Newton2D_Test.cxx | 12 | 474 |  |
| MathSys_Newton3D_Test.cxx | 10 | 393 |  |
| MathSys_Newton4D_Test.cxx | 8 | 340 |  |
| MathSys_Newton_Test.cxx | 4 | 256 | not ported (statuses, iteration budgets and backtracking of OCCT's new Newton solver) |
| MathUtils_Bracket_Test.cxx | 17 | 392 |  |
| MathUtils_Domain_Test.cxx | 1 | 31 | not ported (value types of OCCT's new solver framework) |
| MathUtils_Functor_Test.cxx | 49 | 756 |  |
| PLib_HermitJacobi_Test.cxx | 9 | 294 |  |
| PLib_JacobiPolynomial_Test.cxx | 12 | 395 |  |
| PLib_Test.cxx | 21 | 614 |  |
| Poly_ArrayOfNodes_Test.cxx | 2 | 61 |  |

## TKG2d (34 files)

| file | tests | lines | status |
|---|---|---|---|
| Adaptor2d_Line2d_Test.cxx | 23 | 227 | merged into geom2d_line (adaptor layer not ported) |
| Adaptor2d_OffsetCurve_Test.cxx | 20 | 211 | merged into geom2d_offset_curve |
| Geom2d_AxisPlacement_Test.cxx | 14 | 185 | not ported (handle wrapper of gp_Ax2d) |
| Geom2d_BezierCurve_Test.cxx | 36 | 523 | done (copy/WeightsArray tests not ported) |
| Geom2d_BSplineCurve_Test.cxx | 34 | 664 | done (copy/WeightsArray tests not ported; flat- vs compressed-knot evaluation as in 3D) |
| Geom2d_CartesianPoint_Test.cxx | 13 | 136 | not ported (handle wrapper of gp_Pnt2d) |
| Geom2d_Circle_Test.cxx | 18 | 177 | done (in geom2d_conics) |
| Geom2d_CurveEval_Test.cxx | 7 | 184 | done |
| Geom2d_Direction_Test.cxx | 15 | 159 | not ported (handle wrapper of gp_Dir2d) |
| Geom2d_Ellipse_Test.cxx | 17 | 173 | done (in geom2d_conics) |
| Geom2d_Hyperbola_Test.cxx | 14 | 152 | done (in geom2d_conics) |
| Geom2d_Line_Test.cxx | 20 | 188 | done |
| Geom2d_OffsetCurve_Test.cxx | 9 | 237 | done (adaptor comparisons dropped) |
| Geom2d_Parabola_Test.cxx | 13 | 141 | done (in geom2d_conics) |
| Geom2d_Transformation_Test.cxx | 19 | 284 | done (Form() checks not ported) |
| Geom2d_TrimmedCurve_Test.cxx | 18 | 211 | done |
| Geom2d_VectorWithMagnitude_Test.cxx | 24 | 222 | not ported (handle wrapper of gp_Vec2d) |
| Geom2dAdaptor_Curve_Test.cxx | 14 | 239 | merged into geom2d_trimmed_curve (trim validation) |
| Geom2dAdaptor_Test.cxx | 2 | 77 | done (in geom2d_adaptor, as GeomAdaptor_Test) |
| Geom2dAPI_InterCurveCurve_Test.cxx | 3 | 119 | done (2 not ported; transitions and segments of the 4dbfdcc tests not compared: kentron reports points) |
| Geom2dEval_AHTBezierCurve_Test.cxx | 29 | 439 | not ported (non-core curve family) |
| Geom2dEval_ArchimedeanSpiralCurve_Test.cxx | 13 | 187 | not ported (non-core curve family) |
| Geom2dEval_CircleInvoluteCurve_Test.cxx | 14 | 193 | not ported (non-core curve family) |
| Geom2dEval_LogarithmicSpiralCurve_Test.cxx | 13 | 207 | not ported (non-core curve family) |
| Geom2dEval_SineWaveCurve_Test.cxx | 12 | 175 | not ported (non-core curve family) |
| Geom2dEval_TBezierCurve_Test.cxx | 27 | 478 | not ported (non-core curve family) |
| Geom2dGcc_Circ2d2TanOn_Test.cxx | 1 | 75 | done (in geom2d_gcc) |
| Geom2dGcc_Circ2d2TanRad_Test.cxx | 1 | 81 | done (in geom2d_gcc) |
| Geom2dGridEval_BezierCurve_Test.cxx | 6 | 190 | not ported (batch-evaluation internals) |
| Geom2dGridEval_Curve_Test.cxx | 29 | 680 | not ported (batch-evaluation internals) |
| Geom2dGridEval_Ellipse_Test.cxx | 5 | 157 | not ported (batch-evaluation internals) |
| Geom2dGridEval_Hyperbola_Test.cxx | 5 | 142 | not ported (batch-evaluation internals) |
| Geom2dGridEval_Parabola_Test.cxx | 6 | 160 | not ported (batch-evaluation internals) |
| Geom2dHash_CurveHasher_Test.cxx | 39 | 654 | not ported (hashing internals) |

## TKG3d (51 files)

| file | tests | lines | status |
|---|---|---|---|
| Adaptor3d_TopolTool_Test.cxx | 1 | 187 | not ported (counts evaluations of OCCT's topological sampling tool through a user-defined adaptor) |
| Geom_BezierCurve_Test.cxx | 40 | 610 | done (copy/WeightsArray not ported; equal-weight rationality: see Deviations) |
| Geom_BezierSurface_Test.cxx | 45 | 729 | done (copy/WeightsArray not ported) |
| Geom_BSplineCurve_Test.cxx | 45 | 895 | done (copy/WeightsArray not ported; OCCT's flat- vs compressed-knot evaluation compared with a Cox–de Boor evaluation in the test) |
| Geom_BSplineSurface_Test.cxx | 51 | 1164 | done (copy/WeightsArray not ported; GeomGridEval parts dropped; periodic seam trim an expected failure) |
| Geom_Circle_Test.cxx | 8 | 135 | done (in geom_elementary) |
| Geom_CurveEval_Test.cxx | 11 | 257 | done |
| Geom_Line_Test.cxx | 10 | 119 | done (in geom_elementary) |
| Geom_OffsetCurve_Test.cxx | 7 | 195 | not ported (copy tests only) |
| Geom_OffsetSurface_Test.cxx | 34 | 1292 | done (copy tests not ported; three-way merged) |
| Geom_Plane_Test.cxx | 8 | 111 | done (in geom_elementary) |
| Geom_RectangularTrimmedSurface_Test.cxx | 2 | 84 | done (storage-flag check not ported) |
| Geom_SurfaceEval_Test.cxx | 9 | 280 | done |
| Geom_TrimmedCurve_Test.cxx | 3 | 99 | done (see Deviations) |
| GeomAdaptor_Curve_Test.cxx | 17 | 288 | merged into geom_elementary (trim validation) |
| GeomAdaptor_Surface_Test.cxx | 1 | 102 | done (in geom_adaptor_surface; adaptor reload/copy becomes evaluation of surfaces and clones) |
| GeomAdaptor_Test.cxx | 2 | 77 | done (in geom_adaptor; `MakeCurve` becomes `TrimmedCurve`; see Deviations) |
| GeomAdaptor_TransformedCurve_Test.cxx | 19 | 467 | not ported (adaptor internals) |
| GeomAdaptor_TransformedSurface_Test.cxx | 13 | 322 | not ported (adaptor caching internals) |
| GeomAPI_ExtremaCurveCurve_Test.cxx | 47 | 933 | done (sorted-by-distance; see header) |
| GeomAPI_Interpolate_Test.cxx | 1 | 72 | done |
| GeomEval_AHTBezierCurve_Test.cxx | 18 | 344 | not ported (non-core family) |
| GeomEval_AHTBezierSurface_Test.cxx | 14 | 314 | not ported (non-core family) |
| GeomEval_CircularHelicoidSurface_Test.cxx | 14 | 210 | not ported (non-core family) |
| GeomEval_CircularHelixCurve_Test.cxx | 14 | 235 | not ported (non-core family) |
| GeomEval_EllipsoidSurface_Test.cxx | 20 | 459 | not ported (non-core family) |
| GeomEval_HyperboloidSurface_Test.cxx | 19 | 346 | not ported (non-core family) |
| GeomEval_HypParaboloidSurface_Test.cxx | 19 | 357 | not ported (non-core family) |
| GeomEval_ParaboloidSurface_Test.cxx | 16 | 285 | not ported (non-core family) |
| GeomEval_SineWaveCurve_Test.cxx | 11 | 169 | not ported (non-core family) |
| GeomEval_TBezierCurve_Test.cxx | 18 | 336 | not ported (non-core family) |
| GeomEval_TBezierSurface_Test.cxx | 17 | 388 | not ported (non-core family) |
| GeomGridEval_BezierCurve_Test.cxx | 10 | 295 | not ported (batch evaluation) |
| GeomGridEval_BezierSurface_Test.cxx | 16 | 570 | not ported (batch evaluation) |
| GeomGridEval_BSplineSurface_Test.cxx | 22 | 778 | not ported (batch evaluation) |
| GeomGridEval_Cone_Test.cxx | 5 | 186 | not ported (batch evaluation) |
| GeomGridEval_Curve_Test.cxx | 48 | 1387 | not ported (batch evaluation) |
| GeomGridEval_Cylinder_Test.cxx | 5 | 186 | not ported (batch evaluation) |
| GeomGridEval_Ellipse_Test.cxx | 4 | 141 | not ported (batch evaluation) |
| GeomGridEval_Hyperbola_Test.cxx | 4 | 124 | not ported (batch evaluation) |
| GeomGridEval_OffsetSurface_Test.cxx | 14 | 447 | not ported (batch evaluation) |
| GeomGridEval_Parabola_Test.cxx | 4 | 130 | not ported (batch evaluation) |
| GeomGridEval_Sphere_Test.cxx | 5 | 186 | not ported (batch evaluation) |
| GeomGridEval_Surface_Test.cxx | 29 | 1000 | not ported (batch evaluation) |
| GeomGridEval_SurfaceOfExtrusion_Test.cxx | 8 | 319 | not ported (batch evaluation) |
| GeomGridEval_SurfaceOfRevolution_Test.cxx | 7 | 258 | not ported (batch evaluation) |
| GeomGridEval_Torus_Test.cxx | 5 | 186 | not ported (batch evaluation) |
| GeomHash_CurveHasher_Test.cxx | 40 | 692 | not ported (hashing internals) |
| GeomHash_GeometryAppender_Test.cxx | 6 | 286 | not ported (hashing internals) |
| GeomHash_MeshHasher_Test.cxx | 13 | 323 | not ported (hashing internals) |
| GeomHash_SurfaceHasher_Test.cxx | 43 | 754 | not ported (hashing internals) |

## TKGeomBase (81 files)

| file | tests | lines | status |
|---|---|---|---|
| AdvApp2Var_Context_Test.cxx | 1 | 66 | not ported |
| AdvApp2Var_Framework_Test.cxx | 3 | 127 | not ported |
| AdvApp2Var_Iso_Test.cxx | 1 | 38 | not ported |
| AdvApp2Var_MathBase_Test.cxx | 6 | 247 | not ported (AdvApp2Var internals: Hermite conversion, Jacobi maxima tables, memory fill) |
| AdvApp2Var_Network_Test.cxx | 2 | 114 | not ported |
| AdvApp2Var_Node_Test.cxx | 1 | 33 | not ported |
| AppCont_ContMatrices_Test.cxx | 9 | 279 | not ported |
| AppCont_LeastSquare_Test.cxx | 1 | 141 | done (in convert; through `convert::approximate_curve` of the translated cubic, 3D half; AppCont's constrained continuous least squares is internal) |
| AppDef_LeastSquare_Test.cxx | 5 | 128 | not ported (AppDef least-squares internals with end constraints) |
| Approx_FitAndDivide_Test.cxx | 1 | 110 | not ported (approximates a user-defined AppCont function in Bézier segments) |
| BndLib_Test.cxx | 63 | 1482 | done (in bndlib; duplicate adaptor cases merged) |
| Extrema_ExtCS_Test.cxx | 3 | 98 | done (in extrema_ext_cs; exception and not-done checks not ported) |
| Extrema_ExtPC_Test.cxx | 1 | 61 | done (in extrema_ext_pc) |
| Extrema_ExtSS_Test.cxx | 3 | 94 | not ported (no surface/surface extrema in kentron) |
| Extrema_GenLocateExtPS_Test.cxx | 1 | 68 | done (in extrema_gen_locate_ext_ps) |
| Extrema_GlobOptFuncCC_Test.cxx | 2 | 94 | not ported (internal objective functions of the global curve/curve search) |
| ExtremaPC2d_BezierCurve_Test.cxx | 8 | 153 | done (in extrema_pc2d_curves) |
| ExtremaPC2d_BSplineCurve_Test.cxx | 7 | 144 | done (in extrema_pc2d_curves) |
| ExtremaPC2d_Circle_Test.cxx | 12 | 163 | done (in extrema_pc2d_conics) |
| ExtremaPC2d_Curve_Test.cxx | 10 | 231 | partial (in extrema_pc2d_general; see Not ported) |
| ExtremaPC2d_DistanceFunction_Test.cxx | 4 | 104 | not ported |
| ExtremaPC2d_Ellipse_Test.cxx | 9 | 134 | done (in extrema_pc2d_conics) |
| ExtremaPC2d_GridEvaluator_Test.cxx | 7 | 146 | not ported |
| ExtremaPC2d_Hyperbola_Test.cxx | 9 | 146 | done (in extrema_pc2d_curves) |
| ExtremaPC2d_Line_Test.cxx | 8 | 113 | done (in extrema_pc2d_conics) |
| ExtremaPC2d_OffsetCurve_Test.cxx | 7 | 140 | done (in extrema_pc2d_general; cache test not ported) |
| ExtremaPC2d_OtherCurve_Test.cxx | 5 | 131 | not ported |
| ExtremaPC2d_Parabola_Test.cxx | 10 | 141 | done (in extrema_pc2d_curves) |
| ExtremaPC2d_Test.cxx | 6 | 154 | partial (in extrema_pc2d_general; internal helpers not ported) |
| ExtremaPC_BezierCurve_Test.cxx | 31 | 772 | done (in extrema_pc_bezier) |
| ExtremaPC_BSplineCurve_Test.cxx | 27 | 793 | done (in extrema_pc_bspline; grid-utility test not ported) |
| ExtremaPC_Circle_Test.cxx | 26 | 542 | done (in extrema_pc_circle) |
| ExtremaPC_Comparison_Test.cxx | 17 | 640 | done (in extrema_pc_comparison; reference is extrema::point_curve) |
| ExtremaPC_Curve_Test.cxx | 49 | 1273 | done (in extrema_pc_curve; see Not ported; a 1e-12 domain is an expected failure) |
| ExtremaPC_Ellipse_Test.cxx | 30 | 615 | done (in extrema_pc_ellipse) |
| ExtremaPC_ExtendedGeometry_Test.cxx | 40 | 1025 | done (in extrema_pc_extended; reference is extrema::point_curve) |
| ExtremaPC_Hyperbola_Test.cxx | 24 | 490 | done (in extrema_pc_hyperbola) |
| ExtremaPC_Line_Test.cxx | 31 | 555 | done (in extrema_pc_line) |
| ExtremaPC_OffsetCurve_Test.cxx | 13 | 388 | done (in extrema_pc_offset; scaled-adaptor test not ported) |
| ExtremaPC_Parabola_Test.cxx | 24 | 488 | done (in extrema_pc_parabola) |
| ExtremaPC_SearchMode_Test.cxx | 30 | 1014 | done (in extrema_pc_search_mode; reference is extrema::point_curve) |
| FEmTool_LinearCriteria_Test.cxx | 2 | 47 | not ported (FEmTool approximation-engine internals) |
| GC_MakeArcOfCircle_Test.cxx | 3 | 53 | done (in construct) |
| GC_MakeCircle2d_Test.cxx | 3 | 53 | done (in construct) |
| GC_MakeConicalSurface_Test.cxx | 2 | 40 | done (in construct) |
| GC_MakeParabola2d_Test.cxx | 3 | 88 | done (in construct) |
| GC_MakePlane_Test.cxx | 3 | 53 | done (in construct) |
| GC_MakeSegment2d_Test.cxx | 6 | 82 | done (in construct) |
| gce_MakeCirc2d_Test.cxx | 3 | 60 | done (in construct) |
| gce_MakeCone_Test.cxx | 9 | 169 | done (in construct) |
| gce_MakeCylinder_Test.cxx | 3 | 69 | done (in construct) |
| gce_MakeElips_Test.cxx | 3 | 58 | done (in construct) |
| gce_MakeHypr_Test.cxx | 24 | 279 | done (in construct) |
| GCPnts_AbscissaPoint_Test.cxx | 8 | 151 | done (in gcpnts; transformed-adaptor and `GCPnts_UniformAbscissa` parts not ported) |
| GCPnts_QuasiUniformDeflection_Test.cxx | 1 | 98 | done (in gcpnts) |
| GCPnts_TangentialDeflection_Test.cxx | 1 | 85 | done (in gcpnts; checked on `sample::quasi_uniform_deflection`, kentron's deflection sampler; 2D half not ported) |
| Geom2dConvert_CompCurveToBSplineCurve_Test.cxx | 1 | 58 | done (in convert) |
| GeomBndLib_Curve2d_Test.cxx | 21 | 542 | partial (in bndlib; comparisons with BndLib not ported) |
| GeomBndLib_Curve_Test.cxx | 25 | 621 | partial (in bndlib; comparisons with BndLib not ported) |
| GeomBndLib_OffsetCurve2d_Test.cxx | 10 | 281 | not ported (comparisons with BndLib only) |
| GeomBndLib_OffsetCurve_Test.cxx | 14 | 355 | partial (in bndlib; comparisons with BndLib not ported) |
| GeomBndLib_OffsetSurface_Test.cxx | 15 | 375 | partial (in bndlib; comparisons with BndLib not ported) |
| GeomBndLib_Surface_Test.cxx | 24 | 599 | partial (in bndlib; comparisons with BndLib not ported) |
| GeomBndLib_SurfaceOfExtrusion_Test.cxx | 11 | 352 | partial (in bndlib; comparisons with BndLib not ported) |
| GeomBndLib_SurfaceOfRevolution_Test.cxx | 15 | 444 | partial (in bndlib; comparisons with BndLib not ported) |
| GeomConvert_CompCurveToBSplineCurve_Test.cxx | 8 | 378 | done (in convert) |
| GeomConvert_Test.cxx | 3 | 78 | done (in convert) |
| GeomLib_CheckCurveOnSurface_Test.cxx | 31 | 1852 | done (2 not ported: a failing user-defined adaptor, checker reuse; distance-limit and parallel runs dropped; 14 rounding-level expected failures) |
| GeomLib_Test.cxx | 15 | 436 | partial (see Not ported) |
| GeomLProp_CLProps2d_Test.cxx | 18 | 230 | done (in lprop) |
| GeomLProp_CurAndInf2d_Test.cxx | 18 | 465 | done (in lprop; OCCT's per-span `GeomLProp_NumericCurInf2d` search runs on the curve trimmed to the span) |
| GeomProjLib_Test.cxx | 8 | 367 | done (in project; hinted polar projections checked without the hint; offset-projection derivatives not compared, see Deviations; 1 expected failure) |
| GeomTools_Test.cxx | 1 | 47 | done (in geom_tools; read half only: no standalone geometry writer) |
| GProp_PEquation_Test.cxx | 4 | 85 | done (in gprop) |
| GProp_PGProps_Test.cxx | 7 | 109 | done (in gprop) |
| Hermit_Test.cxx | 11 | 252 | not ported |
| IntAna_IntQuadQuad_Test.cxx | 10 | 323 | done (in intana) |
| LProp_CurAndInf_Test.cxx | 10 | 130 | not ported |
| ProjLib_CompProjectedCurve_Test.cxx | 3 | 195 | done (in project; knot-line crossings checked as pcurve knots; 2 expected failures) |
| ProjLib_ComputeApproxOnPolarSurface_Test.cxx | 1 | 82 | done (in project) |
| ProjLib_Cone_Test.cxx | 3 | 61 | done (in project) |

## TKBRep (61 files at 3d097a03; 50 `BRepGraph*` files removed at 4dbfdcc)

| file | tests | lines | status |
|---|---|---|---|
| BRepAdaptor_CompCurve_Test.cxx | 4 | 252 | done |
| BRepGraph_Assembly_Test.cxx | 45 | 1420 | done (22 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_BatchOps_Test.cxx | 17 | 580 | done; OCCT source removed at 4dbfdcc |
| BRepGraph_Build_Test.cxx | 59 | 1327 | done (11 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_CacheMesh_Test.cxx | 22 | 618 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_CacheRegistry_Test.cxx | 14 | 472 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_ChildExplorer_Test.cxx | 37 | 1110 | done (3 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Compact_Test.cxx | 26 | 1287 | done (6 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Convenience_Test.cxx | 17 | 294 | done (4 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Copy_Test.cxx | 23 | 1067 | done (7 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Deduplicate_Test.cxx | 82 | 2729 | done (15 not ported, repetitive cases merged); OCCT source removed at 4dbfdcc |
| BRepGraph_DeferredInvalidation_Test.cxx | 16 | 413 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_DefsIterator_Test.cxx | 11 | 267 | done (2 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_EdgeCases_Test.cxx | 12 | 283 | done (8 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_EventBus_Test.cxx | 26 | 764 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_Fuzz_Test.cxx | 2 | 224 | not ported (no tests); OCCT source removed at 4dbfdcc |
| BRepGraph_Geometry_Test.cxx | 44 | 1335 | done (2 not ported); OCCT source removed at 4dbfdcc |
| BRepGraphInc_PopulateRegression_Test.cxx | 9 | 501 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraphInc_Test.cxx | 80 | 2790 | partial (11 cases; import/reconstruct/relations-index tests not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_ItemId_Test.cxx | 4 | 64 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_Iterator_Test.cxx | 14 | 188 | done (1 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_LayerHistory_Test.cxx | 39 | 1106 | done (6 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_LayerIterator_Test.cxx | 4 | 121 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_LayerTopoSupplement_Test.cxx | 22 | 1010 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_Lock_Test.cxx | 19 | 547 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_MutationGen_Test.cxx | 14 | 398 | done (3 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_MutGuard_Test.cxx | 11 | 251 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_NodeId_Test.cxx | 15 | 221 | done (5 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_ParentExplorer_Test.cxx | 23 | 846 | done (5 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_PermissionUpdate_Test.cxx | 15 | 538 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_Polygon_Test.cxx | 7 | 397 | done (4 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Reconstruct_Test.cxx | 24 | 649 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_RefId_Test.cxx | 19 | 569 | done (ids + use stable ids; generation/stamp parts not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_RefsIterator_Test.cxx | 8 | 229 | done (2 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_RelatedIterator_Test.cxx | 15 | 357 | done (1 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_RepId_Test.cxx | 10 | 106 | done (5 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_ReplaceVertex_Test.cxx | 6 | 212 | done; OCCT source removed at 4dbfdcc |
| BRepGraph_ReverseIterator_Test.cxx | 20 | 449 | done (1 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Reverse_Test.cxx | 16 | 466 | done (5 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_ScenarioMatrix_Test.cxx | 18 | 1399 | partial (7 cases; TopoDS reconstruct/re-import scenarios not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_SeamRedesign_Test.cxx | 9 | 426 | done (2 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_ShapesViewImport_Test.cxx | 44 | 1132 | done (programmatic construction; 11 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Sharing_Test.cxx | 17 | 396 | done; OCCT source removed at 4dbfdcc |
| BRepGraph_SparseModel_Test.cxx | 28 | 754 | done (empty-container cases merged); OCCT source removed at 4dbfdcc |
| BRepGraph_Test.cxx | 95 | 2116 | done (duplicates of other modules merged; ~40 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Tool_Test.cxx | 16 | 242 | done (3 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Transform_Test.cxx | 19 | 913 | done (3 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_TypedIdDispatch_Test.cxx | 2 | 49 | not ported; OCCT source removed at 4dbfdcc |
| BRepGraph_Validate_Test.cxx | 23 | 1180 | done (5 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_VersionStamp_Test.cxx | 22 | 302 | done (8 not ported); OCCT source removed at 4dbfdcc |
| BRepGraph_Views_Test.cxx | 81 | 1513 | partial (15 cases; view-parity, cache, UID-table, mutation-guard and TopoDS tests not ported); OCCT source removed at 4dbfdcc |
| BRepTools_GTrsfModification_Test.cxx | 13 | 491 | done (2 not ported) |
| BRepTools_ReShape_Test.cxx | 16 | 406 | done |
| BRepTools_Test.cxx | 14 | 789 | done (binary format parts dropped; null-surface face not ported; mesh-normals round trip an expected failure) |
| BRepTools_TrsfModification_Test.cxx | 4 | 177 | done (1 not ported) |
| BRep_Tool_Test.cxx | 16 | 381 | done (polygons on a closed surface without a face not ported) |
| TopExp_Test.cxx | 9 | 203 | done |
| TopoDS_Builder_Test.cxx | 19 | 547 | done (3 not ported) |
| TopoDS_Edge_Test.cxx | 1 | 37 | not ported |
| TopoDS_Iterator_Test.cxx | 17 | 471 | done (2 not ported) |
| TopoDS_TShape_Test.cxx | 8 | 313 | done (3 not ported) |

## TKTopAlgo (21 files)

| file | tests | lines | status |
|---|---|---|---|
| Bisector_BisecAna_Test.cxx | 2 | 112 | not ported (no bisector in kentron) |
| Bisector_BisecCC_Test.cxx | 21 | 990 | not ported (no bisector or medial axis in kentron) |
| BRepBndLib_Test.cxx | 6 | 233 |  |
| BRepBuilderAPI_Copy_Test.cxx | 6 | 167 |  |
| BRepBuilderAPI_MakeEdge_Test.cxx | 6 | 132 |  |
| BRepBuilderAPI_MakeFace_Test.cxx | 4 | 116 |  |
| BRepBuilderAPI_MakeShell_Test.cxx | 1 | 50 |  |
| BRepBuilderAPI_MakeWire_Test.cxx | 1 | 72 |  |
| BRepBuilderAPI_Transform_Test.cxx | 5 | 135 |  |
| BRepCheck_Face_Test.cxx | 4 | 199 |  |
| BRepCheck_Test.cxx | 8 | 490 | done (in gtest_tktopalgo; parallel checker not ported; 2 rounding-level expected failures) |
| BRepClass3d_SolidClassifier_Test.cxx | 5 | 83 |  |
| BRepClass_FaceExplorer_Test.cxx | 9 | 432 |  |
| BRepExtrema_DistShapeShape_Test.cxx | 3 | 94 |  |
| BRepExtrema_ShapeProximity_Test.cxx | 20 | 568 |  |
| BRepGProp_Test.cxx | 22 | 685 |  |
| BRepLib_CheckCurveOnSurface_Test.cxx | 1 | 96 | done (checker reuse, parallel mode and NaN error status not ported) |
| BRepLib_MakeWire_Test.cxx | 1 | 25 |  |
| BRepOffsetAPI_ThruSections_Test.cxx | 3 | 393 |  |
| BRepTopAdaptor_FClass2d_Test.cxx | 5 | 202 |  |
| MAT2d_Circuit_Test.cxx | 5 | 222 | not ported (no medial axis in kentron) |

## TKPrim (8 files)

| file | tests | lines | status |
|---|---|---|---|
| BRepPrimAPI_MakeBox_Test.cxx | 6 | 124 | done |
| BRepPrimAPI_MakeCone_Test.cxx | 6 | 113 | done |
| BRepPrimAPI_MakeCylinder_Test.cxx | 5 | 99 | done |
| BRepPrimAPI_MakePrism_Test.cxx | 3 | 95 | done (2 regularity tests not ported: kentron records no edge regularity) |
| BRepPrimAPI_MakeRevol_Test.cxx | 3 | 120 | done |
| BRepPrimAPI_MakeSphere_Test.cxx | 5 | 102 | done |
| BRepPrimAPI_MakeTorus_Test.cxx | 15 | 386 | done |
| BRepPrimAPI_MakeWedge_Test.cxx | 5 | 94 | done |

## TKBO (15 files)

| file | tests | lines | status |
|---|---|---|---|
| BOPAlgo_BOP_Test.cxx | 23 | 553 |  |
| BOPAlgo_CellsBuilder_Test.cxx | 2 | 185 |  |
| BOPAlgo_CheckerSI_Test.cxx | 9 | 326 | not ported (each counts one face intersecting itself; `validity::self_interferences` checks pairs of distinct sub-shapes) |
| BOPAlgo_MakePeriodic_Test.cxx | 9 | 998 |  |
| BOPAlgo_OpenSolid_Test.cxx | 9 | 473 |  |
| BOPAlgo_PaveFiller_Test.cxx | 9 | 600 |  |
| BRepAlgoAPI_BuilderAlgo_Test.cxx | 10 | 90 |  |
| BRepAlgoAPI_Common_Test.cxx | 2 | 58 | done |
| BRepAlgoAPI_Cut_Test.cxx | 84 | 1910 | done |
| BRepAlgoAPI_Cut_Test_1.cxx | 29 | 1409 |  |
| BRepAlgoAPI_Fuse_Test.cxx | 100 | 2051 | done |
| BRepAlgoAPI_Simplify_Test.cxx | 2 | 135 |  |
| BRepAlgoAPI_Splitter_Test.cxx | 10 | 354 |  |
| BRepTools_History_Test.cxx | 6 | 359 |  |
| IntTools_FaceFace_Test.cxx | 10 | 536 |  |

## TKBool (14 files)

| file | tests | lines | status |
|---|---|---|---|
| BRepAlgo_AsDes_Test.cxx | 1 | 39 | not ported (ascendant/descendant bookkeeping) |
| BRepAlgo_Image_Test.cxx | 2 | 57 | not ported (image map bookkeeping) |
| BRepAlgoAPI_Cut_Test.cxx | 4 | 222 |  |
| BRepAlgoAPI_Fuse_Test.cxx | 6 | 204 |  |
| BRepAlgoAPI_Section_Test.cxx | 4 | 168 |  |
| BRepFill_PipeShell_Test.cxx | 2 | 85 |  |
| BRepFill_TrimEdgeTool_Test.cxx | 2 | 126 | not ported (offset-tool internals) |
| TopOpeBRepBuild_Builder1_Test.cxx | 1 | 42 | not ported (TopOpeBRep builder internals) |
| TopOpeBRepBuild_Builder_Test.cxx | 4 | 157 | not ported (TopOpeBRep builder internals) |
| TopOpeBRepDS_BuildTool_Test.cxx | 1 | 43 |  |
| TopOpeBRepDS_DataStructure_Test.cxx | 2 | 39 | not ported (data-structure internals) |
| TopOpeBRepDS_TKI_Test.cxx | 1 | 28 | not ported (data-structure internals) |
| TopOpeBRepTool_ShapeClassifier_Test.cxx | 2 | 40 | not ported (TopOpeBRep classifier internals) |
| TopOpeBRepTool_Test.cxx | 5 | 128 | not ported (TopOpeBRep tool internals) |

## TKGeomAlgo (52 files)

| file | tests | lines | status |
|---|---|---|---|
| ApproxInt_ImpPrmSvSurfaces_Test.cxx | 2 | 72 | not ported (approximation cache and solver-mode internals) |
| GccAna_Circ2d3Tan_Test.cxx | 18 | 343 |  |
| Geom2dAPI_ExtremaCurveCurve_Test.cxx | 1 | 49 |  |
| Geom2dAPI_InterCurveCurve_Test.cxx | 8 | 336 | done (2 not ported; transitions and segments of the 4dbfdcc tests not compared: kentron reports points) |
| Geom2dAPI_Interpolate_Test.cxx | 1 | 80 |  |
| Geom2dAPI_PointsToBSpline_Test.cxx | 2 | 56 |  |
| Geom2dConvert_BSplineCurveToBezierCurve_Test.cxx | 1 | 57 |  |
| Geom2dGcc_Circ2d2TanRad_Test.cxx | 7 | 264 | done (in geom2d_gcc) |
| Geom2dGcc_Circ2d3Tan_Test.cxx | 12 | 480 |  |
| Geom2dGcc_Lin2d2Tan_Test.cxx | 2 | 82 |  |
| Geom2dHatch_Elements_Test.cxx | 3 | 84 |  |
| Geom2dHatch_Intersector_Test.cxx | 3 | 106 |  |
| Geom2dInt_GInter_Test.cxx | 7 | 351 | done (in geom2d_int_ginter; 2 IntCurve_IConicTool tests, sampling counts and the explicit-domain part not ported; see Deviations) |
| GeomAPI_ExtremaCurveSurface_Test.cxx | 6 | 172 |  |
| GeomAPI_ExtremaSurfaceSurface_Test.cxx | 2 | 48 |  |
| GeomAPI_IntCS_Test.cxx | 5 | 148 |  |
| GeomAPI_IntSS_Test.cxx | 6 | 3752 |  |
| GeomAPI_PointsToBSpline_Test.cxx | 1 | 40 |  |
| GeomAPI_PointsToBSplineSurface_Test.cxx | 2 | 56 |  |
| GeomAPI_ProjectPointOnSurf_Test.cxx | 2 | 103 |  |
| GeomAPI_Test.cxx | 1 | 41 | done (in geom_api: `Curve2::to_3d`, and back with `project::analytic_pcurve`) |
| GeomFill_BSplineCurves_Test.cxx | 5 | 271 |  |
| GeomFill_CoonsAlgPatch_Test.cxx | 3 | 157 | done (in geom_fill_coons_alg_patch, via `fill::coons_surface`) |
| GeomFill_CorrectedFrenet_Test.cxx | 4 | 170 |  |
| GeomFill_Gordon_Test.cxx | 64 | 2547 |  |
| GeomFill_GuideTrihedronAC_Test.cxx | 4 | 148 |  |
| GeomFill_NSections_Test.cxx | 1 | 59 |  |
| GeomFill_Profiler_Test.cxx | 5 | 259 | not ported (section-compatibility helper inside lofting: weight normalization, section ordering) |
| GeomFill_SectionGenerator_Test.cxx | 2 | 59 | not ported (section-generator parameter arrays) |
| GeomInt_IntSS_Test.cxx | 1 | 103 | done (in geom_int_int_ss: faces on the surfaces' domains, `boolean::section`; the far case an expected failure) |
| GeomInt_LineTool_Test.cxx | 1 | 98 | not ported (decomposition of intersection lines inside the intersector) |
| GeomPlate_BuildPlateSurface_Test.cxx | 8 | 287 |  |
| IntCurveSurface_IntersectionPoint_Test.cxx | 3 | 58 |  |
| IntCurveSurface_InterUtils_Test.cxx | 10 | 467 |  |
| IntCurveSurface_ThePolygonOfHInter_Test.cxx | 2 | 61 |  |
| IntCurveSurface_ThePolyhedronOfHInter_Test.cxx | 6 | 136 |  |
| Intf_InterferencePolygon2d_Test.cxx | 6 | 199 | not ported (polygon interference internals of 2D intersection) |
| Intf_Tool_Test.cxx | 5 | 134 |  |
| IntImpParGen_Test.cxx | 5 | 163 | not ported (intersection-transition classification; kentron reports no transitions) |
| IntPatch_Polyhedron_Test.cxx | 5 | 111 |  |
| IntPatch_PolyhedronBVH_Test.cxx | 8 | 239 |  |
| IntPatch_SurfFunction_Test.cxx | 4 | 111 | not ported (marching-solver function internals) |
| IntPatch_Walking_Test.cxx | 35 | 1887 | partial (2 quadric/quadric accuracy tests through `intersect::ruled_quadric`, one an expected failure; the rest drive OCCT's marching solver, its caches and line tools) |
| IntPolyh_Intersection_Test.cxx | 3 | 124 |  |
| IntPolyh_Point_Test.cxx | 10 | 116 |  |
| IntSurf_LineOn2S_Test.cxx | 3 | 76 |  |
| IntSurf_Quadric_Test.cxx | 3 | 109 |  |
| Law_BSpFunc_Test.cxx | 1 | 91 | not ported (Law objects; kentron's laws are closures) |
| Law_Linear_Test.cxx | 3 | 82 | not ported (no Law object) |
| LocalAnalysis_SurfaceContinuity_Test.cxx | 8 | 163 | not ported (no counterpart in kentron) |
| Plate_Plate_Test.cxx | 2 | 50 |  |
| TopTrans_SurfaceTransition_Test.cxx | 2 | 66 |  |

## TKFillet (10 files)

| file | tests | lines | status |
|---|---|---|---|
| BlendFunc_InvTolerance_Test.cxx | 2 | 113 | not ported (blend function and adaptor-resolution internals) |
| BRepBlend_AppFunc_Test.cxx | 3 | 173 | not ported (walking-line internals) |
| BRepBlend_Line_Test.cxx | 3 | 101 | not ported (blend line container internals) |
| BRepFilletAPI_MakeChamfer_Test.cxx | 7 | 386 | done (edges chosen by position, volumes checked too; constant-throat penetration chamfer not ported) |
| BRepFilletAPI_MakeFillet_Test.cxx | 16 | 916 |  |
| BRepFilletAPI_ShallowLoft_Test.cxx | 3 | 217 | done (fresh-instance cases; reused instances are the same in kentron; regularity and contour-count checks not ported) |
| ChFi3d_Builder_0_Test.cxx | 5 | 349 | done (3 `ChFi3d_PerformElSpine` tests not ported: internal guide approximation) |
| ChFi3d_FilBuilder_Test.cxx | 1 | 93 | not ported (builder section-split internals) |
| ChFi3d_Hatching_Test.cxx | 2 | 99 |  |
| ChFi3d_IsTangentFaces_Test.cxx | 22 | 694 | partial (2 fillet-building tests, one an expected failure; 20 not ported: no `IsTangentFaces` predicate) |

## TKOffset (5 files)

| file | tests | lines | status |
|---|---|---|---|
| BRepBuilderAPI_Sewing_Test.cxx | 5 | 117 |  |
| BRepOffset_MakeOffset_Test.cxx | 28 | 1312 |  |
| BRepOffsetAPI_MakeOffset_Test.cxx | 2 | 104 | done (a collapsed offset: an error or an empty result) |
| BRepOffsetAPI_MakePipeShell_Test.cxx | 4 | 373 |  |
| BRepOffsetAPI_MakeThickSolid_Test.cxx | 4 | 149 |  |

## TKFeat (2 files)

| file | tests | lines | status |
|---|---|---|---|
| BRepFeat_MakeDPrism_Test.cxx | 4 | 153 | done (`PerformFromEnd` not ported: no "from the end" extent; see Deviations) |
| BRepFeat_MakePrism_Test.cxx | 1 | 52 | done |

## TKShHealing (13 files)

| file | tests | lines | status |
|---|---|---|---|
| ShapeAnalysis_CanonicalRecognition_Test.cxx | 21 | 814 |  |
| ShapeAnalysis_Edge_Test.cxx | 8 | 219 |  |
| ShapeAnalysis_FreeBounds_Test.cxx | 11 | 332 |  |
| ShapeBuild_ReShape_Test.cxx | 6 | 257 |  |
| ShapeConstruct_ProjectCurveOnSurface_Test.cxx | 38 | 1577 |  |
| ShapeFix_EdgeConnect_Test.cxx | 18 | 394 |  |
| ShapeFix_Face_Test.cxx | 5 | 281 |  |
| ShapeFix_FaceConnect_Test.cxx | 16 | 341 |  |
| ShapeFix_Shape_Test.cxx | 13 | 447 |  |
| ShapeFix_Test.cxx | 3 | 158 | not ported (message registrator, progress cancellation and reshape-context bookkeeping) |
| ShapeUpgrade_FaceDivide_Test.cxx | 2 | 66 |  |
| ShapeUpgrade_ShellSewing_Test.cxx | 17 | 322 |  |
| ShapeUpgrade_UnifySameDomain_Test.cxx | 9 | 739 |  |

## TKHelix (6 files)

| file | tests | lines | status |
|---|---|---|---|
| HelixBRep_BuilderHelix_Integration_Test.cxx | 10 | 418 |  |
| HelixBRep_BuilderHelix_Test.cxx | 14 | 436 |  |
| HelixGeom_BuilderHelixCoil_Test.cxx | 4 | 132 |  |
| HelixGeom_BuilderHelix_Test.cxx | 7 | 186 |  |
| HelixGeom_HelixCurve_Test.cxx | 13 | 403 |  |
| HelixGeom_Tools_Test.cxx | 3 | 134 |  |

## TKMesh (6 files)

| file | tests | lines | status |
|---|---|---|---|
| BRepMesh_BaseMeshAlgo_Test.cxx | 3 | 277 |  |
| BRepMesh_CircleTool_Test.cxx | 5 | 245 |  |
| BRepMesh_Delaun_Test.cxx | 10 | 450 |  |
| BRepMesh_DiscretAlgoFactory_Test.cxx | 9 | 145 |  |
| BRepMesh_GeomTool_Test.cxx | 1 | 86 |  |
| BRepMesh_IncrementalMesh_Test.cxx | 10 | 587 |  |


## BRL-CAD libbg (`src/libbg/tests`)

Hand translations in `tests/brlcad_libbg/`, one module per BRL-CAD test source, each test
registered in its `CMakeLists.txt` with a counterpart of the same name (`-` in names becomes
`_minus`). BRL-CAD's return codes become geometric assertions on kentron's results (closest
points, distances, which end of a segment); its default distance tolerance (0.0005) is kept
where the cases depend on it.

| source | tests | kentron |
|---|---|---|
| plane_pt.c | 48 | `Plane::through_points`, `Line::distance_to_point`, `math::closest_point_on_segment`, `Plane` parameters |
| plane_dist.c | 11 | `math::closest_point_on_segment` |
| plane_isect.c | 16 | `math::closest_points_on_segments` |
| lseg_pt.c | 6 | `math::closest_point_on_segment` |
| lseg_lseg.c | 1 | `math::closest_points_on_segments` (BRL-CAD only prints the result: checked against a dense search) |
| tri_tri_isect.c | 5 (+1) | `math::triangles_intersect` |
| tri_tri_isect_coplanar.cpp | 4 | `math::triangles_intersect` |
| tri_closest_pt.c | 2 | `math::closest_point_on_triangle` |
| tri_area.c | 1 | `math::triangle_area` |
| trimesh_area.c | 1 | `mesh::TriangleMesh::area` |

Deviation: the three `bg_plane_dist_pt3_line3_*` cases run BRL-CAD's segment test
(`bg_dist_pnt3_lseg3`) with return codes of its line test; BRL-CAD's driver accepts them only
because it fails a case when every value differs (`&&` for `||`). Their closest points and
distances are checked; their return codes are not.

Not ported (no kentron counterpart): the `bg_tri_tri_isect_coplanar_*_area` cases (an overlap
of non-zero area), `polygon_triangulate.c`, `poly2tri.c`, `polygon_op.c`, `chull.c`,
`chull3d.c`, `ballpivot.c`, `obr.c`, `sat.c`, `tri_ray_isect.cpp`, and the triangle mesh
repairs (`trimesh_sync.c`, `trimesh_repair.cpp`, `trimesh_remesh.cpp`).
