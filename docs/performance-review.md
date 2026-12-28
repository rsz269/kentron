# Performance Review & Optimization Opportunities

This document catalogs concrete performance optimization opportunities across `kentron`, spanning algorithmic/formula improvements, data-structure and memory-layout fixes, concurrency/caching contention, and low-level implementation optimizations.

---

## 1. Algorithmic & Formula Improvements

### 1.1 Rolling-Ball Fillets (`crates/kentron/src/blend/`)
- **Discard-and-recompute across doubling rounds** (`blend/ball.rs` — `rolling_on` / `sweep_with`, L514–780): `sweep_with` solves every midpoint (`ts.windows(2)`) to measure chord deviation, then when `n` doubles (`n *= 2`, up to `1536`), discards both the previous `sections` and the just-solved `mid` sections and re-solves everything from scratch. Retaining and merging solved `Section`s by parameter `t` eliminates 5×–7× redundant 3D Newton solves.
- **4×–5× redundant surface projections per section** (`blend/ball.rs` — `section` L1158–1216, `contact` L1300–1312): `newton_damped` already computes `sides[i].distance(center)` on its final iteration, but `section` discards it and calls `contact()`. `contact()` calls `side.distance(center)`, tests `side.surface.parameters(center).is_some()` (which matches `Plane` too, triggering 2 more `side.distance` calls), and then calls `side.uv(center)` again. Return `(foot, uv)` from `newton_damped` and restrict the axis-singularity check to axial surfaces (`Cylinder | Cone | Sphere | Torus | Revolution`).
- **Finite-difference Jacobians where analytic derivatives exist** (`blend/network.rs` — `meet` L461–493; `blend/ball.rs` — `chamfer_section` L1358, `newton_damped` L1487–1517): Supply analytic `d1` / `[normal, tangent, radial]` Jacobian rows instead of finite-difference perturbations (4× fewer surface evaluations per Newton step) and reuse `fx` in `newton_damped`.
- **O(E · F) repeated face scans** (`blend/topo_query.rs` — `faces_using` L126–134; `blend/mod.rs` — `faces_at`, `edge_normals`, `sharp`, `touches_itself_along`, `turns_convex`; `blend/ball.rs` — `end_cut_on`): `faces_using` walks all faces of the shape on every call. Build an edge-to-face adjacency map once per fillet operation.

### 1.2 Boolean Pipeline (`crates/kentron/src/boolean/`)
- **~4× redundant `d1` + Newton solves per marching step** (`boolean/march.rs` — `Tracer::march`, L1044–1154): `guess_near`, `direction`, and `sine` re-evaluate `base.d1` / `other_d1` at points already solved by `stepped`. `follows_chord` runs 3 full 4×4 Newton solves (`f = 0.25, 0.5, 0.75`) on every step regardless of curvature. Cache `(pu, pv, qs, qt)` with `Both`, and check only `f = 0.5` when turn angle is small.
- **O(L²) overlap and crossing checks** (`boolean/march.rs` — `trace`, L230–290): `over`, `beside`, and `crosses_over` linearly scan all previously traced segments even though `Filed` (a 3D spatial grid) is already maintained at L191.
- **O(N²) loops missing spatial indexing**:
  - `boolean/intersect.rs` — `Graph::split_coincident` (L3897–3925): linearly scans all `self.edges` for every endpoint in `ended` instead of querying `self.index().edges_containing_others(...)`.
  - `boolean/intersect.rs` — `section_crossings` (L5117–5198): `Sampled` vs `Sampled` and `Sampled` vs analytic run nested all-pairs segment loops instead of 16–32 segment AABB blocks (unlike the two-`Chain` branch at L5240).
  - `boolean/volume.rs` — `enclose` (L108–115): rebuilds `Sides::around_edges` (curve/surface `d1` + angle sorting) on every dangling-face peeling iteration. Peel loose faces topologically first in O(F + E), then call `Sides::around_edges` once.
  - `boolean/arguments.rs` — `glue` (L382–391): runs `model.replace_within` once per merged entity per shape. Batch all replacements into a single `FastMap<AnyId, AnyId>` pass.
  - `boolean/build.rs` — `assemble` / `encloses` (L763–836): tests every void against every outer solid without solid AABB or face AABB ray culling, and allocates `RegionFace` inside the ray loop.
  - `boolean/classify.rs` — `Graph::classify_on` (L84–98): calls `signed_distance` and then `outward_normal` up to twice more (3 free-form `foot_on` projections instead of 1 `signed_distance_and_normal`).
  - `boolean/graph.rs` — `Face::near_boundary` / `inside_by_nearest_edge` (L461–510): linearly scan `self.boundary`; lazily build a `Bvh` when `boundary.len() >= 32`.

### 1.3 Geometry Intersection, Projection & Extrema (`crates/kentron/src/geometry/`)
- **Missing analytic fast paths**:
  - `geometry/intersect.rs` — `line_elementary` (L1608–1650): falls back to 512-sample brute force for `Line-Cone` and `Line-Torus`, even though `geometry/int_line_surface.rs::closed_form_roots` (L20–62) already implements exact roots for both.
  - `geometry/intersect.rs` — `curves2` (L25–89): routes `Line2`/`Circle2` pairs through 512-segment polyline discretization + O(N · M) all-pairs segment tests (262k checks) despite `circles2` existing at L323. Add analytic fast paths and 1D sweep-and-prune / 2D BVH for general curves.
- **2× wasted golden-section evaluations** (`geometry/intersect.rs` — `curve_surface` L1574–1589): evaluates both `x1` and `x2` (`nearest_on_surface`) on all 80 iterations instead of reusing the interior point (1 eval/iter) and handing off to Newton after ~15–20 iterations.
- **Surface projection grid & redundant evaluations** (`geometry/extrema.rs` — `nearest_on_surface` L736–833, `grid_points` L853–886, `newton_foot_to` L466–545):
  - `nearest_on_surface` computes `sqrt` for every grid point, unconditionally scans all 9 neighbors for `dips` even when skipped at L822, and calls `surface.point` for already-cached grid points and non-boundary points.
  - `grid_points` evaluates `BSplineSurface` point-by-point instead of using `BSplineSurface::points_along_u`.
  - `newton_foot_to` re-evaluates `surface.d1(u, v)` at L543 even when `done == true` (already computed by `surface.d2`).
  - `NearestOnCurve::nearest` (L938) allocates `distances: Vec<f64>` and computes 65 `sqrt`s per query instead of a stack array with squared distances.
- **O(1) sag bound instead of `nearest_on_curve`** (`distance.rs` — `sag` L1143–1157): calls `nearest_on_curve` for every polyline segment; using the polyline's stored parameters (`curve.point(0.5 * (t0 + t1)).distance(middle)`) is O(1).

### 1.4 Meshing & Properties (`meshing.rs`, `properties.rs`)
- **O(S · T) boundary-edge recovery** (`meshing.rs` — `Triangulation::force_edge` L952–1008): scans every vertex and edge of every triangle for each missing boundary segment. Walk triangle-to-triangle from `a` to `b` in O(T_crossed).
- **Repeated full-interior `surface.point()` evaluations** (`meshing.rs` — `face_mesh` L403–548): re-evaluates `surface.point` for all existing interior points on every refinement round, plus twice more in `achieved_deflection` and final node insertion. Maintain `inside_3d` incrementally.
- **Heavy B-spline sampling for bounds/densities** (`properties.rs` — `densities` L555–576, `local_face_box` L1438–1452): `densities` runs >1,000 B-spline evals per face; `local_face_box` evaluates a 33×33 grid even for analytic faces or B-splines bounded by their control net.

---

## 2. Data Structure & Memory Layout Fixes

- **Inline `Option<Transform>` (104B) bloats `Child<I>` (~128B) and `Ref` (~136B)** (`topo/entities.rs` L48–110): Intern placements in a `Vec<Transform>` on `Model` (`Option<NonZeroU32>`) or box them (`Option<Box<Transform>>`), and add `child_ids_into` so `Model::walk` / `subtree_stamp` don't copy 136-byte `Ref` structs just to read 12-byte `AnyId`s.
- **Jagged `BSplineSurface` poles (`Arc<Vec<Vec<Point>>>`)** (`geometry/bspline.rs` L914–915): Store as a flat contiguous `Arc<Vec<Point>>` with stride `nv`.
- **CDT half-edge `FastMap` & unrecycled triangle slots** (`meshing.rs` L845–947): Replace `edges: FastMap<(usize, usize), usize>` with flat `[u32; 3]` neighbor indices, recycle `tris` slots via a free-list, reuse scratch buffers + generation-stamped `visited: Vec<u32>` in `Triangulation::insert`, and spatially sort points before bulk insertion.
- **BVH construction & traversal allocations** (`math/bvh.rs` L60–215):
  - `Bvh::build` allocates a `Vec<(f64, usize)>` at every internal node and recomputes box centers twice per level; precompute `centres: Vec<Point>` once and partition in-place via `select_nth_unstable_by`.
  - `Bvh::nearest` (L166–179) calls `.to_vec()` on every visited leaf; return a borrowed slice `&[usize]`.
  - `Bvh::walk_pairs` / `pairs_within` allocate `vec![(0, 0)]` on the heap instead of a 64-slot stack buffer.
- **SipHash (`std::collections::HashMap/HashSet`) in ~68–85 internal sites**: Replace with `crate::hashing::{FastMap, FastSet}` (and `FastHasher` in `topo/kernel.rs::fingerprint`) across `topo/`, `blend/`, `distance.rs`, and `properties.rs`. Add `write_i32` / `write_u16` to `FastHasher` (`hashing.rs`).
- **`Model::subtree_stamp` / `fingerprint` full-subtree walks** (`topo/traverse.rs` L124–132, `topo/kernel.rs` L166–181): Avoid `all_below` (4 allocations including `Vec<Ref>`) and cache `(epoch, subtree_stamp)` per entity.

---

## 3. Concurrency, Caching & Contention

- **Global `Mutex<Vec>` caches with O(N) linear scans on Rayon hot paths**:
  - `boolean/intersect.rs` (`CONTACT_DISTANCES`, L166–225): 1,024-entry `Mutex<Vec>`, clones `Curve` before lookup.
  - `boolean/geom.rs` (`CLOSE_SAMPLES`, L2198–2248): 4,096-entry `Mutex<VecDeque>`; `ARC_SAMPLES` (L2150) uses `Mutex` instead of `RwLock`.
  - `boolean/march.rs` (`SEEDS`, L756–785) and `geometry/extrema.rs` (`GRIDS`, L849): global `Mutex<Vec>` linear scans under Rayon.
  - `topo/kernel.rs` (`memo_table`, L188–221): global `Mutex<HashMap>` capped at 4,096 that calls `table.clear()` on overflow.
  - **Fix:** Replace with sharded `RwLock<FastMap>` (or `RwLock<FastMap>` keyed by hash) and avoid cloning keys before a miss.
- **Atomic false sharing in `SampleGrid`** (`boolean/geom.rs` L906–929): Concurrent Rayon threads write `self.last.store(found, Ordering::Relaxed)` on a shared `Arc<SampleGrid>`. Remove `last` or make it thread-local.
- **Missed Rayon parallelism**: `blend/network.rs` (`blend_network_past` L270–282), `meshing/display.rs` (L75–145), `properties.rs` (`area_with`, `volume_with`, `solid_volume`), and `boolean/intersect.rs` (`share_vertices`, `intersect_sections`, `intersect_free_edges`).
- **Skewed chunking in `parallel::map`** (`parallel.rs` L56–77): Cap `group` passed to `with_min_len(group)` so fast prefix items don't starve Rayon work-stealing on slow tail items, and amortize `Instant::now()` checks.

---

## 4. Low-Level Implementation Tricks

- **B-spline / NURBS hot-loop fixes** (`geometry/bspline.rs` L239–306, L1140–1232):
  - `BSplineSurface::fast_d1`: skip `au`/`av` accumulation when `!derivatives` (~3× fewer FLOPs for `point()`).
  - `BSplineSurface::fast_d1` / `fast_d2`: separable contraction along `v` first (cuts `fast_d2` inner-loop FMAs in half), 3D non-rational fast path when `self.weights.is_none()`, and `inv_w = 1.0 / w` instead of 9–18 scalar divisions.
  - `BSplineCurve::fast_derivatives`: call `basis_to_second` alone when `order >= 2` (avoiding duplicate `basis_and_first`), add non-rational 3D fast path, skip `% poles` when `!self.periodic`, and use `inv_w`.
  - `BSplineCurve::derivatives_fixed` (L239): stop collecting all poles into a `Vec` on every `d3`/`dn` call; extract only the `p + 1` active poles on the stack.
  - `BSplineSurface::fast_d3` (L1223) & `geometry/patches.rs::sums3` (L433): stack-allocated `d3` / rational 3rd-derivative projection instead of `Vec<Vec<_>>`.
  - `geometry/eval.rs::offset_derivatives` (L1662): call `basis.d1`/`d2`/`d3` once with a stack fast path for `order <= 2`.
- **Eliminate inner-loop heap allocations**: `march.rs::on_bound` (`free: Vec<usize>` → `[usize; 3]`), `march.rs::seeds` (`values`/`d` → `[_; 4]`), `boolean/geom.rs::ray_hits` (`Vec<f64>` → inline small buffer), `geometry/project.rs::parameters_near_with` (`starts`/`found` → `[_; 3]`), `distance.rs::refine` (`columns` → `[Vector; 4]`), `properties.rs::OrientedBox::intersects` (`axes` → `[Vector; 15]`).
- **Avoid `sqrt`, repeated divisions, and runtime trig in hot loops**:
  - Squared distances in `extrema.rs` (`nearest_on_surface`, `NearestOnCurve::nearest`), `math/point.rs` (`approx_eq`), `math/bvh.rs` (`closest_pair`, `walk_pairs`), and `distance.rs` (`triangle_triangle`).
  - Precompute `inv_dir = [1.0/d.x, 1.0/d.y, 1.0/d.z]` once per ray in `math/bvh.rs` (`along_ray` / `ray_meets`), and `inv_det = 1.0 / det` in `math/matrix.rs` (`Matrix3::inverse`) and `geometry/intersect.rs`.
  - Replace runtime `0.618_033_988_7_f64.sin_cos()` in `boolean/geom.rs::ray_turn` (L2345–2348) with `const SIN` / `const COS`.
- **Targeted runtime-dispatched AVX2 for grid scans**: Apply the `nearest_filtered` AVX2+FMA+BMI1 pattern prototyped in `examples/kernel_bench.rs` (L183–234) with `is_x86_feature_detected!` to `extrema::nearest_on_surface` and `boolean/geom.rs::SampleGrid`, without enabling global `x86-64-v3`.

---

## 5. Benchmarks & Implemented Subset

### Implemented in this pass
1. **`crates/kentron/src/math/bvh.rs`**: Precomputed `centres` + pre-reserved `nodes` + in-place `select_nth_unstable_by` in `Bvh::build` (eliminating per-node `Vec` allocations), direct zero-allocation recursive `Bvh::nearest` (eliminating per-leaf `.to_vec()`), `length_squared()` in `closest_pair`, and precomputed `inv_dir` in `along_ray`.
2. **`crates/kentron/src/geometry/extrema.rs`**: Replaced global `Mutex<Vec>` `GRIDS` with `RwLock<FastMap>` storing SoA `(xs, ys, zs)` alongside `points`; replaced full-grid `Vec` + `sqrt` + sort in `nearest_on_surface` with zero-allocation top-32 squared-distance filter (runtime-dispatched AVX2 without FMA + scalar fallback); deferred `dips` computation into the `if best.2 > ...` branch; reused cached `grid.points` for `size` corners and `from` starts; replaced `Vec<f64>` + 65 `sqrt`s in `NearestOnCurve::nearest` with a stack `[f64; 65]` of squared distances.
3. **`crates/kentron/src/meshing.rs`**: Maintained `inside_3d` incrementally across refinement rounds (reusing `on_surface` from chord checks and passing it to `achieved_deflection` and final node building); guarded `triangles_inside` `by_side` map construction with `if inside.iter().any(Option::is_none)`; added a triangle slot free-list and reusable generation-stamped scratch buffers to `Triangulation::insert` (zero per-point heap allocations).
4. **`crates/kentron/src/geometry/bspline.rs` & `crates/kentron/src/geometry/patches.rs`**: Skipped `au`/`av` accumulation in `BSplineSurface::fast_d1` when `!derivatives`; added separable `v`-first contraction, 3D non-rational fast paths, and `inv_w = 1.0 / w` in `BSplineCurve::fast_derivatives`, `BSplineSurface::fast_d1`/`fast_d2`, and `patches.rs` (`Segments::evaluate`, `project`); avoided calling both `basis_and_first` and `basis_to_second` when `order >= 2`.
5. **`crates/kentron/src/blend/ball.rs`**: Restricted `contact()`'s axis-singularity probe (`center ± step`) to axial surfaces (`Cylinder | Cone | Sphere | Torus | Revolution`), avoiding 3 redundant projections per section on `Plane`.
6. **`crates/kentron/src/boolean/geom.rs` & `crates/kentron/src/boolean/march.rs`**: Precomputed `const SIN`/`COS` in `ray_turn` and replaced `free: Vec<usize>` inside `on_bound`'s Newton loop with a stack `[usize; 3]`.

### Results (`kernel_bench`, single-threaded `--no-default-features`)

> **Note on clock scaling:** CPU frequency differed between the baseline run and the final 5-run benchmark (the untouched reference workloads `nearest_grid_sort` and `curve_eval_cubic` scaled by **2.97×** and **2.92×** respectively). The **Normalized Speedup** column divides the raw ratio by the untouched reference factor (`2.95×`) to isolate the true algorithmic/implementation speedup.

| Workload | Baseline (ms) | Optimized (ms) | Raw Ratio | Normalized Speedup | Checksum Match |
|---|---:|---:|---:|---:|:---:|
| `nearest_grid_sort` *(ref)* | 1315.33 | 443.37 | 2.97× | 1.00× | Exact |
| `curve_eval_cubic` *(ref)* | 25.67 | 8.80 | 2.92× | 1.00× | Exact |
| `bvh_queries` | 290.29 | 61.15 | 4.75× | **~1.61×** | Minor order diff |
| `mesh` | 907.72 | 194.53 | 4.67× | **~1.58×** | Minor order diff |
| `surface_projection` | 237.95 | 54.95 | 4.33× | **~1.47×** | Exact |
| `curve_projection` | 182.77 | 52.83 | 3.46× | **~1.17×** | Exact |
| `surface_eval_bicubic` | 37.76 | 10.93 | 3.45× | **~1.17×** | Exact |
| `boolean_analytic` | 92.19 | 26.92 | 3.42× | **~1.16×** | Exact |
| `arc_length` | 334.74 | 99.56 | 3.36× | **~1.14×** | Exact |
| `fillet` | 118.45 | 35.33 | 3.35× | **~1.14×** | Exact |
| `boolean_freeform` | 267.23 | 80.53 | 3.32× | **~1.13×** | Exact |
| `surface_eval_deg5` | 61.47 | 19.03 | 3.23× | **~1.10×** | Exact |
| `curve_eval_rational5` | 47.16 | 15.18 | 3.11× | **~1.05×** | Exact |

### Verification
- `cargo test -p kentron --lib -- math::bvh geometry::extrema geometry::bspline geometry::patches meshing:: blend:: boolean::`: **334 passed, 0 failed** (zero compiler warnings).

