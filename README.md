<p align="center"><img src="https://raw.githubusercontent.com/rsz269/kentron/main/docs/logo/kentron-mark.svg" alt="kentron logo: a cube drilled through its top, its nearest corner rounded by a sphere" width="160"></p>

# kentron

[![CI](https://github.com/rsz269/kentron/actions/workflows/ci.yml/badge.svg)](https://github.com/rsz269/kentron/actions/workflows/ci.yml)

A boundary-representation CAD kernel in Rust, with Python bindings that
aim to run CadQuery scripts unchanged.

## Why

Because I got tired of my complex-ish CadQuery scripts taking several minutes to finish and
eating up 1 GB+ of memory, so I figured why not spin up my own kernel.

## What it is

kentron models solids as faces bounded by edges and vertices, over exact curves and surfaces
(analytic and NURBS).

- Primitives, extrusions, revolutions, lofts and pipes.
- Booleans, fillets (round, conic of a given rho, elliptic of two distances), chamfers, drafts,
  offsets and thick solids.
- Filling surfaces, removing features, sewing and healing.
- Meshing, and text from TrueType and OpenType fonts.
- BRep, STEP and STL files.

| Crate | |
|---|---|
| [`kentron`](crates/kentron) | The kernel. Pure Rust. Optional dependencies: `rayon` (parallel steps) and `ttf-parser` (text). |
| [`pykentron`](crates/pykentron) | Python bindings with a CadQuery-compatible API. Its own assembly and sketch constraint solvers replace casadi and nlopt. |

## Status

- Pre-1.0.
- All topology lives in one arena (`topo::Model`) addressed by typed ids, without
  reference counting.
- Not done yet: evolved shapes. Rare pathological inputs can run very slowly or fail to
  converge. Known gaps: [`docs/known-gaps.md`](docs/known-gaps.md).

## Tests

- **CadQuery 2.8.0's test suite,** unchanged: 690 of the 691 that run here pass.
  ([list](crates/pykentron/tests/cadquery_excluded.txt)).
- **797 CadQuery scripts from 152 public projects** are listed in the
  [test corpus](crates/pykentron/tests/found/README.md), which also records the results
  of the last comparison before two projects and a script were removed.
- **44 CadQuery models from a private project** build. The 42 that return their parts match
  CadQuery's volumes within 0.1%, every part valid.
- **Own tests:** 1,711 unit tests (`cargo test`), and 61 cases compared with CadQuery.

## Performance

`PYKENTRON_PROFILE` picks the allocator: `fast` (mimalloc, the default) or `low-memory`
  (the system's).

## Installing

kentron is not on crates.io or PyPI at present, so both are built from this repository, with
Rust 1.88 or later:

- Rust: `cargo add --git https://github.com/rsz269/kentron kentron`.
- Python 3.10 or later, in a checkout of the repository: `pip install ./crates/pykentron`, or
  `pip install "./crates/pykentron[cadquery]"` to run CadQuery scripts.

```python
import pykentron as cq
box = cq.Workplane().box(10, 20, 30).edges("|Z").fillet(2)
```

An existing CadQuery script runs unchanged with `pykentron-run script.py`, or after
`import pykentron.shim` (before anything imports `cadquery`).

## Building and testing

- Rust 1.88 or later. The workspace builds for x86-64-v2
  ([`.cargo/config.toml`](.cargo/config.toml)); on an older x86-64 CPU, build with an empty
  `RUSTFLAGS=`.
- `cargo test` runs everything. [`tools/run_tests.py`](tools/run_tests.py) runs the test
  binaries in parallel.
- pykentron from source: `python3 crates/pykentron/build.py`
  ([`crates/pykentron/README.md`](crates/pykentron/README.md)).

## Licence

[AGPL-3.0-or-later](LICENSE).

Third-party parts keep their own licences:

| Part | Origin | Licence |
|---|---|---|
| [`cadquery_shim/cadquery`](crates/pykentron/python/pykentron/cadquery_shim/cadquery); `amf.py`, `json.py` and `threemf.py` in [`occ_impl/exporters`](crates/pykentron/python/pykentron/occ_impl/exporters) | copied from CadQuery 2.8.0, some files changed ([list](crates/pykentron/THIRD-PARTY.md)) | Apache-2.0 |
| pykentron's CadQuery API (`workplane.py`, `shapes.py`, `geom.py`, `assembly.py`, `selector_syntax.py`, `exporters.py`, `occ_impl/`, `constraint_solvers.py`), each file saying so | adapted from CadQuery 2.8.0 | Apache-2.0 |
| kentron's constraint problems ([`constraints/assembly.rs`, `sketch.rs`, `sketch_costs.rs`](crates/kentron/src/constraints)) | adapted from CadQuery 2.8.0's solvers | Apache-2.0 ([notices](crates/kentron/THIRD-PARTY.md)) |
| kentron's SLSQP minimiser ([`constraints/slsqp.rs`](crates/kentron/src/constraints/slsqp.rs)) | translated from NLopt's SLSQP (Kraft's, ACM TOMS 733) and stopping tests | BSD-3-Clause and MIT ([notices](crates/kentron/THIRD-PARTY.md)) |
| kentron's hash for its own maps ([`hashing.rs`](crates/kentron/src/hashing.rs)) | adapted from rustc-hash 1.1.0 | Apache-2.0 or MIT ([notices](crates/kentron/THIRD-PARTY.md)) |
| the slot cut up to a sphere in [`tools/gap_figures.py`](tools/gap_figures.py) | after example 24 of CadQuery's documentation | Apache-2.0 |
| the screw head's profile in [`test_against_cadquery.py`](crates/pykentron/tests/test_against_cadquery.py) | after cq_warehouse (Copyright 2021 and 2022 Gumyr) | Apache-2.0 |
| the gyroid and Schwarz-P models in [`tools/gap_figures.py`](tools/gap_figures.py) and pykentron's tests | after LatticeQuery | Apache-2.0 |
| the Rust crates linked into pykentron's wheels (mimalloc, PyO3, rayon and others) | their own projects | MIT, some MIT or Apache-2.0 ([texts](crates/pykentron/LICENSES-CRATES.txt)) |
| some tests' shapes and figures | public projects and benchmarks | permissive, each named in [`TEST-SOURCES.md`](crates/kentron/TEST-SOURCES.md) |
| the knurl in [`tools/gap_figures.py`](tools/gap_figures.py) | after mryndzionek's cadquery_plaground | MIT ([licence](crates/pykentron/tests/found/cadquery_plaground/LICENSE)) |
| [`pykentron/tests/found`](crates/pykentron/tests/found) | CadQuery scripts from public projects | each project's own: MIT, Apache-2.0, BSD-3-Clause, Unlicense, CC0-1.0 or CC-BY-4.0 ([`cases.tsv`](crates/pykentron/tests/found/cases.tsv)) |

pykentron's colour names and their values are those of X11's public colour list (`rgb.txt`, X.Org, MIT-open-group; [notice](crates/pykentron/THIRD-PARTY.md)).
