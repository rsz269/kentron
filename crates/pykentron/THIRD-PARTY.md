# Third-party code in kentron, linked into pykentron

pykentron's extension module links in the kentron kernel (AGPL-3.0-or-later). These parts
of kentron are adapted from other projects, changed for kentron, and keep their authors'
licences (as kentron's crates/kentron/THIRD-PARTY.md lists them; paths under `src/` are the
kernel's). What pykentron's Python files take from others is listed after them.

## CadQuery (Apache-2.0)

Copyright (c) CadQuery Development Team. Licence: [LICENSE.CadQuery](python/pykentron/cadquery_shim/cadquery/LICENSE.CadQuery).

The constraint problems of CadQuery 2.8.0's solvers, rewritten in Rust:

- `src/constraints/assembly.rs`: the assembly constraints' costs and parametrisation, after
  `cadquery/occ_impl/solver.py` (changed: the costs as sums of squares of residuals with
  exact derivatives, minimised by `src/constraints/newton.rs`).
- `src/constraints/sketch.rs`, `src/constraints/sketch_costs.rs`: the sketch constraints'
  variables and costs, after `cadquery/occ_impl/sketch_solver.py` (`sketch_costs.rs` keeps
  its forward-difference gradient, minimised by the SLSQP below; changed in `sketch.rs`'s
  other solver: residuals with exact derivatives, minimised by least squares).

## NLopt and Kraft's SLSQP (BSD-3-Clause, MIT)

`src/constraints/slsqp.rs` follows NLopt's SLSQP (`src/algs/slsqp/slsqp.c`: Dieter Kraft's
SLSQP, ACM TOMS Algorithm 733, *A software package for sequential quadratic programming*,
ACM Transactions on Mathematical Software 20(3), 1994, 262–281, in S. G. Johnson's C
translation) and NLopt's stopping tests (`src/util/stop.c`), rewritten in Rust and
restricted to simple bounds. Their notices:

SLSQP (NLopt's `src/algs/slsqp/COPYRIGHT`), BSD-3-Clause:

    Copyright (c) 1988 Dieter Kraft

    Copyright (c) 1994 Association for Computing Machinery

    Copyright (c) 2001, 2002 Enthought, Inc.
    All rights reserved.

    Copyright (c) 2003-2009 SciPy Developers.
    All rights reserved.

    Copyright (c) 2010 Massachusetts Institute of Technology
    All rights reserved.

    Redistribution and use in source and binary forms, with or without
    modification, are permitted provided that the following conditions are met:

      a. Redistributions of source code must retain the above copyright notice,
         this list of conditions and the following disclaimer.
      b. Redistributions in binary form must reproduce the above copyright
         notice, this list of conditions and the following disclaimer in the
         documentation and/or other materials provided with the distribution.
      c. Neither the name of the Enthought nor the names of its contributors
         may be used to endorse or promote products derived from this software
         without specific prior written permission.

    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
    AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
    IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
    ARE DISCLAIMED. IN NO EVENT SHALL THE REGENTS OR CONTRIBUTORS BE LIABLE FOR
    ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
    DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
    SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
    CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
    LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
    OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
    DAMAGE.

NLopt's stopping tests (`src/util/stop.c`), MIT:

    Copyright (c) 2007-2014 Massachusetts Institute of Technology

    Permission is hereby granted, free of charge, to any person obtaining
    a copy of this software and associated documentation files (the
    "Software"), to deal in the Software without restriction, including
    without limitation the rights to use, copy, modify, merge, publish,
    distribute, sublicense, and/or sell copies of the Software, and to
    permit persons to whom the Software is furnished to do so, subject to
    the following conditions:

    The above copyright notice and this permission notice shall be
    included in all copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
    EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
    MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
    NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
    LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
    OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
    WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

## rustc-hash (Apache-2.0 or MIT)

`src/hashing.rs` is the hash of the rustc-hash crate, version 1.1.0 (FxHash, the compiler's
own: its seed and its step), its handling of a last partial word changed. Its notice, from
that crate's `src/lib.rs`, and its MIT licence:

    Copyright 2015 The Rust Project Developers. See the COPYRIGHT
    file at the top-level directory of this distribution and at
    http://rust-lang.org/COPYRIGHT.

    Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
    http://www.apache.org/licenses/LICENSE-2.0> or the MIT license
    <LICENSE-MIT or http://opensource.org/licenses/MIT>, at your
    option. This file may not be copied, modified, or distributed
    except according to those terms.

    Permission is hereby granted, free of charge, to any
    person obtaining a copy of this software and associated
    documentation files (the "Software"), to deal in the
    Software without restriction, including without
    limitation the rights to use, copy, modify, merge,
    publish, distribute, sublicense, and/or sell copies of
    the Software, and to permit persons to whom the Software
    is furnished to do so, subject to the following
    conditions:

    The above copyright notice and this permission notice
    shall be included in all copies or substantial portions
    of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF
    ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED
    TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
    PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT
    SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
    CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
    OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR
    IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
    DEALINGS IN THE SOFTWARE.

## IPOPT (method and default values)

`src/constraints/newton.rs`, with the minimiser it calls in `src/pieces/set19/mod.rs`,
takes the steps IPOPT takes on a problem without constraints, so that assemblies end where
CadQuery's do: the regularization, line search and stopping rules of
A. Wächter and L. T. Biegler, *On the implementation of an interior-point filter line-search
algorithm for large-scale nonlinear programming*, Mathematical Programming 106(1), 2006, 25–57,
with IPOPT's default option values where they differ from the paper's. IPOPT itself
(https://github.com/coin-or/Ipopt) is under the EPL-2.0; its source is not included.

# Third-party code in pykentron's Python files

Paths are under `python/pykentron/`.

## CadQuery 2.8.0 (Apache-2.0)

Copyright (c) CadQuery Development Team. Licence:
[LICENSE.CadQuery](python/pykentron/cadquery_shim/cadquery/LICENSE.CadQuery) (a copy also in
`occ_impl/exporters/`). https://github.com/CadQuery/cadquery

Copied unchanged, in `cadquery_shim/cadquery/` (most of these carry no notice of their own):
`assembly.py`, `cq.py`, `cqgi.py`, `func.py`, `sketch.py`, `types.py`, `units.py`, `utils.py`,
`plugins/__init__.py`, `occ_impl/shape_protocols.py`, `occ_impl/jupyter_tools.py`.

Copied and changed for pykentron, each with a notice at its top, in `cadquery_shim/cadquery/`:
`hull.py`, `selectors.py`, `occ_impl/nurbs.py`, `occ_impl/sketch_solver.py`,
`occ_impl/solver.py`, `_vis_vtk.py` (CadQuery's `vis.py`).

Copied unchanged but for a notice at the top, in `occ_impl/exporters/`: `amf.py`, `json.py`,
`threemf.py`.

The files adapted from CadQuery in part (pykentron's CadQuery API: `workplane.py`, `shapes.py`
and others) say so at their top.

## X11's colour names (`rgb.txt`, MIT-open-group)

`_colors.py` holds the names and values of `rgb.txt`, from X.Org's `rgb`
(https://www.x.org/releases/individual/app/), as Debian and Ubuntu ship it in x11-common (which
adds `DebianRed`), written in another form: names lowercased without spaces, values in
hexadecimal. The notice of X.Org's `rgb`:

    Copyright 1985, 1989, 1998  The Open Group

    Permission to use, copy, modify, distribute, and sell this software and its
    documentation for any purpose is hereby granted without fee, provided that
    the above copyright notice appear in all copies and that both that
    copyright notice and this permission notice appear in supporting
    documentation.

    The above copyright notice and this permission notice shall be included
    in all copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
    OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
    MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
    IN NO EVENT SHALL THE OPEN GROUP BE LIABLE FOR ANY CLAIM, DAMAGES OR
    OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE,
    ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
    OTHER DEALINGS IN THE SOFTWARE.

    Except as contained in this notice, the name of The Open Group shall
    not be used in advertising or otherwise to promote the sale, use or
    other dealings in this Software without prior written authorization
    from The Open Group.
