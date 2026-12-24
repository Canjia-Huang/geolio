# Vendored libigl MIQ sources

The files in this directory are copies of the `copyleft/comiso` module of
[libigl](https://github.com/libigl/libigl), the library they carry their MPL 2.0
headers from. They are vendored instead of being consumed from an installed
libigl because libigl **removed the whole module** from its `main` branch on
2024-04-29 (commit `6e32964a`, "Fix CI Build: avoid test on windows, remove
Comiso module, specific xcode on github (#2384)"); the last release that still
contains it is **v2.5.0** (2023-09-26), and the last revision before that
clean-up of the MIQ code itself is `75d60e40` (2018-10-24).

| File | Upstream path | Contents |
|------|---------------|----------|
| `miq.h`, `miq.cpp` | `include/igl/copyleft/comiso/miq.{h,cpp}` | Mixed-integer quadrangulation (Bommes, Zimmer, Kobbelt, SIGGRAPH 2009): seam extraction from the singularities, Poisson solve for the parametrization, mixed-integer rounding and stiffening. Based on Nico Pietroni's reference implementation. |
| `nrosy.h`, `nrosy.cpp` | `include/igl/copyleft/comiso/nrosy.{h,cpp}` | N-RoSy field interpolation from a sparse set of face constraints, solved with CoMISo. Gives the 4-RoSy cross field consumed by `miq`. |
| `frame_field.h`, `frame_field.cpp` | `include/igl/copyleft/comiso/frame_field.{h,cpp}` | Piecewise-constant frame field (Panozzo, Puppo, Tarini, Sorkine-Hornung, SIGGRAPH 2014). Kept for completeness; the geolio MIQ pipeline does not call it. |

Per-file copyright notices are the libigl ones (MIQ: Daniele Panozzo, Olga
Diamanti, Kevin Walliman; N-RoSy and frame field: Daniele Panozzo, 2014).

## Relationship with upstream

The copies come from a libigl snapshot **older than the 2018 MIQ clean-up**
(`75d60e40`): `miq.cpp` still uses the pre-clean-up naming for the seam/system
information, and the documentation comments in `miq.h`/`nrosy.h`/`frame_field.h`
are the pre-Doxygen ones of that period. Later upstream revisions up to v2.5.0
(renamed members, Doxygen comments, `#include` style, ...) were never merged
into this directory. To re-sync or diff a file, compare `miq.*` and
`frame_field.*` against libigl at `75d60e40^` (or an earlier revision) rather
than against v2.5.0; `nrosy.*` correspond to the same period but were refactored
more heavily (see below).

The files were imported into geolio with commit `9a26988` ("feat: mixed integer
quadrangulation (#35)") and moved to `details/` by `e75773b` ("refactor: MIQ
function to a class that is easier to extend").

## Local modifications

The copies are **not** verbatim: they were adapted to be built into libGeolio
(not header-only) and to silence warnings / fix UB. Keep this list in sync when
touching the files.

- All files: `#include "../../foo.h"` rewritten to `#include <igl/foo.h>`, so the
  headers resolve against the libigl package (or `LIBIGL_DIR`) instead of the
  directory layout they were copied from.
- All files: `IGL_INLINE` removed from declarations and definitions. The code is
  compiled once into libGeolio; `miq.cpp` ends with explicit template
  instantiations of the two `miq` entry points (un-guarded, unlike upstream's
  `#ifdef IGL_STATIC_LIBRARY`) which are what the wrapper instantiates.
- `miq.cpp`: `igl::LinSpaced<Eigen::VectorXi>(...)` replaced by
  `Eigen::VectorXi::LinSpaced(...)` (the `<igl/LinSpaced.h>` include is dropped
  accordingly); the misspelled upstream call `igl::cross_field_missmatch`
  corrected to `igl::cross_field_mismatch`; `std::vector<int> c(n + 1, 0)`
  written as a default-initialised vector plus a fill loop.
- `nrosy.h`, `nrosy.cpp`: local refactoring of the N-RoSy solver that upstream
  keeps private inside `nrosy.cpp`:
  - the `NRosyField` class is declared in the header and the `NRosySolver` enum
    (which rounding algorithm CoMISo should use) is added, together with
    `using namespace Eigen;` at global scope in the header;
  - a default constructor is added, backed by static empty matrices, because the
    upstream one bound its `const` reference members to temporaries
    (`V(MatrixXd())`, ...) that dangle as soon as the constructor returns (UB,
    a hard error with C++20 `-Wdangling-field`);
  - the member initialisation order follows the declaration order
    (`-Wreorder-ctor`), and `softAlpha` / `__Inited_TopologicalRelations` are
    initialised by the default constructor since `solve()` reads them.
- `frame_field.cpp`: `igl::PI` replaced by `M_PI`, with
  `#define _USE_MATH_DEFINES` guarded by `#ifdef WIN32` and `<cmath>` included.
- `nrosy.cpp`: `<stdexcept>` and `<igl/PI.h>` dropped (unused once `M_PI` is
  used); `<iostream>`/`<fstream>` added.
- `frame_field.h`, `nrosy.h`, `miq.h`: include lists adapted to the geolio build
  (`<iostream>`, `<vector>`, `<Eigen/Sparse>` added where the header needs them,
  `<igl/PI.h>` dropped since `frame_field.h` no longer uses `igl::PI`).

The geolio-side behaviour added on top of upstream is **not** here: the
boundary snapping of open boundaries (`set_snap_boundary`), the alignment of the
computed cross field with hard features and the gauge constraint used when
there is no hard feature all live in [`../miq.h`](../miq.h), which fills the
`hard_features` argument and calls `igl::copyleft::comiso::miq` /
`igl::copyleft::comiso::nrosy`. These files are meant to stay as close to their
upstream origin as the geolio build allows; put geolio-specific logic in the
wrapper.

## Licence

Each file retains its libigl header: Mozilla Public License 2.0 (the rest of
geolio is BSD 3-Clause). Do not strip the copyright/MPL headers when editing.
