# MIQ backend provenance

The miq and nrosy files in this directory are adaptations of the `copyleft/comiso` module of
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

Per-file copyright notices are the libigl ones (MIQ: Daniele Panozzo, Olga
Diamanti, Kevin Walliman; N-RoSy: Daniele Panozzo, 2014).

## Relationship with upstream

The copies come from a libigl snapshot **older than the 2018 MIQ clean-up**
(`75d60e40`): `miq.cpp` still uses the pre-clean-up naming for the seam/system
information, and the documentation comments in `miq.h`/`nrosy.h`
are the pre-Doxygen ones of that period. Later upstream revisions up to v2.5.0
(renamed members, Doxygen comments, `#include` style, ...) were never merged
into this directory. To re-sync or diff a file, compare `miq.*` against libigl at `75d60e40^` (or an earlier revision) rather
than against v2.5.0; `nrosy.*` correspond to the same period but were refactored
more heavily (see below).

The files were imported into geolio with commit `9a26988` ("feat: mixed integer
quadrangulation (#35)") and moved to `details/` by `e75773b` ("refactor: MIQ
function to a class that is easier to extend").

## Local implementation

The solver retains the original CoMISo rounding and stiffening stages. Geolio supplies the gauge constraint and optional boundary alignment. The unused upstream frame field solver was removed. The backend now lives in `geolio::miq`.

`surface.cpp` and `field.cpp` implement the geometry, connectivity, field combing, seam generation, cut indexing and gradient assembly with Eigen. They follow the conventions checked against [libigl b41f1944](https://github.com/libigl/libigl/tree/b41f1944a703653ae0da81e6588650ba14c270ea). In particular, edge indices follow sorted endpoint pairs, a corner starts its outgoing edge, and combing traverses faces breadth first. The cut graph prunes leaves with a queue. Cut vertices follow face and corner order. Gradients are stacked by coordinate and the parameterization uses interleaved UV variables with a negative second right-hand side.

See the [offline reference](../../../../tests/data/miq_reference/README.md) for regeneration and coverage. Neither the normal build nor the test suite requires libigl.

## Licence

The adapted miq and nrosy files retain their original copyright notices and Mozilla Public License 2.0 headers.
