# Mixed-integer quadrangulation

Use [mixed_integer_quadrangulation.h](mixed_integer_quadrangulation.h) for the
public solver. [miq_surface.h](miq_surface.h) defines the shared triangle cache.
The older `miq.h` and `nrosy.h` includes remain available for compatibility.

## Backend provenance

The parameterization and N-RoSy implementations are adaptations of the `copyleft/comiso` module of
[libigl](https://github.com/libigl/libigl), the library they carry their MPL 2.0
headers from. They are vendored instead of being consumed from an installed
libigl because libigl **removed the whole module** from its `main` branch on
2024-04-29 (commit `6e32964a`, "Fix CI Build: avoid test on windows, remove
Comiso module, specific xcode on github (#2384)"); the last release that still
contains it is **v2.5.0** (2023-09-26), and the last revision before that
clean-up of the MIQ code itself is `75d60e40` (2018-10-24).

| File | Upstream path | Contents |
|------|---------------|----------|
| `miq_parameterization.h`, `miq_parameterization.cpp` | `include/igl/copyleft/comiso/miq.{h,cpp}` | Mixed-integer quadrangulation (Bommes, Zimmer, Kobbelt, SIGGRAPH 2009): seam extraction from the singularities, Poisson solve for the parametrization, mixed-integer rounding and stiffening. Based on Nico Pietroni's reference implementation. |
| `nrosy_field.h`, `nrosy_field.cpp` | `include/igl/copyleft/comiso/nrosy.{h,cpp}` | N-RoSy field interpolation from a sparse set of face constraints, solved with CoMISo. Gives the 4-RoSy cross field consumed by `miq`. |

Per-file copyright notices are the libigl ones (MIQ: Daniele Panozzo, Olga
Diamanti, Kevin Walliman; N-RoSy: Daniele Panozzo, 2014).

## Relationship with upstream

The original copies predate the 2018 MIQ clean-up (`75d60e40`). For historical
comparisons use `75d60e40^` or an earlier revision. Geolio refactored both
implementations after import.

The files were imported into geolio with commit `9a26988` ("feat: mixed integer
quadrangulation (#35)") and moved to `details/` by `e75773b` ("refactor: MIQ
function to a class that is easier to extend").

## Local implementation

The public MIQ entry point still binds a mesh and a corner UV attribute. The
mesh must remain fixed. `geolio::miq::Surface` reads positions and corners
directly and caches signed adjacency, edge numbering and normals once. The
cache also works on unconnected facet adjacency without modifying the mesh.
Cut copies are represented only by indices.

- `Geolio::NRosy` exposes `geolio::NRosyField` in `nrosy_field.h`. Each connected
  component needs a constraint. The default is fourfold symmetry with CoMISo
  multiple rounding. Vertex indices are optional. Fixed-edge jumps now use
  the requested degree, which preserves the original fourfold convention.
- `Geolio::CrossFieldMatching` exposes `geolio::CrossFieldMatching::compute`
  in `cross_field_matching.h`. It takes the same surface and two XYZ
  matrices with one row per face. It needs no UV attribute or CoMISo.
- `Geolio::MIQ` assembles the weighted triangle stiffness and both right-hand
  sides directly into the solver buffers. For basis gradients g_i, the local
  entry is area times stiffness times dot(g_i, g_j). The UV variables are
  interleaved and the second right-hand side is negated. XYZ contributions
  accumulate in the previous sparse product order. Each hard edge contributes
  two nonzeros. Stiffening retains the historical fixed increment cap of 5.

The surface and matching code follow the conventions checked against [libigl b41f1944](https://github.com/libigl/libigl/tree/b41f1944a703653ae0da81e6588650ba14c270ea). In particular, edge indices follow sorted endpoint pairs, a corner starts its outgoing edge, and combing traverses faces breadth first. The cut graph prunes leaves with a queue. Cut vertices follow face and corner order.

See the [offline reference](../../../tests/data/miq_reference/README.md) for regeneration and coverage. Neither the normal build nor the test suite requires libigl.

## Licence

The adapted parameterization and N-RoSy files retain their original copyright notices and Mozilla Public License 2.0 headers.
