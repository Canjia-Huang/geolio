# Geolio development conventions

Apply these conventions to future changes in this repository, including tests.
Follow the surrounding module's formatting and preserve existing caller contracts.

## Module boundaries

- When working on a module, keep new code within that module. If adding code
  to another module is necessary, explain why and obtain the user's explicit
  approval before making that addition.

## Solver refactoring

- Preserve numerical results across structural changes. Update header guards,
  includes, callers, Geobox registrations, tests and documentation together.
  Check CMake discovery and search for stale names.
- Share a solver base only for common output semantics and operations. Keep
  distinct methods accessible without running a solver whose output is discarded.

## Mesh data and storage

- Prefer a borrowed `const GEO::Mesh&` and Geogram's existing topology and adjacency.
  Document any connectivity or orientation preconditions. Cache invariant numerical
  quantities when repeated evaluation is expensive.
- For scratch data on a fixed mesh, use local or per-solve `std::vector` and Eigen
  containers. Use typed entries such as `std::vector<Eigen::Matrix4d>` for one
  fixed-size matrix per cell. Keep temporary arrays out of mesh attribute stores.
- Use `GEO::Attribute` for data that must follow topology edits, be shared between
  algorithms through the mesh, or persist with the mesh. Geogram permits attribute
  mutation through a const mesh. Treat that mutation as an observable side effect.
- When a temporary mesh attribute is necessary, combine a descriptive fixed name
  with a unique instance identifier. Avoid collisions and use RAII to destroy only
  attributes owned by that instance, including on exceptions. Preserve caller data.
- Choose the simplest output contract that meets callers' needs. For contiguous
  numerical output with a known size, a single caller-owned buffer can serve both
  vectors and Geogram attributes via `data()`. Avoid container-specific overloads
  that merely forward a pointer. Document capacity, layout, units, ownership and
  empty-input behavior. Check null pointers when output is required. A raw pointer
  cannot validate capacity, so check sizes where the owning container is available.
- Avoid computing unused diagnostics or allocating unnecessary results.

## C++ style and APIs

- Follow existing project-authored code when formatting C++ and tests. Use
  `src/geolio/mesh/mesh_operations.h`, `src/geolio/mesh/tet_operations.cpp` and
  `src/geolio/io/hexex_io.cpp` as references. Prefer these over earlier
  assistant-generated files when the styles differ.
- Indent each scope by four spaces, including namespace bodies. Put the opening
  namespace brace on the next line. Keep opening braces for classes, functions
  and control statements on the same line as the preceding declaration or
  condition. Align access labels with the class declaration.
- For multiline function signatures, break after the opening parenthesis
  and indent each parameter one level, one per line. Avoid aligning parameters
  under the opening parenthesis. In declarations, keep `);` on the last
  parameter line. In definitions, put `) {` on its own line at the parameter
  indentation. Indent the body one level from the function name.
- Use a space after commas and around binary operators. Keep reference and
  pointer markers with the type, as in `const GEO::Mesh& mesh`.

- Use descriptive names and fully qualified types in implementation and test code.
  Avoid local type and namespace abbreviations. Put tests in `geolio::test`.
- Use `GEO::index_t` for nonnegative mesh indices and counts. Use specific sentinels
  such as `GEO::NO_VERTEX`, `GEO::NO_EDGE`, `GEO::NO_FACET` and `GEO::NO_CELL`.
  Use signed types where arithmetic or external APIs require them. Check ranges
  before narrowing or multiplying indices.
- Prefer `const` for read-only values, references and member functions, `constexpr`
  for compile-time constants and `[[nodiscard]]` for results callers should use.
- Keep configurable algorithm settings on the class with documented defaults.
  Keep variant-specific behavior in the corresponding implementation or derived class.
- Write Doxygen comments for classes and functions. Explain parameters, output
  layout, preconditions, lifetimes and exceptions where relevant. Separate logical
  steps with blank lines and explain non-obvious mathematical choices.

## Published methods and reference results

- For paper-based algorithms, give the full citation in the relevant Doxygen
  documentation. Include authors, title, venue, year, volume and issue where
  applicable, article or pages, and DOI or stable link. Identify the equations or
  algorithm steps used when they clarify a numerical choice.
- Distinguish the paper, supplementary examples, software releases and upstream
  implementations. Record the version or commit and explain relevant differences
  in discretization, constraints, normalization, optimization and output location.
  When original code is provided, inspect it and run it on a shared case if possible.
- Add small, independently generated reference fixtures for numerical algorithms.
  Follow `tests/data/sh_reference/README.md` for provenance, inputs, parameters,
  regeneration instructions and error bounds. Keep offline generators separate
  from the normal test build. Never use the solver under test as its own reference.
- Compare equivalent quantities in matching element order, basis and units. Use
  exact comparisons for unchanged deterministic results where feasible. For
  different numerical methods, justify tolerances and check both aggregate and
  worst-element errors. State explicitly when only local formulas, a reconstructed
  objective or a subset of the upstream pipeline could be verified.

## Geobox applications

- Register each distinct method with a descriptive menu name. Keep hover text
  focused on purpose. For published methods use the shared `BaseApplication`
  references section above the mesh selector, with publication links and a short
  note identifying the implemented variant. Keep it visible before selection.
- Match the solver's parameter defaults and valid ranges. Filter compatible meshes
  and prepare missing adjacency or borders on a copy when the source must stay
  unchanged. Attach results to the original mesh on the correct element domain.
  A failed solve must leave the scene intact and show a useful error.
- Test menu registration, parameter paths and output attachment. Use headless
  ImGui tests for panel behavior and distinguish them from visual inspection.

## Directional module

- Use `frame_field` and `FrameField` in solver and application names. Preserve
  published titles verbatim. Keep the Geogram smooth field and the independent
  curvature-weighted principal directions as separate applications.
- Both SH solvers share `SHFrameFieldBase`. Per cell, `compute()` writes nine
  degree-four coefficients in order m = -4,...,4 with norm sqrt(12).
  `compute_frames()` writes three XYZ axes for display and tracing. AlgoHex
  `compute_vertices()` writes unit-norm SH blocks per vertex. Compare frames
  modulo equivalent signed axis permutations.
- Keep curvature metrics based on unscaled magnitudes. Test surface, volume,
  missing-cell fallback and autoscale behavior when changing this path.
- The fixed-mesh AlgoHex solver deliberately defers `split_for_dof`. Retain the
  actionable TODO and one warning per solve when candidates exist. Do not silently
  refine the input or change its indexing.
- For multi-axis streamlines, choose one random valid signed direction per seed.
  Project surface candidates onto the tangent plane before selection. Continue
  along the closest heading across axis permutations and sign changes. Preserve
  the orientation of single-vector fields. Test these properties rather than a
  particular random path.

## Diagnostics and verification

- Use `assert` for expected internal invariants. Validate external inputs, output
  bindings, size limits and numerical failures in release builds. Report errors at
  their origin with `LOG::ERROR` or recoverable issues with `LOG::WARN`. Preserve
  the module's failure contract and avoid duplicate logging. Use `LOG::Fail`
  where an error must be logged and thrown at the same call site.
- Add focused tests for mathematical invariants, invalid inputs and output formats.
  Run the affected module's tests and report the configurations actually verified.
  Document non-obvious CMake ordering dependencies next to the relevant statements.
- After completing and verifying each requested change, automatically commit
  only the relevant files locally. Do not push unless explicitly requested.
  Use a scoped subject and a concise body recording the
  rationale, important implementation decisions and verification results.
