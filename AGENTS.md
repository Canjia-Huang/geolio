# Geolio development conventions

Apply these conventions to future changes in this repository, including tests.
Follow the surrounding module's formatting and preserve existing caller contracts.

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

## Diagnostics and verification

- Use `assert` for expected internal invariants. Validate external inputs, output
  bindings, size limits and numerical failures in release builds. Report errors at
  their origin with `LOG::ERROR` or recoverable issues with `LOG::WARN`. Preserve
  the module's failure contract and avoid duplicate logging.
- Add focused tests for mathematical invariants, invalid inputs and output formats.
  Run the affected module's tests and report the configurations actually verified.
  Document non-obvious CMake ordering dependencies next to the relevant statements.
- When asked to commit, use a scoped subject and a concise body recording the
  rationale, important implementation decisions and verification results.
