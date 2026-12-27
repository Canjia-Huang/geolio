# AlgoHexCubeCover integration

Geolio baseline 070c20f. The new integrator adapts [AlgoHex 27cd6e7](https://github.com/cgg-bern/AlgoHex/tree/27cd6e7e8557987f4ae79be6e2de1f92e5da9033/src/AlgoHex).
The existing CubeCover solver retains the gradient fit of M. Nieser, U. Reitebuch and K. Polthier,
[CubeCover – Parameterization of 3D Volumes](https://doi.org/10.1111/j.1467-8659.2011.02014.x),
Computer Graphics Forum 30(5), 1397–1406, 2011, Eqs. (8)–(10).
For upstream field construction see H. Liu and D. Bommes,
[Locally Meshable Frame Fields](https://doi.org/10.1145/3592457), ACM Transactions on Graphics
42(4), Article 112, 1–20, 2023. This integrator consumes a field already sampled on cells.

## Usage

```cpp
// mesh and the bound GEO::Attribute<GEO::vec3> uvw on cell corners outlive both solvers.
geolio::AlgoHexSHFrameField field(mesh);
std::vector<double> frames(field.value_count());
field.compute_frames(frames.data());
geolio::AlgoHexCubeCover cover(mesh, uvw);
cover.align_boundary = true;
cover.target_hex_cells = 10000;
cover.solve(frames);
const auto bad = cover.count_flipped_tets(true);
```

Use the three XYZ axes of a right-handed orthonormal frame as gradient rows.
For a general physical basis B with axes in columns supply G = inverse(B) in row order.
The input field must be finite and orientation preserving. Integration uses F = h inverse(G),
h = 1/scale by default, or h = cbrt(sum V det(G) / target_hex_cells) with a specified count.
The driver in AlgoHex uses 10000 as its default count. Here the count is opt-in for compatibility
with CubeCover scale. Setting it does not change the inherited scale-based gradient error metrics.

## Independent oracle

AlgoHexFrameFitThroughBase uses the same physical cells as [weighted.txt](README.md).
Use Seamless with free boundary, scale 1 and unit weights. Given G1=I and G2=diag(3,1,1),
F1=I and F2=diag(1/3,1,1). With a common tangential slope s and exact other axes,
the unnormalized energy 0.5 sum V ||JF-I||² equals ((s-1)²/6+(s/3-1)²/2)/2.
Differentiation gives s=3/2 and minimum 1/12. To regenerate every expected corner,
subtract vertex 0 and multiply x by 1.5, leaving y and z unchanged.
Tests compare both RMS and maximum XYZ distance at 1e-12 for this small double system.

Checked separately by compiling the original FrameFittingElement3D scalar methods with Eigen
(excluding the unrelated TinyAD exponential element). For each cell pass its 3x4 physical vertex
columns, F and alpha=1 to constants_from_tetrahedron_and_frame, then pass the 12 coordinates
grouped by output axis to eval_f. Summed energies at s = 0, 1, 1.5, 2 and 2.5 were
1/3, 1/9, 1/12, 1/9 and 7/36 respectively. Only the element energy was run upstream.

## Differences and limits

- Reuse Geolio matching, tree gaps, boundary modes and elimination. Supply directed UVW
  matchings to preserve external field topology. No mesh edits or feature detection.
- Check positive physical-to-parameter determinants regardless of physical vertex order.
  Regular interior links have target 4. Provide absolute quarter-turn targets for other
  links. Upstream edge valence offsets must first be added to 4 (interior) or 2 (boundary).
  Skip links touching invalid cells. The angle tolerance is 0.1 quarter turns.
- Match the alpha=1 quadratic element. Increase weights for nonpositive cells on retries.
  For remaining defects use the shifted symmetric Dirichlet energy from DeformationElements3D.cc.
  Sparse preconditioned descent and backtracking replace TinyAD projected Newton.
  Retain the lexicographically best pair of bad cell and edge counts.
- Integer modes project the continuous candidate using Geolio rounding. Rounding may undo
  repairs. Warnings indicate defects, while numerical/validation exceptions preserve old UVW.
  QGP3D paths are reserved and explicitly rejected. Future integration should add affine
  path equalities before the constrained distortion solve. See H. Brückler, D. Bommes and M. Campen,
  [Volume Parametrization Quantization for Hexahedral Meshing](https://doi.org/10.1145/3528223.3530123),
  ACM Transactions on Graphics 41(4), Article 60, 2022, Fig. 2.
- No guarantee of global injectivity, exact hex count or successful mesh extraction.
