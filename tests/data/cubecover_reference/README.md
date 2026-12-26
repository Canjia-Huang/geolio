# CubeCover integration reference

M. Nieser, U. Reitebuch and K. Polthier,
[CubeCover – Parameterization of 3D Volumes](https://doi.org/10.1111/j.1467-8659.2011.02014.x),
Computer Graphics Forum 30(5), 1397–1406, 2011, Section 3.1, Eqs. (8)–(10).

## Independent solution

Use unit scale, free boundary, identity transition and target gradient rows
I and diag(3,1,1). The shared face forces equal tangential slopes. The volumes
are 1/6 and 1/2, so minimizing (s−1)²/6 + (s−3)²/2 gives s=2.5. The normal
gradients fit exactly. The integrated error is 0.5 and gradient RMS is sqrt(0.75).
Regenerate weighted.txt in this directory without geolio using Python 3.

```sh
python3 - <<'PY' > weighted.txt
v = [(0,0,0),(1,0,0),(0,1,0),(0,0,1),(0,0,-3)]
slope = (1*1+3*3)/(1+3)
for i in (0,1,2,3,0,2,1,4):
    print(format(slope*v[i][0], 'g'), v[i][1], v[i][2])
PY
```

Each row holds UVW in grid units in cell and local corner order. Subtract
the first corner of each chart and keep XYZ order fixed. On macOS arm64
Release with Eigen the maximum and RMS Euclidean distances over eight
corners were below 4.45e-16. The 1e-12 bounds allow for floating-point
variation in this small LDLT solve with unit-scale coordinates.

## Upstream integration

Checked [evouga/CubeCover](https://github.com/evouga/CubeCover/blob/722d2d9a07e7fee98332b010e3456ebe21103976/src/Integration.cpp#L556-L599)
and [the13fools/Mint3D](https://github.com/the13fools/Mint3D/blob/8f4f8aa41662c98f0503bbd5142ebe812c0c5f19/src/CubeCover/Integration.cpp#L556-L599).
Build each integration separately with HAS_COMISO and CoMISo
175e9c3222d6d2717fb112478787d36d68c19766. Construct TetMeshConnectivity
with rows (0,1,2,3) and (0,2,1,4). Pass the stacked 6 by 3 frames and
an empty 0 by 5 assignment matrix to fromFramesAndAssignments. Call
integrate with PT_SEAMLESS, BC_FREE, MS_COMISO and scale 1. Compare
soupValues row 4*t+i after removing the chart translation. Both upstream
results had zero maximum and RMS error.

Both upstream implementations divide volume weights by total volume.
Geolio scales gradient rows by the square root of these weights and
eliminates equalities before solving. It checks integer translations in
GridAutomorphism and IntegerGridMap. The evouga revision adds jump
indices explicitly under PT_SEAMLESS. Mint3D adds them unconditionally.
This example has no independent periods. Geolio uses Seamless and both
upstream solves have zero integer variables. The comparison covers
continuous integration only. Field generation, integer rounding,
singularities and hex extraction lie outside this comparison.
