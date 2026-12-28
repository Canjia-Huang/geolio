# MIQ surface reference

The offline generator uses [libigl b41f1944](https://github.com/libigl/libigl/tree/b41f1944a703653ae0da81e6588650ba14c270ea) and Eigen, without linking Geolio or CoMISo. The input is a closed irregular tetrahedron with each frame aligned to the first oriented edge of its triangle. Run from this directory with the two include paths set to your installations.

```sh
c++ -std=c++20 -I"$EIGEN_INCLUDE_DIR" -I"$LIBIGL_DIR/include" generate.cc -o /tmp/miq_reference
/tmp/miq_reference > surface.txt
```

The fixture stores XYZ vertices, triangles, both input axes, directed quarter turns, interior singular flags, seam flags, both aligned axes, cut vertex count, cut positions, cut triangles, twice the face areas and the dense gradient in X, Y, Z row blocks. All indices are zero-based. The cut order and all discrete results must match exactly. For unit-scale floating-point inputs the maximum absolute error bound of 1e-12 and RMS bound of 1e-13 allow for different normalization and trigonometric implementations.

This reference covers preprocessing and differential operators only. It does not validate CoMISo rounding or the complete parameterization. Normal builds and tests read the text fixture only.
