# Independent SH reference fields

The tests only read the five text fixtures. Regeneration is optional and runs outside the build. None of the drivers link geolio. Each row holds nine numbers, in mesh order. Compare SH vectors directly to remove arbitrary octahedral axis ordering and signs. The RMS below is over per-element Euclidean distances, without dividing by nine.

## Deformed cube with six tetrahedra

[Huang, Tong, Wei and Bao, Boundary Aligned Smooth 3D Cross-Frame Field, ACM TOG 30(6), 143, 2011](https://doi.org/10.1145/2024156.2024177). The [Jiong Chen release](http://www.cad.zju.edu.cn/home/hj/11/SH-cross-frame-1607-JiongCHEN.7z) provides the local Fortran energies and derivatives. The global assembly and dense BFGS driver here are independent. These are not outputs of the Linux executable or the authors' original global optimizer.

Using the release's src/cubic_sym_sh.f90 (SHA-256 1d7090e38fb9747452a5d7a5f74e11b0c2ddba209c3b657f0eb2ccb476d2283a), run the following with NumPy and gfortran. On Linux use -shared instead of -dynamiclib and keep the same output name.

```sh
gfortran -O2 -dynamiclib -fPIC cubic_sym_sh.f90 -o chen.dylib
python3 generate_chen.py
```

The driver perturbs two opposite cube corners and minimizes the original ZYZ energies with alignment weight 1000. It uses volume-normalized CR gradient terms for chen_face.txt and normalized neighbor weights for chen_cell.txt. The face solution is averaged and reprojected at cell centers. Odd orders change sign to match the geolio basis. Both outputs have norm sqrt(12). Maximum errors on macOS arm64 Release were 8.13e-7 and 5.16e-7. The 1e-5 maximum and 5e-6 RMS bounds allow for different convergence criteria.

## Rounded grid with 27 vertices and 48 tetrahedra

Build generate_algohex.cc against [AlgoHex 27cd6e7](https://github.com/cgg-bern/AlgoHex/tree/27cd6e7e8557987f4ae79be6e2de1f92e5da9033) with OpenVolumeMesh 3.4 and the bundled OpenNL. Run it in this directory. It calls the upstream constraint generator and vertex solver directly on fixed connectivity, without split_for_dof. There are 26 boundary constraints and no sharp edges at 70 degrees. The penalty is 100.

algohex_0.txt and algohex_8.txt contain the unit vertex SH vectors after initialization and eight local iterations. OpenNL and geolio's reduced CG use different stopping rules and projectors. Observed maximum / RMS errors were 0.02681 / 0.01021 and 0.06098 / 0.02256. Bounds of 0.04 / 0.015 and 0.08 / 0.03 allow for numerical variation. Skipping the eight iterations changes the mean distance by about 0.27, well above these bounds.

## Rotated grid from the 2016 example

[Ray, Sokolov and Lévy, Practical 3D Frame Field Generation, ACM TOG 35(6), 233, 2016](https://doi.org/10.1145/2980179.2982408). Compile the unmodified sources in the 233-0220 supplement and run with the generated input.

```sh
python3 generate_grid.py
c++ -std=c++14 -O2 FF.cpp OpenNL_psm.cpp main.cpp -o original
./original grid.tet
sed 's/[[:space:]]*$//' out.txt > ray_axes.txt
```

Each row holds the three XYZ axes in the text precision of the example. Compare the absolute dot products in both directions to allow signed permutations. The example and AlgoHex use different edge weights and boundary constraints, so this test targets a rotated grid with a common aligned solution. It does not imply agreement on arbitrary meshes.
