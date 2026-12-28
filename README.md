# Geolio

[![Linux CI](https://github.com/Canjia-Huang/geolio/actions/workflows/linux.yml/badge.svg)](https://github.com/Canjia-Huang/geolio/actions/workflows/linux.yml)
[![macOS CI](https://github.com/Canjia-Huang/geolio/actions/workflows/macos.yml/badge.svg)](https://github.com/Canjia-Huang/geolio/actions/workflows/macos.yml)
[![Windows CI](https://github.com/Canjia-Huang/geolio/actions/workflows/windows.yml/badge.svg)](https://github.com/Canjia-Huang/geolio/actions/workflows/windows.yml)
[![Nightly](https://github.com/Canjia-Huang/geolio/actions/workflows/nightly.yml/badge.svg)](https://github.com/Canjia-Huang/geolio/actions/workflows/nightly.yml)

[![Linux Consumer](https://github.com/Canjia-Huang/geolio/actions/workflows/consumer_linux.yml/badge.svg)](https://github.com/Canjia-Huang/geolio/actions/workflows/consumer_linux.yml)
[![macOS Consumer](https://github.com/Canjia-Huang/geolio/actions/workflows/consumer_macos.yml/badge.svg)](https://github.com/Canjia-Huang/geolio/actions/workflows/consumer_macos.yml)
[![Windows Consumer](https://github.com/Canjia-Huang/geolio/actions/workflows/consumer_windows.yml/badge.svg)](https://github.com/Canjia-Huang/geolio/actions/workflows/consumer_windows.yml)
[![Consumer Nightly](https://github.com/Canjia-Huang/geolio/actions/workflows/consumer_nightly.yml/badge.svg)](https://github.com/Canjia-Huang/geolio/actions/workflows/consumer_nightly.yml)

Geolio is a C++20 library for mesh processing.

## Dependencies

- [Geogram](https://github.com/BrunoLevy/geogram) — CMake uses `find_package(Geogram)`. If needed, set `-DGEOGRAM_DIR=...` or the `GEOGRAM_DIR` environment variable to the Geogram source directory.
- [Eigen3](https://eigen.tuxfamily.org) — CMake uses `find_package(Eigen3)`. If needed, set `-DEigen3_DIR=...` to the directory containing `Eigen3Config.cmake`.

## Building

Use CMake 3.30 or later.

```bash
git clone --recurse-submodules https://github.com/Canjia-Huang/geolio.git
cd geolio
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
```

| Option | Default | Description |
| --- | --- | --- |
| `GEOLIO_BUILD_TESTS` | `ON` (standalone only) | Build tests |
| `GEOLIO_ENABLE_COMISO` | `ON` | Fetch CoMISo and build N-RoSy and MIQ. On Linux, CoMISo requires BLAS (`libblas-dev` on Ubuntu). macOS uses Accelerate. Windows needs no BLAS package. |
| `GEOLIO_ENABLE_LBFGS_LITE` | `OFF` | Fetch and enable LBFGS-Lite |

## Using Geolio as a submodule

```bash
git submodule add https://github.com/Canjia-Huang/geolio.git third_party/geolio
git submodule update --init --recursive
```

Set any Geolio options before `add_subdirectory`.

```cmake
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
add_subdirectory(third_party/geolio)
add_executable(my_app main.cpp)
target_link_libraries(my_app PRIVATE Geolio::geolio)
```

## License

BSD 3-Clause — see [LICENSE](LICENSE).
