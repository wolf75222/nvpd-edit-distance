# Build

Requires CMake ≥ 3.22, a C compiler, a C++20 compiler with OpenMP, and Python 3 for the data and tree scripts.

## Dependencies

Debian / Ubuntu:

```bash
sudo apt update
sudo apt install git build-essential cmake python3
```

macOS (Homebrew). Apple Clang has no OpenMP, so select GCC before configuring. Adjust the suffix to the installed version:

```bash
brew install git cmake gcc python
export CC=gcc-16 CXX=g++-16
```

## Compile and test

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

Add `-DCHPS_WARNINGS_AS_ERRORS=ON` to check the project sources strictly. CI enables it for C, C++ and the OpenMP, MPI and Kokkos backends.

## Third-party libraries

CMake downloads Edlib and WFA2-lib on first configure and checks their SHA-256. To build offline, put the archives in `deps/edlib.tar.gz` and `deps/wfa2.tar.gz`. Revisions and hashes are in [CMakeLists.txt](../CMakeLists.txt).

## Optional backends

| Option | Adds |
|:--|:--|
| `-DCHPS_CUDA=ON` | `nvpd-cuda*` solvers and `editdist-route`. Add `-DCMAKE_CUDA_ARCHITECTURES=90` on GH200. |
| `-DCHPS_KOKKOS=ON` | `nvpd-kokkos` (Kokkos ≥ 4) and `--workers kokkos` for MPI. |
| `-DCHPS_MPI=ON` | `editdist-mpi`. |
| `-DCHPS_QUICKED=ON` | `editdist-quicked`, scores checked against Edlib. |

See [Algorithms](algorithms.md) for what each solver does.
