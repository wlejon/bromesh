# bromesh

[![CI](https://github.com/wlejon/bromesh/actions/workflows/ci.yml/badge.svg)](https://github.com/wlejon/bromesh/actions/workflows/ci.yml)
[![CodeQL](https://github.com/wlejon/bromesh/actions/workflows/codeql.yml/badge.svg)](https://github.com/wlejon/bromesh/actions/workflows/codeql.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A C++20 static library for CPU mesh generation, editing, rigging, animation, baking, Gaussian splats, and 3D I/O — built for game engines, tools, and procedural pipelines.

`bromesh` is part of the [bro ecosystem](https://github.com/wlejon/bro/blob/main/docs/ecosystem.md): [bro](https://github.com/wlejon/bro) exposes it as `bro.mesh` and `bro.rigging` via `src/api/` (`bromesh_api`), and [broflora](https://github.com/wlejon/broflora) builds plant geometry on top of it.

It depends on [bromath](https://github.com/wlejon/bromath), plus [bronze](https://github.com/wlejon/bronze) and [brass](https://github.com/wlejon/brass) for the JS binding and JIT-compiled SDF graphs. All core mesh algorithms run on the CPU on Windows, Linux, and macOS (with optional Brass MIR GPU kernel codegen and Vulkan compute dispatch for SDF grids and vertex transforms).

## Quick Start

```cpp
#include "bromesh/primitives/primitives.h"
#include "bromesh/manipulation/normals.h"
#include "bromesh/manipulation/simplify.h"
#include "bromesh/uv/projection.h"
#include "bromesh/optimization/optimize.h"
#include "bromesh/io/gltf.h"

// Generate a sphere, simplify it, add UVs, optimize, and save
auto mesh = bromesh::sphere(2.0f, 32, 24);
mesh = bromesh::simplify(mesh, 0.5f);
bromesh::computeNormals(mesh);
bromesh::projectUVs(mesh, bromesh::ProjectionType::Spherical);
bromesh::optimizeVertexCache(mesh);
bromesh::optimizeVertexFetch(mesh);
bromesh::saveGLTF(mesh, "sphere.glb");
```

All mesh algorithms operate on `bromesh::MeshData` (flat position, normal, UV, color, tangent, and index arrays ready for GPU upload or TypedArray transfer), mirrored by `GaussianSplatCloud` for splats.

## Highlights

- **Generation & extraction**: primitives, `lathe` surfaces of revolution, sweeps/tubes/triangulation, voxel greedy meshing & GPU-ready `VoxelDag`, procedural foliage/clumps/branches, point-cloud reconstruction, and marching cubes / surface nets / dual contouring / transvoxel isosurfaces.
- **Editing & geometry processing**: `PolyMesh` half-edge N-gon editing, Loop/Catmull-Clark/midpoint subdivision, Laplacian/Taubin smoothing, isotropic remeshing, quadric simplification, shrinkwrap, and manifold CSG booleans.
- **UVs, optimization & baking**: projections, `xatlas` unwrapping/packing, `meshoptimizer` cache/fetch/overdraw/meshlets/progressive LOD, and vertex/texture baking (AO, curvature, thickness, normal/position maps, high→low transfer).
- **Rigging, skinning & animation**: auto-rigging (bone heat, BBW/OSQP, voxel-bind), morph targets, weight transfer, pose blending, two-bone/FABRIK/look-at IK, Rigify/Mixamo retargeting, and procedural gaits.
- **Analysis, queries & splats**: raycasting, closest point, mesh intersection, V-HACD convex decomposition, convex hull, and 3DGS `GaussianSplatCloud` filtering/merging/conversion.
- **I/O formats**: OBJ, STL, PLY, glTF/GLB (skins, animations, materials), Draco, FBX (read), MagicaVoxel VOX (read), and 3DGS `.ply`.

## Building & Integration

Requires CMake 3.24+ and a C++20 compiler (MSVC 2022, GCC 12+, Clang 15+). A plain clone works out of the box: dependencies resolve from existing targets, sibling checkouts (`../bromath`, `../bronze`, …), or are fetched at configure time (`-DBROMESH_ENABLE_API=OFF` skips the JS binding).

```bash
git clone https://github.com/wlejon/bromesh.git
cd bromesh
cmake -B build
cmake --build build --config Release
ctest --test-dir build --build-config Release --output-on-failure
```

To consume `bromesh` as a CMake subdirectory (resolve `bromath` first if your project also uses it):

```cmake
add_subdirectory(path/to/bromesh)
target_link_libraries(your_target PRIVATE bromesh)
```

All public headers live under `include/bromesh/`. `ctest` runs both the C++ suite and JS binding tests; CI builds on Linux (GCC/Clang), Windows (MSVC), and macOS/arm64 with coverage and [CodeQL](.github/workflows/codeql.yml).

## Documentation

| Document | Contents |
|---|---|
| [Algorithm & Dependency Reference](docs/reference.md) | Complete 22-category algorithm/format catalog, third-party dependencies, JS API links, and CI |
| [Usage Cookbook](docs/usage.md) | Worked C++ examples for every subsystem |

## License

[MIT](LICENSE)
