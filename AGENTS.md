# AGENTS.md

## Role & Boundaries

`bromesh` is a C++20 CPU static library for mesh generation, editing, voxel/isosurface extraction, rigging, skeletal animation, baking, Gaussian splats, and 3D I/O. It is consumed standalone or via `add_subdirectory` (by `bro`, `broflora`, etc.).

- `bromesh_api` (`src/api/`) owns the Bronze JavaScript bindings (`bro.mesh`, `bro.rigging`).
- `bromath` (`bromath::bromath`) is the single required sibling dependency; `bronze`/`brass` provide the JS API and Brass SDF/MIR JIT (`BROMESH_HAS_BRASS_JIT`). Every third-party library and OpenMP is optional.
- `procedural/` is the stateless mesh surface composed by `broflora` and direct consumers.

## Build & Test

Linux / macOS (Ninja):
```bash
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

Windows (MSVC; **use Release**, as Debug builds trigger modal `meshoptimizer` asserts):
```powershell
cmake -B build
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release --output-on-failure
```

- Single test filtering (`tests/test_framework.h`): `./build/tests/bromesh_test --filter=<substr>` or `--list`.
- Test binaries: `bromesh_test` (core C++ suite), `test_mir_mesh_kernels` (when `brass` is present), and `test_mesh_api` (plus CTest `test_mesh_api_gcstress` with `BRONZE_GC_STRESS=1` when `BROMESH_ENABLE_API=ON` and `BRASS_HOST_BACKEND` is set).
- `scripts/coverage.ps1` requires Release + PDBs on Windows (`-DCMAKE_MSVC_DEBUG_INFORMATION_FORMAT=ProgramDatabase`).

## CMake Targets & Options

**Targets:** `bromesh`, `bromesh_api`, `bromesh_test`, `test_mir_mesh_kernels`, `test_mesh_api`.

| Option / Feature | Default | Notes |
|---|---|---|
| `BROMESH_ENABLE_API` | `ON` | Build `bromesh_api` Bronze JS binding and `test_mesh_api`. |
| `BROMESH_TESTS` | `ON` | Build test executables (top-level builds only). |
| `OpenMP` (auto-detected) | Optional | Parallelizes procedural/mesh hot loops; inert/serial when absent. |
| `BROMESH_HAS_BRASS_JIT` | Auto (`TARGET brass`) | Enables Brass SDF JIT (`sdf_compiler`, `mir_sdf_lowering`, `mir_mesh_kernels`). |
| `BROMESH_HAS_*` | Auto per target | `MESHOPTIMIZER`, `PAR_SHAPES`, `GLTF`, `DRACO`, `VHACD`, `XATLAS`, `MANIFOLD`, `OPENFBX`, `OSQP`. |

## Directory Map

| Path | Contents |
|---|---|
| `include/bromesh/` | Public headers (`mesh_data.h`, `gaussian_splat.h`, `api.h`, plus subsystem dirs mirroring `src/`) |
| `src/isosurface/`, `src/isosurface/jit/` | Marching cubes, surface nets, dual contouring, transvoxel, `SdfGraph` JIT (interval pruning, auto-diff, `mir_mesh_kernels`, SPIR-V/PTX/MSL) |
| `src/voxel/` | Greedy meshing, `VoxelChunk`, GPU-ready `VoxelDag` (octree/brick DAG + voxelizer) |
| `src/primitives/`, `src/manipulation/` | Primitives, `par_shapes`, `PolyMesh`, `lathe`, sweep/bezier sweep, polygon triangulation, normals, simplify, remesh, repair, skin, splat ops |
| `src/analysis/`, `src/uv/`, `src/optimization/`, `src/csg/`, `src/reconstruction/` | BVH, raycast, `generateSDF`, baking, convex hull/V-HACD, UV unwrap/metrics, `meshoptimizer` passes, manifold CSG, point-cloud reconstruction |
| `src/rigging/`, `src/animation/` | Landmarks, `RigSpec` (`data/rig_specs/`), `autoRig` (bone heat / BBW / voxel-bind), pose/IK/retarget/locomotion |
| `src/procedural/` | Leaf cards, `leaf_clumps`, `leaf_scatter`, space colonization, branches, L-systems, obstacle fields |
| `src/io/` | OBJ, STL, PLY, glTF/GLB, Draco, FBX (read), VOX (read), 3DGS `splat_ply` |
| `src/api/` | Bronze JS binding (`bromesh_api`) |
| `third_party/` | Vendored `draco`, `par_shapes`, and `tinygltf`/`vhacd` impl stubs (other third-party libs fetched via `bro_dependency`) |
| `tests/` | `test_framework.h`, `bromesh_test` TUs, `test_mir_mesh_kernels.cpp`, `test_mesh_api*.cpp` |

## Load-Bearing Invariants

- **SoA `MeshData` & render-ready `GaussianSplatCloud`:** Keep all vertex/splat streams as flat parallel `std::vector<float>` arrays for zero-copy GPU upload and JS TypedArray transfer; never introduce AoS vertex structs. `GaussianSplatCloud` is always render-ready in memory (linear scales, `[0,1]` opacity, normalized `xyzw` quaternions, coefficient-interleaved SH); keep log/logit encoding confined to `io/splat_ply`.
- **Math & skeleton layout:** Column-major 4x4 matrices (`float[16]`), `xyzw` quaternions, 10-float-per-bone pose stride (`T3 + R4 + S3`). Keep `Skeleton` bones topologically ordered (parents before children) and preserve `rootTransform` handling.
- **Graceful `BROMESH_HAS_*` no-ops:** Every optional third-party dependency must compile to a working no-op (returning empty `MeshData` or `false`) when its `BROMESH_HAS_*` macro is undefined. Never add a hard third-party dependency.
- **glTF sandbox:** Keep `TINYGLTF_NO_EXTERNAL_IMAGE` enabled: decode embedded images into `GltfScene::images` only, never read external image files from disk.
- **Ecosystem rules:** Keep every source file strictly `< 1,000` lines. Edit sibling repos in `../<name>`, never under `build/_deps/`. Dependencies resolve via `cmake/bro_deps.cmake` (siblings track `main`; third-party deps stay pinned to exact commits).
