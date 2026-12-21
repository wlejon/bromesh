# bromesh Reference

Complete catalog of algorithms, data layouts, I/O formats, and third-party dependencies in `bromesh`. For worked C++ code examples of every subsystem, see the [usage cookbook](usage.md).

## Core Data Structures

- **`bromesh::MeshData`** (`include/bromesh/mesh_data.h`): flat struct with separate position, normal, UV, color, tangent, and index arrays ready for GPU upload or TypedArray transfer. Produced and consumed by all mesh algorithms.
- **`bromesh::GaussianSplatCloud`**: SoA layout mirroring `MeshData` with positions, scales, rotations, opacities, and spherical harmonics (degrees 0-3).

## Algorithm & Format Catalog

### Generation & Surface Extraction

| Category | Algorithms |
|---|---|
| **Isosurface** | Marching cubes, surface nets, dual contouring (QEF), transvoxel (chunk-snapped LOD); `SdfGraph` Brass JIT (`isosurface/jit/`) with macro-block interval pruning, forward-mode symbolic auto-diff contact queries, `mir_mesh_kernels` (CPU SIMD + Vulkan compute SDF grid and vertex transform kernels), and SPIR-V / PTX / Metal MSL codegen |
| **Voxel** | Greedy meshing with palette colors, `VoxelChunk`, and GPU-ready `VoxelDag` (`voxel/voxel_dag.h`: 2x2x2 octree DAG with 4x4x4 bricks, cyclic animation clips, and mesh/SDF voxelization) |
| **Primitives** | Box, sphere, cylinder, capsule, plane, torus, heightmap grid; parametric: geodesic sphere, Platonic solids, cone, disc, rock, blob (rock + scale + translate) |
| **Sweep / extrusion / lathe** | Sweep a 2D profile along a 3D path (parallel-transport frames, per-ring scale/twist, mitered joints), circular `tube`, cubic-bézier sweep, `lathe` surfaces of revolution (`manipulation/lathe.h`), and 2D/planar-3D polygon triangulation (with holes, via manifold) |
| **Procedural** | Foliage cards (leaf/petal, flower, blade strip), space-colonization branch trees + pipe-model thickening, L-system turtle geometry, branch-driven `leaf_scatter`, deterministic multi-lobe `leaf_clumps` (`procedural/leaf_clumps.h`, hash-matched to GPU scatter), obstacle/capsule fields (the surface `broflora` composes) |
| **Reconstruction** | Point cloud to mesh via implicit surface estimation + marching cubes |

### Editing, Processing & Optimization

| Category | Algorithms |
|---|---|
| **Edit mesh** | `PolyMesh` half-edge adjacency over N-gon faces: extrude/translate face, split/flip/collapse edge, group merge to N-gons, tessellation, validation, compaction; backs isotropic remeshing |
| **Subdivision** | Loop, Catmull-Clark, midpoint (iterative, arbitrary depth) |
| **Smoothing** | Laplacian, Taubin (shrinkage-free) |
| **Remeshing** | Isotropic remeshing (edge split/collapse/flip + tangential relaxation) |
| **Manipulation** | Smooth/flat normals, tangents, simplify (quadric error + attribute-aware), target triangle count decimation, LOD chain, weld, split components, merge, repair (degenerate/duplicate removal, hole filling), translate/rotate/scale/mirror/center/transform, shrinkwrap (nearest / normal-project / axis-project) |
| **Boolean / CSG** | Union, difference, intersection, plane splitting (manifold) |
| **UV** | Box, planar (XY/XZ/YZ), cylindrical, spherical projection; automatic unwrapping and atlas packing (xatlas); quality metrics (L2 stretch, area/angle distortion, packing efficiency) |
| **Optimization** | Vertex cache, vertex fetch, overdraw, meshlet generation, spatial sorting, shadow index buffer, mesh encoding/compression, triangle strips, progressive mesh (continuous LOD with serialization) |

### Rigging, Skinning & Animation

| Category | Algorithms |
|---|---|
| **Skinning** | Apply bone transforms (4 weights/vertex), morph target blending, weight normalization, closest-point skin weight transfer between meshes |
| **Rigging** | One-call auto-rig from landmarks + `RigSpec` (bundled humanoid/quadruped/hexapod/octopod specs, JSON load/save); geometric landmark detection; skeleton fitting; skin weighting via bone heat, bounded biharmonic weights (BBW, OSQP), or voxel-bind; Laplacian weight smoothing; skin validation |
| **Animation** | Pose evaluation (bind/animation/two-way and N-way weighted blend with bone masks), world & skinning matrix composition, socket resolution, two-bone IK, FABRIK, look-at IK, name-based animation retargeting (Rigify/Mixamo), procedural locomotion cycles (biped/quadruped/hexapod/octopod gaits) |

### Analysis, Queries, Baking & Splats

| Category | Algorithms |
|---|---|
| **Analysis** | Bounding box, manifold check, volume, surface area, triangle areas, convex decomposition (V-HACD), convex hull, surface sampling, self-intersection detection, and `generateSDF` (`analysis/sdf.h`: BVH + ray-parity closed-mesh signed distance field volume) |
| **Queries** | Raycast (closest/all/test), closest point on surface, mesh-mesh intersection test |
| **Baking** | Ambient occlusion, mean curvature, thickness (to vertex colors or UV-space textures); world-space normal maps, position maps; high-poly → low-poly transfer of tangent-space normals and AO |
| **Gaussian splats** | `GaussianSplatCloud` (SoA positions/scales/rotations/opacities/SH, degrees 0-3), 3DGS `.ply` read/write with activation on load and inverse on save, affine transform/translate/scale, opacity/crop/scale filtering, heterogeneous cloud merging, mesh surface to splats |
| **I/O** | OBJ read/write, STL read/write, PLY read/write, glTF/GLB read/write (meshes, skins, skeletons, animations, materials, embedded images), Draco decode/encode, FBX read, MagicaVoxel VOX read, 3DGS splat PLY read/write |

## Dependencies & Build Details

Every dependency is declared with `bro_dependency()` (`cmake/bro_deps.cmake`) or vendored under `third_party/`. Resolution checks an existing CMake target first, then a sibling working tree (`../bromath`, `../bronze`, …), then fetches at configure time (`-DFETCHCONTENT_SOURCE_DIR_<NAME>=<path>` overrides any path).

- **[bromath](https://github.com/wlejon/bromath)**: the single required sibling library (header-only Vec/Quat/Mat, AABB, curves, easing, `SpatialHash3D`).
- **[bronze](https://github.com/wlejon/bronze) & [brass](https://github.com/wlejon/brass)**: compiled inside `bromesh`'s build tree so the JavaScript binding matches the host's bronze ABI; `brass` also JIT-compiles `SdfGraph` and `mir_mesh_kernels` (`BROMESH_HAS_BRASS_JIT`). Pass `-DBROMESH_ENABLE_API=OFF` to skip the binding itself, or `-DBROMESH_TESTS=OFF` to skip building tests in standalone builds.
- **OpenMP (optional)**: auto-detected via `find_package(OpenMP QUIET)` to parallelize hot procedural/mesh loops; absent OpenMP, pragmas are ignored and loops run serially.

Third-party libraries (`draco` and `par_shapes` are vendored in tree; the rest are fetched at pinned commits):

| Library | Purpose | License |
|---|---|---|
| [meshoptimizer](https://github.com/zeux/meshoptimizer) | Simplification, vertex cache/fetch/overdraw optimization, encoding, meshlets | MIT |
| [V-HACD](https://github.com/kmammou/v-hacd) | Approximate convex decomposition | BSD-3 |
| [tinygltf](https://github.com/syoyo/tinygltf) | glTF/GLB loading and saving | MIT |
| [par_shapes](https://github.com/prideout/par) | Parametric primitive generation | MIT |
| [xatlas](https://github.com/jpcy/xatlas) | Automatic UV unwrapping and atlas packing | MIT |
| [manifold](https://github.com/elalish/manifold) | Boolean/CSG operations and 2D/3D polygon triangulation | Apache-2.0 |
| [OpenFBX](https://github.com/nem0/OpenFBX) | FBX file loading | MIT |
| [OSQP](https://github.com/osqp/osqp) | Quadratic program solver backing bounded biharmonic weights (BBW) | Apache-2.0 |
| [draco](https://github.com/google/draco) | Mesh compression (decode/encode) | Apache-2.0 |

## JavaScript Binding & CI

- **JS API (`bromesh_api`, `src/api/`)**: exposed in `bro` as `bro.mesh` and `bro.rigging`, documented in `bro`'s [mesh-api.js](https://github.com/wlejon/bro/blob/main/docs/mesh-api.js), [mesh-bvh-api.js](https://github.com/wlejon/bro/blob/main/docs/mesh-bvh-api.js), [mesh-io-api.js](https://github.com/wlejon/bro/blob/main/docs/mesh-io-api.js), [mesh-plants-api.js](https://github.com/wlejon/bro/blob/main/docs/mesh-plants-api.js), and [rigging-api.js](https://github.com/wlejon/bro/blob/main/docs/rigging-api.js).
- **Tests & CI**: `ctest` runs both C++ and JavaScript binding test suites. CI runs on pull requests and manual dispatch across Linux (GCC and Clang), Windows (MSVC), and macOS/arm64, reporting coverage of `include/bromesh/` and `src/`, with [CodeQL](../.github/workflows/codeql.yml) on pull requests, weekly schedule, and manual dispatch.
