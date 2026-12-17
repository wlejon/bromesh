#include "test_framework.h"

#include "bromesh/analysis/bbox.h"
#include "bromesh/analysis/bvh.h"
#include "bromesh/analysis/raycast.h"
#include "bromesh/analysis/sdf.h"
#include "bromesh/csg/boolean.h"
#include "bromesh/io/draco.h"
#include "bromesh/io/fbx.h"
#include "bromesh/io/gltf.h"
#include "bromesh/io/obj.h"
#include "bromesh/io/ply.h"
#include "bromesh/io/stl.h"
#include "bromesh/io/vox.h"
#include "bromesh/manipulation/normals.h"
#include "bromesh/manipulation/remesh.h"
#include "bromesh/manipulation/repair.h"
#include "bromesh/manipulation/simplify.h"
#include "bromesh/manipulation/smooth.h"
#include "bromesh/manipulation/split_components.h"
#include "bromesh/manipulation/subdivide.h"
#include "bromesh/manipulation/weld.h"
#include "bromesh/primitives/primitives.h"
#include "bromesh/voxel/voxel_dag.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

using namespace bromesh;

namespace {

std::string writeTempFile(const std::string& name, const std::string& content) {
    auto p = std::filesystem::temp_directory_path() / ("bromesh_hardening_" + name);
    std::ofstream f(p, std::ios::binary | std::ios::trunc);
    f.write(content.data(), static_cast<std::streamsize>(content.size()));
    return p.string();
}

MeshData makeAdversarialMesh() {
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const float inf = std::numeric_limits<float>::infinity();
    MeshData m;
    // 5 vertices: normal triangle + NaN + Inf + huge coords
    m.positions = {
        0.0f, 0.0f, 0.0f,
        1.0f, 0.0f, 0.0f,
        0.0f, 1.0f, 0.0f,
        nan,  inf, -inf,
        1e30f, -1e30f, 1e30f
    };
    m.uvs = {0,0, 1,0, 0,1, nan,inf, 0,0};
    m.colors = {1,0,0,1, nan,inf,-1,2, 0,1,0,1, 0,0,1,1, 1,1,1,1};
    // Valid triangle + degenerate zero-area + NaN triangle + OOB indices + trailing partial index
    m.indices = {
        0, 1, 2,
        0, 0, 1,
        0, 1, 3,
        0, 4, 999999u,
        UINT32_MAX, 1, 2,
        1 // trailing non-multiple-of-3
    };
    return m;
}

} // namespace

TEST(hardening_oob_nan_mesh_ops) {
    MeshData bad = makeAdversarialMesh();

    // Weld: OOB, trailing index, NaN/Inf epsilon
    MeshData w1 = weldVertices(bad, 1e-4f);
    MeshData w2 = weldVertices(bad, std::numeric_limits<float>::quiet_NaN());
    MeshData w3 = weldVertices(bad, std::numeric_limits<float>::infinity());
    ASSERT(w1.triangleCount() <= bad.triangleCount(), "weld drops invalid tris");
    (void)w2; (void)w3;

    // Normals & tangents: OOB indices and missing normals on computeTangents
    MeshData nCopy = bad;
    computeNormals(nCopy);
    ASSERT(nCopy.normals.size() == nCopy.vertexCount() * 3, "computeNormals survives OOB");
    MeshData flat = computeFlatNormals(bad);
    ASSERT(flat.indices.size() == bad.triangleCount() * 3, "computeFlatNormals survives OOB");
    MeshData crease = computeCreaseNormals(bad, 45.0f);
    (void)crease;
    auto emptyTan = computeTangents(bad); // no normals yet
    ASSERT(emptyTan.empty(), "computeTangents rejects mesh without normals");
    auto tan = computeTangents(nCopy);
    ASSERT(tan.size() == nCopy.vertexCount() * 4, "computeTangents survives OOB");

    // Repair: degenerate, duplicate, fillHoles with OOB / NaN / negative maxEdges
    MeshData degen = removeDegenerateTriangles(bad, 1e-6f);
    ASSERT(degen.triangleCount() == 1, "removeDegenerateTriangles keeps only valid non-NaN tri");
    MeshData dedup = removeDuplicateTriangles(bad);
    (void)dedup;
    MeshData filled1 = fillHoles(bad, -5);
    MeshData filled2 = fillHoles(bad, 16);
    (void)filled1; (void)filled2;

    // Smooth & split components
    MeshData sm = bad;
    smoothLaplacian(sm, 0.5f, 3);
    smoothLaplacian(sm, std::numeric_limits<float>::quiet_NaN(), 5);
    smoothTaubin(sm, 0.5f, -0.53f, 3);
    auto comps = splitConnectedComponents(bad);
    ASSERT(!comps.empty(), "splitConnectedComponents survives OOB");
}

TEST(hardening_simplify_subdivide_remesh) {
    MeshData bad = makeAdversarialMesh();
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const float inf = std::numeric_limits<float>::infinity();

    // Simplify with OOB indices, NaN/Inf/negative ratio & error, bad LOD chain
    MeshData s1 = simplify(bad, 0.5f, 0.01f);
    MeshData s2 = simplify(bad, nan, nan);
    MeshData s3 = simplify(bad, -10.0f, -1.0f);
    MeshData s4 = simplify(bad, inf, inf);
    (void)s1; (void)s2; (void)s3; (void)s4;
    auto lodBad = generateLODChain(bad, nullptr, -3);
    ASSERT(lodBad.empty(), "generateLODChain rejects null/negative count");

    // Extreme subdivision iterations must stay bounded and never OOM
    MeshData b = box(1.0f, 1.0f, 1.0f);
    MeshData subM = subdivideMidpoint(bad, 2);
    MeshData subL = subdivideLoop(bad, 2);
    MeshData subC = subdivideCatmullClark(bad, 2);
    (void)subM; (void)subL; (void)subC;
    MeshData subCap = subdivideMidpoint(b, 100);
    ASSERT(subCap.triangleCount() <= 2u * 1024u * 1024u, "subdivision capped");

    // Zero-area mesh & extreme tiny edge length in remeshIsotropic
    MeshData zeroArea;
    zeroArea.positions = {0,0,0, 0,0,0, 0,0,0};
    zeroArea.indices = {0, 1, 2};
    MeshData r0 = remeshIsotropic(zeroArea, 0.0f, 5);
    (void)r0;
    MeshData rBad = remeshIsotropic(bad, nan, 5);
    (void)rBad;
}

TEST(hardening_bvh_raycast_sdf_csg) {
    MeshData bad = makeAdversarialMesh();
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const float inf = std::numeric_limits<float>::infinity();

    // isManifold & computeVolume on adversarial / empty / non-manifold meshes
    ASSERT(!isManifold(bad), "adversarial mesh not manifold");
    ASSERT(!isManifold(MeshData{}), "empty mesh not manifold");
    MeshData partialIdx;
    partialIdx.positions = {0,0,0, 1,0,0, 0,1,0};
    partialIdx.indices = {0, 1};
    ASSERT(!isManifold(partialIdx), "partial-index mesh not manifold");
    ASSERT(computeVolume(bad) == 0.0f, "adversarial volume is 0");

    // BVH build & queries with NaN/Inf/OOB triangles and NaN rays
    MeshBVH bvh = MeshBVH::build(bad);
    ASSERT(!bvh.empty(), "BVH skips invalid tris and indexes valid ones");
    float orig[3] = {0.2f, 0.2f, 1.0f};
    float dir[3] = {0.0f, 0.0f, -1.0f};
    float nanVec[3] = {nan, 0.0f, inf};
    RayHit h1 = bvh.raycast(bad, orig, dir);
    ASSERT(h1.hit, "BVH hits valid triangle");
    RayHit hNan = bvh.raycast(bad, nanVec, dir);
    ASSERT(!hNan.hit, "BVH rejects NaN ray");
    ASSERT(!bvh.raycastTest(bad, orig, nanVec), "BVH raycastTest rejects NaN dir");
    RayHit cpNan = bvh.closestPoint(bad, nanVec);
    ASSERT(!cpNan.hit, "BVH closestPoint rejects NaN point");
    RayHit cpOk = bvh.closestPoint(bad, orig);
    ASSERT(cpOk.hit && std::isfinite(cpOk.distance), "BVH closestPoint finite");

    // Brute-force raycast with OOB / NaN / zero-area triangle
    RayHit bf1 = raycast(bad, orig, dir);
    ASSERT(bf1.hit, "brute-force raycast hits valid tri");
    ASSERT(!raycast(bad, nanVec, dir).hit, "brute-force raycast rejects NaN");
    ASSERT(!raycastTest(bad, orig, nanVec), "brute-force raycastTest rejects NaN");
    MeshData degenTri;
    degenTri.positions = {0,0,0, 0,0,0, 0,0,0};
    degenTri.indices = {0, 1, 2};
    RayHit cpDegen = closestPoint(degenTri, orig);
    ASSERT(cpDegen.hit && std::isfinite(cpDegen.distance), "closestPoint handles zero-area tri");

    // SDF with huge dims / negative dims / NaN mesh / NaN padding
    SDFVolume vHuge = generateSDF(bad, 10000, 10000, 10000);
    ASSERT(vHuge.field.empty(), "SDF rejects overflow voxel dimensions");
    SDFVolume vNeg = generateSDF(bad, -4, 4, 4);
    ASSERT(vNeg.field.empty(), "SDF rejects negative dims");
    SDFOptions opts;
    opts.padding = nan;
    SDFVolume vBad = generateSDF(bad, 4, 4, 4, opts);
    ASSERT(vBad.field.size() == 64, "SDF handles NaN mesh gracefully");

    // CSG boolean & splitByPlane on NaN/OOB/zero-normal inputs
    MeshData b = box(1.0f, 1.0f, 1.0f);
    MeshData bRes = booleanUnion(bad, b);
    ASSERT(bRes.empty(), "boolean rejects NaN/OOB mesh");
    auto spNan = splitByPlane(b, nan, 1.0f, 0.0f, 0.0f);
    ASSERT(spNan.first.empty() && spNan.second.empty(), "splitByPlane rejects NaN normal");
    auto spZero = splitByPlane(b, 0.0f, 0.0f, 0.0f, 0.0f);
    ASSERT(spZero.first.empty() && spZero.second.empty(), "splitByPlane rejects zero normal");
}

TEST(hardening_malformed_loaders) {
    // Malformed OBJ: INT_MIN face indices, NaN/Inf vertices, OOB face indices
    std::string objPath = writeTempFile("bad.obj",
        "v nan inf -inf\n"
        "v 0 0 0\n"
        "v 1 0 0\n"
        "v 0 1 0\n"
        "vn nan nan nan\n"
        "vt inf -inf\n"
        "f -2147483648/-2147483648/-2147483648 0/0/0 99999/99999/99999\n"
        "f 2 3 4\n");
    MeshData obj = loadOBJ(objPath);
    ASSERT(obj.triangleCount() >= 1, "OBJ survives INT_MIN/NaN and loads valid tri");
    for (float p : obj.positions) ASSERT(std::isfinite(p), "OBJ sanitizes non-finite positions");
    std::filesystem::remove(objPath);

    // Malformed ASCII FBX with FBXHeaderExtension but missing FBXVersion (OpenFBX null deref guard)
    std::string fbxPath = writeTempFile("bad_ascii.fbx", "FBXHeaderExtension:  {\n}\n");
    auto fbxMeshes = loadFBX(fbxPath);
    ASSERT(fbxMeshes.empty(), "ASCII FBX without FBXVersion rejected cleanly");
    std::filesystem::remove(fbxPath);

    // Malformed binary FBX truncated header / garbage
    std::string binFbxPath = writeTempFile("bad_bin.fbx",
        std::string("Kaydara FBX Binary  \0\x1a\0\x94\x1d\0\0\xff\xff", 29));
    ASSERT(loadFBX(binFbxPath).empty(), "truncated binary FBX rejected");
    std::filesystem::remove(binFbxPath);

    // Malformed PLY (truncated, huge header counts, OOB face indices)
    std::string plyPath = writeTempFile("bad.ply",
        "ply\nformat ascii 1.0\nelement vertex 3\nproperty float x\nproperty float y\nproperty float z\n"
        "element face 1\nproperty list uchar int vertex_indices\nend_header\n"
        "0 0 0\n1 0 0\n0 1 0\n3 0 1 9999\n");
    MeshData ply = loadPLY(plyPath);
    ASSERT(ply.indices.empty(), "PLY drops OOB face");
    std::filesystem::remove(plyPath);

    // No fixed vertex cap: a header claiming far more vertices than its bytes
    // can hold is refused by the bytes, before anything is allocated.
    std::string hugePath = writeTempFile("huge_count.ply",
        "ply\nformat binary_little_endian 1.0\nelement vertex 1000000000\n"
        "property float x\nproperty float y\nproperty float z\nend_header\n"
        "twelve bytes");  // one vertex's worth
    ASSERT(loadPLY(hugePath).positions.empty(), "PLY refuses a vertex count its bytes cannot hold");
    std::filesystem::remove(hugePath);
    std::string asciiHugePath = writeTempFile("huge_ascii.ply",
        "ply\nformat ascii 1.0\nelement vertex 1000000000\nproperty float x\nproperty float y\n"
        "property float z\nend_header\n0 0 0\n");
    ASSERT(loadPLY(asciiHugePath).positions.empty(), "ASCII PLY refuses a vertex count its bytes cannot hold");
    std::filesystem::remove(asciiHugePath);

    // Malformed binary STL (bogus huge triCount)
    std::string stlBytes(84, '\0');
    uint32_t hugeTris = 0xFFFFFFFFu;
    std::memcpy(stlBytes.data() + 80, &hugeTris, 4);
    std::string stlPath = writeTempFile("bad.stl", stlBytes);
    ASSERT(loadSTL(stlPath).empty(), "STL rejects bogus triCount");
    std::filesystem::remove(stlPath);

    // Malformed VOX (negative chunk sizes, huge SIZE)
    std::string voxBytes = "VOX \x96\0\0\0MAIN\0\0\0\0\xff\xff\xff\xff";
    std::string voxPath = writeTempFile("bad.vox", voxBytes);
    ASSERT(loadVOX(voxPath).voxels.empty(), "VOX rejects negative chunk sizes");
    std::filesystem::remove(voxPath);

#ifdef BROMESH_HAS_DRACO
    // Truncated / garbage Draco buffer
    const uint8_t badDraco[12] = {'D','R','A','C','O', 2, 2, 0, 0xff, 0xff, 0xff, 0xff};
    auto d = decodeDraco(badDraco, sizeof(badDraco));
    ASSERT(!d.error.empty(), "Draco rejects garbage payload");
#endif

#ifdef BROMESH_HAS_GLTF
    // Malformed GLB header
    std::string glbPath = writeTempFile("bad.glb", std::string("glTF\x02\0\0\0\xff\xff\xff\x7f", 12));
    ASSERT(loadGLTF(glbPath).meshes.empty(), "glTF rejects truncated GLB");
    std::filesystem::remove(glbPath);
#endif
}

TEST(hardening_voxel_dag_edge_cases) {
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const float inf = std::numeric_limits<float>::infinity();

    // NaN / Inf packing must not trigger UB
    uint32_t rgba = dag_pack::packRgba8(nan, inf, -inf, nan);
    uint16_t oct = dag_pack::packOctNormal(nan, inf, -inf);
    uint32_t nm = dag_pack::packNormalMat(nan, nan, nan, inf, -inf);
    (void)rgba; (void)oct; (void)nm;

    VoxelDagPool pool;
    uint32_t b = pool.internBrick(1u, 0u, 0u, 0u, {});
    ASSERT(b != kDagNullNode, "internBrick creates valid brick");

    // NaN query coordinates must return Empty without UB
    ASSERT(pool.queryPoint(b, nan, 0.5f, 0.5f) == VoxelState::Empty, "queryPoint rejects NaN");
    ASSERT(pool.queryPoint(b, inf, 0.5f, 0.5f) == VoxelState::Empty, "queryPoint rejects Inf");

    // Extreme depth must not overflow stack or shift UB
    ASSERT(pool.internUniformCarveNode(100000) == kDagNullNode, "internUniformCarveNode caps depth");
    ASSERT(pool.setSubtreeAt(kDagNullNode, 20, 40, 0, 0, 0, b, true) == kDagNullNode,
           "setSubtreeAt rejects depth > 20");
    std::vector<DagPlacement> ps{{0, 0, 0, b, true}};
    ASSERT(pool.setSubtreesBatch(kDagNullNode, 40, ps) == kDagNullNode,
           "setSubtreesBatch rejects depth > 20");

    // Out-of-bounds refs in internNode & mergeSubtrees
    uint32_t refs[8] = {99999u, kDagNullNode, kDagNullNode, kDagNullNode,
                        kDagNullNode, kDagNullNode, kDagNullNode, kDagNullNode};
    uint8_t ones[8] = {1, 0, 0, 0, 0, 0, 0, 0};
    uint8_t zeros[8] = {};
    ASSERT(pool.internNode(refs, ones, ones, zeros, zeros) == kDagNullNode,
           "internNode skips out-of-range brick refs");
    ASSERT(pool.mergeSubtrees(99999u, true, 88888u, true) == kDagNullNode,
           "mergeSubtrees rejects out-of-range leaf refs");
}
