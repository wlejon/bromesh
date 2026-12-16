#include "test_framework.h"
#include <bromesh/io/gltf.h>

#if BROMESH_HAS_GLTF
#include "tiny_gltf.h"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

template <typename T>
int appendBufferData(tinygltf::Model& model, const std::vector<T>& vals, int target = 0) {
    auto& buf = model.buffers[0].data;
    while (buf.size() % 4 != 0) buf.push_back(0);
    size_t off = buf.size();
    size_t bytes = vals.size() * sizeof(T);
    buf.resize(off + bytes);
    if (bytes > 0) std::memcpy(buf.data() + off, vals.data(), bytes);
    tinygltf::BufferView bv;
    bv.buffer = 0;
    bv.byteOffset = off;
    bv.byteLength = bytes;
    bv.target = target;
    model.bufferViews.push_back(bv);
    return static_cast<int>(model.bufferViews.size()) - 1;
}

} // namespace

TEST(gltf_vrm_magic_and_sparse_morph_targets) {
    tinygltf::Model model;
    model.asset.version = "2.0";
    model.buffers.resize(1);

    // Simple triangle with 3 vertices
    std::vector<float> pos = {0.0f, 0.0f, 0.0f,  1.0f, 0.0f, 0.0f,  0.0f, 1.0f, 0.0f};
    std::vector<uint16_t> idx = {0, 1, 2};
    // Dense morph target 0: +0.5 in Y for all 3 vertices
    std::vector<float> denseDelta = {0.0f, 0.5f, 0.0f,  0.0f, 0.5f, 0.0f,  0.0f, 0.5f, 0.0f};
    // Sparse morph target 1: vertex 2 gets +2.0 in Z (bufferView = -1, sparse over zeros)
    std::vector<uint16_t> sparseIdx = {2};
    std::vector<float> sparseVal = {0.0f, 0.0f, 2.0f};

    int bvPos = appendBufferData(model, pos, TINYGLTF_TARGET_ARRAY_BUFFER);
    int bvIdx = appendBufferData(model, idx, TINYGLTF_TARGET_ELEMENT_ARRAY_BUFFER);
    int bvDense = appendBufferData(model, denseDelta, 0);
    int bvSpIdx = appendBufferData(model, sparseIdx, 0);
    int bvSpVal = appendBufferData(model, sparseVal, 0);

    // Acc 0: POSITION
    tinygltf::Accessor aPos;
    aPos.bufferView = bvPos;
    aPos.componentType = TINYGLTF_COMPONENT_TYPE_FLOAT;
    aPos.count = 3;
    aPos.type = TINYGLTF_TYPE_VEC3;
    aPos.minValues = {0, 0, 0};
    aPos.maxValues = {1, 1, 0};
    model.accessors.push_back(aPos);

    // Acc 1: indices
    tinygltf::Accessor aIdx;
    aIdx.bufferView = bvIdx;
    aIdx.componentType = TINYGLTF_COMPONENT_TYPE_UNSIGNED_SHORT;
    aIdx.count = 3;
    aIdx.type = TINYGLTF_TYPE_SCALAR;
    model.accessors.push_back(aIdx);

    // Acc 2: dense morph POSITION
    tinygltf::Accessor aDense;
    aDense.bufferView = bvDense;
    aDense.componentType = TINYGLTF_COMPONENT_TYPE_FLOAT;
    aDense.count = 3;
    aDense.type = TINYGLTF_TYPE_VEC3;
    model.accessors.push_back(aDense);

    // Acc 3: sparse morph POSITION (no base bufferView)
    tinygltf::Accessor aSparse;
    aSparse.bufferView = -1;
    aSparse.componentType = TINYGLTF_COMPONENT_TYPE_FLOAT;
    aSparse.count = 3;
    aSparse.type = TINYGLTF_TYPE_VEC3;
    aSparse.sparse.isSparse = true;
    aSparse.sparse.count = 1;
    aSparse.sparse.indices.bufferView = bvSpIdx;
    aSparse.sparse.indices.byteOffset = 0;
    aSparse.sparse.indices.componentType = TINYGLTF_COMPONENT_TYPE_UNSIGNED_SHORT;
    aSparse.sparse.values.bufferView = bvSpVal;
    aSparse.sparse.values.byteOffset = 0;
    model.accessors.push_back(aSparse);

    tinygltf::Material mat;
    mat.name = "MToonMat";
    mat.alphaMode = "MASK";
    mat.alphaCutoff = 0.42;
    mat.doubleSided = true;
    mat.extensions["VRMC_materials_mtoon"] = tinygltf::Value(tinygltf::Value::Object{});
    model.materials.push_back(mat);

    tinygltf::Mesh mesh;
    mesh.name = "FaceMesh";
    mesh.weights = {0.25, 0.75};
    tinygltf::Value::Array tnames;
    tnames.push_back(tinygltf::Value("jawOpen"));
    tnames.push_back(tinygltf::Value("eyeBlinkLeft"));
    tinygltf::Value::Object extras;
    extras["targetNames"] = tinygltf::Value(tnames);
    mesh.extras = tinygltf::Value(extras);

    tinygltf::Primitive prim;
    prim.mode = TINYGLTF_MODE_TRIANGLES;
    prim.attributes["POSITION"] = 0;
    prim.indices = 1;
    prim.material = 0;
    prim.targets.push_back({{"POSITION", 2}});
    prim.targets.push_back({{"POSITION", 3}});
    mesh.primitives.push_back(prim);
    model.meshes.push_back(mesh);

    tinygltf::Node node;
    node.name = "HeadNode";
    node.mesh = 0;
    node.translation = {0.0, 1.5, 0.0};
    model.nodes.push_back(node);

    tinygltf::Scene sc;
    sc.nodes = {0};
    model.scenes.push_back(sc);
    model.defaultScene = 0;

    // Write as binary GLB with a .vrm filename to exercise magic-byte detection.
    std::string path = (std::filesystem::temp_directory_path() / "bromesh_vrm_morph_test.vrm").string();
    tinygltf::TinyGLTF writer;
    ASSERT(writer.WriteGltfSceneToFile(&model, path, true, true, false, true), "wrote .vrm glb");

    auto loaded = bromesh::loadGLTF(path);
    std::remove(path.c_str());

    ASSERT(loaded.meshes.size() == 1, "loaded 1 mesh from .vrm");
    ASSERT(loaded.meshName.size() == 1 && loaded.meshName[0] == "FaceMesh", "meshName preserved");
    ASSERT(loaded.meshGltfIndex.size() == 1 && loaded.meshGltfIndex[0] == 0, "meshGltfIndex preserved");
    ASSERT(loaded.meshNodeIndex.size() == 1 && loaded.meshNodeIndex[0] == 0, "meshNodeIndex preserved");
    ASSERT(loaded.nodes.size() == 1 && loaded.nodes[0].name == "HeadNode", "node preserved");
    if (loaded.nodes.empty() || loaded.materials.empty() || loaded.meshMorphTargets.empty() ||
        loaded.meshMorphTargets[0].size() < 2) return;  // the rest indexes these
    ASSERT(std::fabs(loaded.nodes[0].translation[1] - 1.5f) < 1e-5f, "node translation preserved");
    ASSERT(!loaded.rawJson.empty() && loaded.rawJson.find("VRMC_materials_mtoon") != std::string::npos,
           "rawJson carries VRM extensions");

    ASSERT(loaded.materials.size() == 1, "material loaded");
    ASSERT(loaded.materials[0].alphaMode == "MASK", "alphaMode loaded");
    ASSERT(std::fabs(loaded.materials[0].alphaCutoff - 0.42f) < 1e-4f, "alphaCutoff loaded");
    ASSERT(loaded.materials[0].doubleSided == true, "doubleSided loaded");
    ASSERT(loaded.materials[0].unlit == true, "MToon marked unlit");

    ASSERT(loaded.meshMorphTargets.size() == 1 && loaded.meshMorphTargets[0].size() == 2,
           "2 morph targets loaded");
    ASSERT(loaded.meshMorphTargets[0][0].name == "jawOpen", "target 0 name");
    ASSERT(loaded.meshMorphTargets[0][1].name == "eyeBlinkLeft", "target 1 name");
    ASSERT(loaded.meshDefaultWeights.size() == 1 && loaded.meshDefaultWeights[0].size() == 2,
           "default weights loaded");
    ASSERT(std::fabs(loaded.meshDefaultWeights[0][1] - 0.75f) < 1e-5f, "default weight 1");

    const auto& dp0 = loaded.meshMorphTargets[0][0].deltaPositions;
    ASSERT(dp0.size() == 9 && std::fabs(dp0[1] - 0.5f) < 1e-5f, "dense delta loaded");

    const auto& dp1 = loaded.meshMorphTargets[0][1].deltaPositions;
    ASSERT(dp1.size() == 9, "sparse delta expanded to full vertex count");
    ASSERT(std::fabs(dp1[0]) < 1e-6f && std::fabs(dp1[5]) < 1e-6f, "sparse zero entries stay zero");
    ASSERT(std::fabs(dp1[8] - 2.0f) < 1e-5f, "sparse nonzero entry decoded");
}

#endif // BROMESH_HAS_GLTF
