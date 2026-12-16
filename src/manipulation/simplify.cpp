#include "bromesh/manipulation/simplify.h"

#ifdef BROMESH_HAS_MESHOPTIMIZER
#include <meshoptimizer.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstring>
#endif

namespace bromesh {

MeshData simplify(const MeshData& mesh, float targetRatio, float targetError, const uint8_t* lock) {
#ifdef BROMESH_HAS_MESHOPTIMIZER
    if (mesh.empty() || mesh.indices.size() < 3) return {};

    size_t vertexCount = mesh.vertexCount();
    // Filter out any triangles referencing out-of-bounds vertices or trailing partial indices.
    std::vector<uint32_t> cleanIndices;
    cleanIndices.reserve((mesh.indices.size() / 3) * 3);
    for (size_t t = 0; t + 2 < mesh.indices.size(); t += 3) {
        uint32_t i0 = mesh.indices[t + 0];
        uint32_t i1 = mesh.indices[t + 1];
        uint32_t i2 = mesh.indices[t + 2];
        if (i0 < vertexCount && i1 < vertexCount && i2 < vertexCount) {
            cleanIndices.push_back(i0);
            cleanIndices.push_back(i1);
            cleanIndices.push_back(i2);
        }
    }
    if (cleanIndices.empty()) return {};
    size_t indexCount = cleanIndices.size();

    if (!std::isfinite(targetRatio)) targetRatio = 1.0f;
    targetRatio = std::clamp(targetRatio, 0.0f, 1.0f);
    if (!std::isfinite(targetError) || targetError < 0.0f) targetError = 0.01f;

    // Compute target index count, rounded down to nearest multiple of 3
    size_t targetIndexCount = static_cast<size_t>(static_cast<double>(indexCount) * targetRatio);
    targetIndexCount = (targetIndexCount / 3) * 3;
    if (targetIndexCount < 3) targetIndexCount = 3;

    std::vector<uint32_t> newIndices(indexCount);
    size_t newIndexCount = 0;
    if (lock) {
        // Locked vertices: meshopt's vertex_lock flags, one byte a vertex.
        std::vector<unsigned char> flags(vertexCount);
        for (size_t v = 0; v < vertexCount; ++v)
            flags[v] = lock[v] ? meshopt_SimplifyVertex_Lock : 0;
        newIndexCount = meshopt_simplifyWithAttributes(
            newIndices.data(), cleanIndices.data(), indexCount,
            mesh.positions.data(), vertexCount, sizeof(float) * 3,
            nullptr, 0, nullptr, 0, flags.data(),
            targetIndexCount, targetError, 0, nullptr);
    } else {
        newIndexCount = meshopt_simplify(
            newIndices.data(), cleanIndices.data(), indexCount,
            mesh.positions.data(), vertexCount, sizeof(float) * 3,
            targetIndexCount, targetError, 0, nullptr);
    }
    newIndices.resize(newIndexCount);

    // Build a new mesh with only the referenced vertices
    // First, find which vertices are referenced and build a remap
    std::vector<uint32_t> remap(vertexCount, UINT32_MAX);
    uint32_t newVertCount = 0;
    for (size_t i = 0; i < newIndexCount; ++i) {
        uint32_t idx = newIndices[i];
        if (remap[idx] == UINT32_MAX) {
            remap[idx] = newVertCount++;
        }
    }

    MeshData result;
    result.positions.resize(newVertCount * 3);
    if (mesh.hasNormals()) result.normals.resize(newVertCount * 3);
    if (mesh.hasUVs()) result.uvs.resize(newVertCount * 2);
    if (mesh.hasColors()) result.colors.resize(newVertCount * 4);
    if (mesh.hasTangents()) result.tangents.resize(newVertCount * 4);
    if (mesh.hasBoneWeights()) result.boneWeights.resize(newVertCount * 4);
    if (mesh.hasBoneIndices()) result.boneIndices.resize(newVertCount * 4);

    // Copy vertex attributes using remap
    for (size_t v = 0; v < vertexCount; ++v) {
        if (remap[v] == UINT32_MAX) continue;
        uint32_t dst = remap[v];
        result.positions[dst * 3 + 0] = mesh.positions[v * 3 + 0];
        result.positions[dst * 3 + 1] = mesh.positions[v * 3 + 1];
        result.positions[dst * 3 + 2] = mesh.positions[v * 3 + 2];
        if (mesh.hasNormals()) {
            result.normals[dst * 3 + 0] = mesh.normals[v * 3 + 0];
            result.normals[dst * 3 + 1] = mesh.normals[v * 3 + 1];
            result.normals[dst * 3 + 2] = mesh.normals[v * 3 + 2];
        }
        if (mesh.hasUVs()) {
            result.uvs[dst * 2 + 0] = mesh.uvs[v * 2 + 0];
            result.uvs[dst * 2 + 1] = mesh.uvs[v * 2 + 1];
        }
        if (mesh.hasColors()) {
            result.colors[dst * 4 + 0] = mesh.colors[v * 4 + 0];
            result.colors[dst * 4 + 1] = mesh.colors[v * 4 + 1];
            result.colors[dst * 4 + 2] = mesh.colors[v * 4 + 2];
            result.colors[dst * 4 + 3] = mesh.colors[v * 4 + 3];
        }
        if (mesh.hasTangents()) {
            result.tangents[dst * 4 + 0] = mesh.tangents[v * 4 + 0];
            result.tangents[dst * 4 + 1] = mesh.tangents[v * 4 + 1];
            result.tangents[dst * 4 + 2] = mesh.tangents[v * 4 + 2];
            result.tangents[dst * 4 + 3] = mesh.tangents[v * 4 + 3];
        }
        if (mesh.hasBoneWeights()) {
            result.boneWeights[dst * 4 + 0] = mesh.boneWeights[v * 4 + 0];
            result.boneWeights[dst * 4 + 1] = mesh.boneWeights[v * 4 + 1];
            result.boneWeights[dst * 4 + 2] = mesh.boneWeights[v * 4 + 2];
            result.boneWeights[dst * 4 + 3] = mesh.boneWeights[v * 4 + 3];
        }
        if (mesh.hasBoneIndices()) {
            result.boneIndices[dst * 4 + 0] = mesh.boneIndices[v * 4 + 0];
            result.boneIndices[dst * 4 + 1] = mesh.boneIndices[v * 4 + 1];
            result.boneIndices[dst * 4 + 2] = mesh.boneIndices[v * 4 + 2];
            result.boneIndices[dst * 4 + 3] = mesh.boneIndices[v * 4 + 3];
        }
    }

    // Remap indices
    result.indices.resize(newIndexCount);
    for (size_t i = 0; i < newIndexCount; ++i) {
        result.indices[i] = remap[newIndices[i]];
    }

    return result;
#else
    (void)mesh; (void)targetRatio; (void)targetError; (void)lock;
    return {};
#endif
}

MeshData simplifyToTriangleCount(const MeshData& mesh, size_t targetTriangles,
                                 float targetError, const uint8_t* lock) {
    if (mesh.empty() || mesh.indices.empty()) return {};

    size_t currentTriangles = mesh.triangleCount();
    if (targetTriangles >= currentTriangles) return mesh;
    if (targetTriangles < 1) targetTriangles = 1;

    float ratio = static_cast<float>(targetTriangles) / static_cast<float>(currentTriangles);
    return simplify(mesh, ratio, targetError, lock);
}

std::vector<MeshData> generateLODChain(const MeshData& mesh,
                                       const float* ratios, int count) {
#ifdef BROMESH_HAS_MESHOPTIMIZER
    std::vector<MeshData> chain;
    if (!ratios || count <= 0) return chain;
    chain.reserve(static_cast<size_t>(count));
    for (int i = 0; i < count; ++i) {
        chain.push_back(simplify(mesh, ratios[i]));
    }
    return chain;
#else
    (void)mesh; (void)ratios; (void)count;
    return {};
#endif
}

} // namespace bromesh
