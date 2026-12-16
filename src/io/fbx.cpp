#include "bromesh/io/fbx.h"

#ifdef BROMESH_HAS_OPENFBX
#include <ofbx.h>
#include <cstdio>
#include <cstring>
#include <memory>
#include <vector>
#include <algorithm>

namespace bromesh {

std::vector<MeshData> loadFBX(const std::string& path) {
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return {};

    if (std::fseek(f, 0, SEEK_END) != 0) { std::fclose(f); return {}; }
    long fileSize = std::ftell(f);
    if (fileSize <= 0 || fileSize > 512L * 1024 * 1024) { std::fclose(f); return {}; }
    if (std::fseek(f, 0, SEEK_SET) != 0) { std::fclose(f); return {}; }

    std::vector<ofbx::u8> data(static_cast<size_t>(fileSize));
    if (static_cast<long>(std::fread(data.data(), 1, static_cast<size_t>(fileSize), f)) != fileSize) {
        std::fclose(f);
        return {};
    }
    std::fclose(f);

    ofbx::IScene* scene = ofbx::load(
        data.data(), static_cast<ofbx::usize>(fileSize),
        static_cast<ofbx::u16>(ofbx::LoadFlags::NONE));

    if (!scene) return {};

    // RAII guard for scene->destroy()
    struct SceneGuard {
        ofbx::IScene* s;
        ~SceneGuard() { if (s) s->destroy(); }
    } guard{scene};

    int meshCount = scene->getMeshCount();
    std::vector<MeshData> result;
    result.reserve(meshCount);

    for (int mi = 0; mi < meshCount; ++mi) {
        const ofbx::Mesh* fbxMesh = scene->getMesh(mi);
        if (!fbxMesh) continue;

        const ofbx::GeometryData& geoData = fbxMesh->getGeometryData();
        if (!geoData.hasVertices()) continue;

        auto positions = geoData.getPositions();
        auto normals = geoData.getNormals();
        auto uvs = geoData.getUVs(0);
        auto colors = geoData.getColors();

        bool hasNormals = normals.values != nullptr && normals.count > 0;
        bool hasUVs = uvs.values != nullptr && uvs.count > 0;
        bool hasColors = colors.values != nullptr && colors.count > 0;

        if (positions.values == nullptr || positions.count <= 0) continue;

        // Iterate partitions to triangulate polygons
        int partCount = geoData.getPartitionCount();
        if (partCount <= 0) continue;

        auto decodeFbxIdx = [](int raw) -> int {
            return raw < 0 ? static_cast<int>(~static_cast<unsigned int>(raw)) : raw;
        };

        MeshData mesh;

        for (int pi = 0; pi < partCount; ++pi) {
            auto partition = geoData.getPartition(pi);
            if (!partition.polygons || partition.polygon_count <= 0) continue;

            for (int poly = 0; poly < partition.polygon_count; ++poly) {
                const auto& p = partition.polygons[poly];
                int numVerts = p.vertex_count;
                if (numVerts < 3 || p.from_vertex < 0) continue;

                // Triangulate polygon as a fan
                for (int vi = 2; vi < numVerts; ++vi) {
                    int indices[3] = {
                        p.from_vertex,
                        p.from_vertex + vi - 1,
                        p.from_vertex + vi
                    };
                    if (indices[0] < 0 || indices[0] >= positions.count ||
                        indices[1] < 0 || indices[1] >= positions.count ||
                        indices[2] < 0 || indices[2] >= positions.count) {
                        continue;
                    }

                    for (int k = 0; k < 3; ++k) {
                        int idx = indices[k];
                        uint32_t outIdx = static_cast<uint32_t>(mesh.positions.size() / 3);

                        // Position
                        const int posLimit = positions.values_count > 0 ? positions.values_count : positions.count;
                        int posIdx = positions.indices ? positions.indices[idx] : idx;
                        posIdx = decodeFbxIdx(posIdx);
                        if (posIdx < 0 || posIdx >= posLimit) {
                            mesh.positions.push_back(0); mesh.positions.push_back(0); mesh.positions.push_back(0);
                        } else {
                            mesh.positions.push_back(positions.values[posIdx].x);
                            mesh.positions.push_back(positions.values[posIdx].y);
                            mesh.positions.push_back(positions.values[posIdx].z);
                        }

                        // Normal
                        if (hasNormals) {
                            const int nLimit = normals.values_count > 0 ? normals.values_count : normals.count;
                            int nIdx = (normals.indices && idx < normals.count) ? normals.indices[idx] : idx;
                            nIdx = decodeFbxIdx(nIdx);
                            if (nIdx >= 0 && nIdx < nLimit) {
                                mesh.normals.push_back(normals.values[nIdx].x);
                                mesh.normals.push_back(normals.values[nIdx].y);
                                mesh.normals.push_back(normals.values[nIdx].z);
                            } else {
                                mesh.normals.push_back(0); mesh.normals.push_back(1); mesh.normals.push_back(0);
                            }
                        }

                        // UV
                        if (hasUVs) {
                            int uIdx = (uvs.indices && idx < uvs.count) ? uvs.indices[idx] : idx;
                            uIdx = decodeFbxIdx(uIdx);
                            if (idx < uvs.count && uIdx >= 0 && (uvs.indices || uIdx < uvs.count)) {
                                mesh.uvs.push_back(uvs.values[uIdx].x);
                                mesh.uvs.push_back(uvs.values[uIdx].y);
                            } else {
                                mesh.uvs.push_back(0); mesh.uvs.push_back(0);
                            }
                        }

                        // Colors
                        if (hasColors) {
                            int cIdx = (colors.indices && idx < colors.count) ? colors.indices[idx] : idx;
                            cIdx = decodeFbxIdx(cIdx);
                            if (idx < colors.count && cIdx >= 0 && (colors.indices || cIdx < colors.count)) {
                                mesh.colors.push_back(colors.values[cIdx].x);
                                mesh.colors.push_back(colors.values[cIdx].y);
                                mesh.colors.push_back(colors.values[cIdx].z);
                                mesh.colors.push_back(colors.values[cIdx].w);
                            } else {
                                mesh.colors.push_back(1); mesh.colors.push_back(1);
                                mesh.colors.push_back(1); mesh.colors.push_back(1);
                            }
                        }

                        mesh.indices.push_back(outIdx);
                    }
                }
            }
        }

        if (!mesh.empty()) {
            result.push_back(std::move(mesh));
        }
    }

    return result;
}

} // namespace bromesh

#else // !BROMESH_HAS_OPENFBX

namespace bromesh {

std::vector<MeshData> loadFBX(const std::string& /*path*/) {
    return {};
}

} // namespace bromesh

#endif
