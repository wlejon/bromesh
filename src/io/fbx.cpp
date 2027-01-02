#include "bromesh/io/fbx.h"

#ifdef BROMESH_HAS_OPENFBX
#include <ofbx.h>
#include <cstdio>
#include <cstring>
#include <memory>
#include <vector>
#include <algorithm>

namespace bromesh {

namespace {

bool readU32LE(const uint8_t* data, size_t size, size_t& pos, uint32_t& out) {
    if (pos > size || size - pos < 4) return false;
    out = static_cast<uint32_t>(data[pos]) |
          (static_cast<uint32_t>(data[pos + 1]) << 8) |
          (static_cast<uint32_t>(data[pos + 2]) << 16) |
          (static_cast<uint32_t>(data[pos + 3]) << 24);
    pos += 4;
    return true;
}

bool readU64LE(const uint8_t* data, size_t size, size_t& pos, uint64_t& out) {
    if (pos > size || size - pos < 8) return false;
    uint32_t lo = 0, hi = 0;
    readU32LE(data, size, pos, lo);
    readU32LE(data, size, pos, hi);
    out = static_cast<uint64_t>(lo) | (static_cast<uint64_t>(hi) << 32);
    return true;
}

// OpenFBX's binary reader advances cursor->current without bounds checks on
// scalar properties and only checks `cursor->current == cursor->end`. Validate
// the entire binary FBX record/property structure strictly before calling it.
bool validateBinaryRecordList(const uint8_t* data, size_t endLimit, bool is64, size_t& pos,
                              int depth, size_t& totalRecords) {
    if (depth > 64) return false;
    const size_t nullRecordLen = is64 ? 25u : 13u;
    while (pos < endLimit) {
        if (++totalRecords > 2000000u) return false;
        if (endLimit - pos < nullRecordLen) return false;
        uint64_t endOffset = 0, numProps = 0, propListLen = 0;
        if (is64) {
            if (!readU64LE(data, endLimit, pos, endOffset) ||
                !readU64LE(data, endLimit, pos, numProps) ||
                !readU64LE(data, endLimit, pos, propListLen)) return false;
        } else {
            uint32_t eo = 0, np = 0, pl = 0;
            if (!readU32LE(data, endLimit, pos, eo) ||
                !readU32LE(data, endLimit, pos, np) ||
                !readU32LE(data, endLimit, pos, pl)) return false;
            endOffset = eo;
            numProps = np;
            propListLen = pl;
        }
        if (pos >= endLimit) return false;
        const uint8_t nameLen = data[pos++];
        if (endOffset == 0 && numProps == 0 && propListLen == 0 && nameLen == 0) {
            return true;  // Null sentinel record terminates this list.
        }
        if (endOffset > endLimit || endOffset < pos + nameLen) return false;
        if (endLimit - pos < nameLen) return false;
        pos += nameLen;
        if (propListLen > endOffset - pos) return false;
        const size_t propEnd = pos + static_cast<size_t>(propListLen);
        if (numProps > propListLen) return false;
        for (uint64_t i = 0; i < numProps; ++i) {
            if (pos >= propEnd) return false;
            const char type = static_cast<char>(data[pos++]);
            size_t need = 0;
            switch (type) {
                case 'C': need = 1; break;
                case 'Y': need = 2; break;
                case 'I':
                case 'F': need = 4; break;
                case 'D':
                case 'L': need = 8; break;
                case 'S':
                case 'R': {
                    uint32_t len = 0;
                    if (!readU32LE(data, propEnd, pos, len)) return false;
                    need = len;
                    break;
                }
                case 'b':
                case 'c':
                case 'f':
                case 'd':
                case 'l':
                case 'i': {
                    uint32_t arrLen = 0, enc = 0, compLen = 0;
                    if (!readU32LE(data, propEnd, pos, arrLen) ||
                        !readU32LE(data, propEnd, pos, enc) ||
                        !readU32LE(data, propEnd, pos, compLen)) return false;
                    if (enc != 0 && enc != 1) return false;
                    const size_t elemBytes = (type == 'b' || type == 'c') ? 1u
                                           : (type == 'f' || type == 'i') ? 4u : 8u;
                    if (enc == 0) {
                        if (arrLen > (propEnd - pos) / elemBytes) return false;
                        need = static_cast<size_t>(arrLen) * elemBytes;
                    } else {
                        if (arrLen > 100000000u) return false;
                        need = compLen;
                    }
                    break;
                }
                default:
                    return false;
            }
            if (propEnd - pos < need) return false;
            pos += need;
        }
        if (pos != propEnd) return false;
        if (pos < endOffset) {
            if (!validateBinaryRecordList(data, static_cast<size_t>(endOffset), is64, pos, depth + 1, totalRecords)) {
                return false;
            }
            if (pos != endOffset) return false;
        }
    }
    return true;
}

bool validateBinaryFbx(const uint8_t* data, size_t size) {
    if (size < 27) return false;
    static constexpr uint8_t kMagic[23] = {
        'K','a','y','d','a','r','a',' ','F','B','X',' ','B','i','n','a','r','y',' ',' ',0x00,0x1a,0x00
    };
    if (std::memcmp(data, kMagic, 23) != 0) return false;
    size_t pos = 23;
    uint32_t version = 0;
    if (!readU32LE(data, size, pos, version) || version < 6100 || version > 9999) return false;
    const bool is64 = version >= 7500;
    size_t totalRecords = 0;
    return validateBinaryRecordList(data, size, is64, pos, 0, totalRecords);
}

int fbxLayerValuesCount(const ofbx::IElement& geoElem, const char* layerName,
                        int wantedLayerIndex, const char* dataName, int components) {
    int result = 0;
    for (const ofbx::IElement* child = geoElem.getFirstChild(); child; child = child->getSibling()) {
        if (child->getID() != layerName) continue;
        if (wantedLayerIndex >= 0) {
            const ofbx::IElementProperty* lp = child->getFirstProperty();
            const int idx = lp ? lp->getValue().toInt() : 0;
            if (idx != wantedLayerIndex) continue;
        }
        const ofbx::IElement* dataElem = nullptr;
        for (const ofbx::IElement* sub = child->getFirstChild(); sub; sub = sub->getSibling()) {
            if (sub->getID() == dataName) {
                dataElem = sub;
                break;
            }
        }
        const ofbx::IElementProperty* dp = dataElem ? dataElem->getFirstProperty() : nullptr;
        int rawCount = 0;
        if (dp) {
            const auto type = dp->getType();
            if (type == ofbx::IElementProperty::ARRAY_DOUBLE ||
                type == ofbx::IElementProperty::ARRAY_FLOAT ||
                type == ofbx::IElementProperty::ARRAY_INT ||
                type == ofbx::IElementProperty::ARRAY_LONG) {
                rawCount = dp->getCount();
            } else if (dp->getValue().is_binary) {
                for (const ofbx::IElementProperty* p = dp; p; p = p->getNext()) ++rawCount;
            } else {
                // Malformed ASCII inline-scalar UV:/Colors: without `*N { a: ... }`;
                // OpenFBX parseTextArray only reads first_property->value and leaves
                // trailing components uninitialized.
                rawCount = 0;
            }
        }
        const int count = rawCount > 0 ? rawCount / components : 0;
        if (wantedLayerIndex < 0) return count;
        result = count;
    }
    return result;
}

}  // namespace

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

    const bool isBinary = data.size() >= 18 && std::memcmp(data.data(), "Kaydara FBX Binary", 18) == 0;
    if (isBinary) {
        if (!validateBinaryFbx(data.data(), data.size())) {
            return {};
        }
    } else {
        // OpenFBX requires an ASCII FBXHeaderExtension block and reads *cursor->current
        // after property loops without checking EOF; pre-validate header presence and
        // guarantee a trailing newline so line-terminated properties stay in bounds.
        static constexpr char kHeader[] = "FBXHeaderExtension";
        static constexpr char kVersion[] = "FBXVersion";
        const auto* begin = reinterpret_cast<const char*>(data.data());
        const auto* end = begin + data.size();
        if (std::search(begin, end, kHeader, kHeader + sizeof(kHeader) - 1) == end ||
            std::search(begin, end, kVersion, kVersion + sizeof(kVersion) - 1) == end) {
            return {};
        }
        if (data.empty() || data.back() != '\n') {
            data.push_back('\n');
        }
    }

    ofbx::IScene* scene = ofbx::load(
        data.data(), static_cast<ofbx::usize>(data.size()),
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

        const ofbx::IElement& geoElem = fbxMesh->getGeometry() ? fbxMesh->getGeometry()->element : fbxMesh->element;
        const int uvValuesCount = uvs.indices ? fbxLayerValuesCount(geoElem, "LayerElementUV", 0, "UV", 2) : uvs.count;
        const int colorValuesCount =
            colors.indices ? fbxLayerValuesCount(geoElem, "LayerElementColor", -1, "Colors", 4) : colors.count;

        bool hasNormals = normals.values != nullptr && normals.count > 0;
        bool hasUVs = uvs.values != nullptr && uvs.count > 0 && uvValuesCount > 0;
        bool hasColors = colors.values != nullptr && colors.count > 0 && colorValuesCount > 0;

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
                            if (idx < uvs.count && uIdx >= 0 && uIdx < uvValuesCount) {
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
                            if (idx < colors.count && cIdx >= 0 && cIdx < colorValuesCount) {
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
