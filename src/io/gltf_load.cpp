#include "gltf_common.h"

#include <filesystem>
#include <fstream>

#if BROMESH_HAS_DRACO
#include "bromesh/io/draco.h"
#endif

namespace bromesh {

#if !BROMESH_HAS_GLTF
GltfScene loadGLTF(const std::string&) { return {}; }
#else

static bool readGltfRawHeader(const std::string& path, bool& isBinary, std::string& rawJson) {
    isBinary = false;
    rawJson.clear();
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    uint8_t hdr[20] = {};
    f.read(reinterpret_cast<char*>(hdr), 12);
    if (f.gcount() >= 12 && hdr[0] == 'g' && hdr[1] == 'l' && hdr[2] == 'T' && hdr[3] == 'F') {
        isBinary = true;
        f.read(reinterpret_cast<char*>(hdr + 12), 8);
        if (f.gcount() == 8) {
            uint32_t chunkLen = 0, chunkType = 0;
            std::memcpy(&chunkLen, hdr + 12, 4);
            std::memcpy(&chunkType, hdr + 16, 4);
            if (chunkType == 0x4E4F534Au && chunkLen > 0 && chunkLen < 64u * 1024u * 1024u) {
                rawJson.resize(chunkLen);
                f.read(rawJson.data(), static_cast<std::streamsize>(chunkLen));
                if (static_cast<uint32_t>(f.gcount()) != chunkLen) rawJson.clear();
            }
        }
        return true;
    }
    f.clear();
    f.seekg(0, std::ios::end);
    auto sz = f.tellg();
    if (sz > 0 && sz < 64 * 1024 * 1024) {
        f.seekg(0, std::ios::beg);
        rawJson.resize(static_cast<size_t>(sz));
        f.read(rawJson.data(), sz);
    }
    return true;
}

#if BROMESH_HAS_DRACO
static bool extractDracoFloats(const DracoAttribute& attr, int targetComps, std::vector<float>& out) {
    if (attr.count == 0 || attr.components <= 0) return false;
    out.resize(static_cast<size_t>(attr.count) * targetComps, 0.0f);
    int comps = std::min(attr.components, targetComps);
    for (uint32_t i = 0; i < attr.count; ++i) {
        for (int c = 0; c < comps; ++c) {
            size_t idx = static_cast<size_t>(i) * attr.components + c;
            float val = 0.0f;
            switch (attr.kind) {
                case DracoAttribute::Kind::Float32:
                    val = reinterpret_cast<const float*>(attr.bytes.data())[idx];
                    break;
                case DracoAttribute::Kind::Uint8:
                    val = reinterpret_cast<const uint8_t*>(attr.bytes.data())[idx] / 255.0f;
                    break;
                case DracoAttribute::Kind::Uint16:
                    val = reinterpret_cast<const uint16_t*>(attr.bytes.data())[idx] / 65535.0f;
                    break;
                case DracoAttribute::Kind::Int8:
                    val = std::max(-1.0f, reinterpret_cast<const int8_t*>(attr.bytes.data())[idx] / 127.0f);
                    break;
                case DracoAttribute::Kind::Int16:
                    val = std::max(-1.0f, reinterpret_cast<const int16_t*>(attr.bytes.data())[idx] / 32767.0f);
                    break;
                default: break;
            }
            out[static_cast<size_t>(i) * targetComps + c] = val;
        }
        if (targetComps == 4 && comps == 3) {
            out[static_cast<size_t>(i) * 4 + 3] = 1.0f;
        }
    }
    return true;
}

static bool extractDracoUints(const DracoAttribute& attr, int targetComps, std::vector<uint32_t>& out) {
    if (attr.count == 0 || attr.components <= 0) return false;
    out.resize(static_cast<size_t>(attr.count) * targetComps, 0);
    int comps = std::min(attr.components, targetComps);
    for (uint32_t i = 0; i < attr.count; ++i) {
        for (int c = 0; c < comps; ++c) {
            size_t idx = static_cast<size_t>(i) * attr.components + c;
            uint32_t val = 0;
            switch (attr.kind) {
                case DracoAttribute::Kind::Uint8:
                    val = reinterpret_cast<const uint8_t*>(attr.bytes.data())[idx];
                    break;
                case DracoAttribute::Kind::Uint16:
                    val = reinterpret_cast<const uint16_t*>(attr.bytes.data())[idx];
                    break;
                case DracoAttribute::Kind::Uint32:
                    val = reinterpret_cast<const uint32_t*>(attr.bytes.data())[idx];
                    break;
                case DracoAttribute::Kind::Int8:
                    val = static_cast<uint32_t>(std::max(0, static_cast<int>(reinterpret_cast<const int8_t*>(attr.bytes.data())[idx])));
                    break;
                case DracoAttribute::Kind::Int16:
                    val = static_cast<uint32_t>(std::max(0, static_cast<int>(reinterpret_cast<const int16_t*>(attr.bytes.data())[idx])));
                    break;
                case DracoAttribute::Kind::Int32:
                    val = static_cast<uint32_t>(std::max(0, reinterpret_cast<const int32_t*>(attr.bytes.data())[idx]));
                    break;
                default: break;
            }
            out[static_cast<size_t>(i) * targetComps + c] = val;
        }
    }
    return true;
}
#endif

GltfScene loadGLTF(const std::string& path) {
    return loadGLTF(path, GltfLoadOptions{});
}

GltfScene loadGLTF(const std::string& path, const GltfLoadOptions& options) {
    tinygltf::Model model;
    tinygltf::TinyGLTF loader;
    std::string err, warn;

    // Confine external URI reads (buffers/images) to the glTF file's own directory
    // so a malicious .gltf cannot read arbitrary files outside its folder.
    namespace fs = std::filesystem;
    std::error_code baseEc;
    const fs::path topCanon = fs::weakly_canonical(fs::path(path), baseEc);
    const fs::path baseDir = baseEc ? fs::path(path).parent_path() : topCanon.parent_path();
    auto pathAllowed = [&](const std::string& reqPath) -> bool {
        if (reqPath.empty() || reqPath.find('\0') != std::string::npos) return false;
        std::error_code ec;
        const fs::path reqCanon = fs::weakly_canonical(fs::path(reqPath), ec);
        if (ec) return false;
        if (!baseEc && reqCanon == topCanon) return true;
        if (options.allowExternal) return options.allowExternal(reqCanon.generic_string());
        const std::string dirStr = baseDir.generic_string();
        const std::string reqStr = reqCanon.generic_string();
        if (dirStr.empty()) return false;
        if (reqStr.size() > dirStr.size() && reqStr.compare(0, dirStr.size(), dirStr) == 0 &&
            (dirStr.back() == '/' || reqStr[dirStr.size()] == '/')) {
            return true;
        }
        return false;
    };
    struct GltfFsCtx {
        decltype(pathAllowed)* allowed;
    } fsCtx{&pathAllowed};
    tinygltf::FsCallbacks fsCb;
    fsCb.FileExists = [](const std::string& absFilename, void* ud) -> bool {
        auto* ctx = static_cast<GltfFsCtx*>(ud);
        if (!(*ctx->allowed)(absFilename)) return false;
        return tinygltf::FileExists(absFilename, nullptr);
    };
    fsCb.ExpandFilePath = tinygltf::ExpandFilePath;
    fsCb.ReadWholeFile = [](std::vector<unsigned char>* out, std::string* e,
                            const std::string& filepath, void* ud) -> bool {
        auto* ctx = static_cast<GltfFsCtx*>(ud);
        if (!(*ctx->allowed)(filepath)) {
            if (e) *e = "external URI escapes glTF directory";
            return false;
        }
        return tinygltf::ReadWholeFile(out, e, filepath, nullptr);
    };
    // Every callback must be set or tinygltf refuses the whole set and keeps
    // reading through its own, unconfined (a null writer made SetFsCallbacks
    // fail, unnoticed, so the confinement above never applied). Loading never
    // writes; the writer refuses.
    fsCb.WriteWholeFile = [](std::string* e, const std::string&, const std::vector<unsigned char>&, void*) -> bool {
        if (e) *e = "loadGLTF does not write files";
        return false;
    };
    fsCb.GetFileSizeInBytes = [](size_t* filesizeOut, std::string* e,
                                 const std::string& filepath, void* ud) -> bool {
        auto* ctx = static_cast<GltfFsCtx*>(ud);
        if (!(*ctx->allowed)(filepath)) {
            if (e) *e = "external URI escapes glTF directory";
            return false;
        }
        return tinygltf::GetFileSizeInBytes(filesizeOut, e, filepath, nullptr);
    };
    fsCb.user_data = &fsCtx;
    if (!loader.SetFsCallbacks(fsCb, &err)) return {};

    bool isBinary = false;
    std::string rawJson;
    readGltfRawHeader(path, isBinary, rawJson);

    bool ok = false;
    if (isBinary || (path.size() >= 4 && path.substr(path.size() - 4) == ".glb")) {
        ok = loader.LoadBinaryFromFile(&model, &err, &warn, path);
    } else {
        ok = loader.LoadASCIIFromFile(&model, &err, &warn, path);
    }
    if (!ok) return {};

    GltfScene scene;
    scene.rawJson = std::move(rawJson);

    // Per-skin: map of glTF node index -> bone index within that skeleton.
    std::vector<std::unordered_map<int, int>> nodeToBone(model.skins.size());

    // Build a parent-of map and preserve full node hierarchy (for VRM humanoid /
    // SpringBone / expression morphTargetBinds / node constraints).
    std::vector<int> parentOfNode(model.nodes.size(), -1);
    for (size_t n = 0; n < model.nodes.size(); ++n) {
        for (int c : model.nodes[n].children) {
            if (c >= 0 && static_cast<size_t>(c) < parentOfNode.size()) {
                parentOfNode[c] = static_cast<int>(n);
            }
        }
    }
    scene.nodes.reserve(model.nodes.size());
    for (size_t n = 0; n < model.nodes.size(); ++n) {
        const auto& gn = model.nodes[n];
        GltfNode out;
        out.name = gn.name;
        out.parent = parentOfNode[n];
        out.children = gn.children;
        out.mesh = gn.mesh;
        out.skin = gn.skin;
        if (!gn.matrix.empty() && gn.matrix.size() == 16) {
            float m[16];
            for (int k = 0; k < 16; ++k) m[k] = static_cast<float>(gn.matrix[k]);
            decomposeTRS(m, out.translation, out.rotation, out.scale);
        } else {
            if (gn.translation.size() == 3) {
                for (int k = 0; k < 3; ++k) out.translation[k] = static_cast<float>(gn.translation[k]);
            }
            if (gn.rotation.size() == 4) {
                for (int k = 0; k < 4; ++k) out.rotation[k] = static_cast<float>(gn.rotation[k]);
            }
            if (gn.scale.size() == 3) {
                for (int k = 0; k < 3; ++k) out.scale[k] = static_cast<float>(gn.scale[k]);
            }
        }
        scene.nodes.push_back(std::move(out));
    }

    // Build skeletons from glTF skins.
    for (size_t si = 0; si < model.skins.size(); ++si) {
        const auto& gskin = model.skins[si];
        Skeleton sk;
        sk.bones.resize(gskin.joints.size());

        auto& n2b = nodeToBone[si];
        for (size_t j = 0; j < gskin.joints.size(); ++j)
            n2b[gskin.joints[j]] = static_cast<int>(j);

        std::vector<float> ibm;
        if (gskin.inverseBindMatrices >= 0) {
            readAccessorFloats(model, gskin.inverseBindMatrices, 16, ibm);
        }

        for (size_t j = 0; j < gskin.joints.size(); ++j) {
            int nodeIdx = gskin.joints[j];
            if (nodeIdx < 0 || static_cast<size_t>(nodeIdx) >= model.nodes.size()) {
                matIdentity(sk.bones[j].inverseBind);
                continue;
            }
            const auto& node = model.nodes[nodeIdx];
            Bone& b = sk.bones[j];
            b.name = node.name;

            b.parent = -1;
            for (size_t n = 0; n < model.nodes.size(); ++n) {
                const auto& cand = model.nodes[n];
                for (int c : cand.children) {
                    if (c == nodeIdx) {
                        auto it = n2b.find(static_cast<int>(n));
                        if (it != n2b.end()) b.parent = it->second;
                        break;
                    }
                }
                if (b.parent != -1) break;
            }

            if (node.matrix.size() == 16) {
                float m[16];
                for (int k = 0; k < 16; ++k) m[k] = static_cast<float>(node.matrix[k]);
                decomposeTRS(m, b.localT, b.localR, b.localS);
            } else {
                if (node.translation.size() == 3) {
                    b.localT[0] = static_cast<float>(node.translation[0]);
                    b.localT[1] = static_cast<float>(node.translation[1]);
                    b.localT[2] = static_cast<float>(node.translation[2]);
                }
                if (node.rotation.size() == 4) {
                    b.localR[0] = static_cast<float>(node.rotation[0]);
                    b.localR[1] = static_cast<float>(node.rotation[1]);
                    b.localR[2] = static_cast<float>(node.rotation[2]);
                    b.localR[3] = static_cast<float>(node.rotation[3]);
                }
                if (node.scale.size() == 3) {
                    b.localS[0] = static_cast<float>(node.scale[0]);
                    b.localS[1] = static_cast<float>(node.scale[1]);
                    b.localS[2] = static_cast<float>(node.scale[2]);
                }
            }

            if (!ibm.empty() && j * 16 + 16 <= ibm.size()) {
                std::memcpy(b.inverseBind, &ibm[j * 16], 16 * sizeof(float));
            } else {
                matIdentity(b.inverseBind);
            }
        }

        for (size_t j = 0; j < sk.bones.size(); ++j) {
            if (sk.bones[j].parent != -1) continue;

            int nodeIdx = gskin.joints[j];
            if (nodeIdx < 0 || static_cast<size_t>(nodeIdx) >= parentOfNode.size()) continue;
            float anc[16]; matIdentity(anc);
            std::vector<int> chain;
            size_t guard = 0;
            for (int cur = parentOfNode[nodeIdx]; cur != -1 && guard < parentOfNode.size();
                 cur = parentOfNode[cur], ++guard) {
                if (cur < 0 || static_cast<size_t>(cur) >= model.nodes.size()) break;
                chain.push_back(cur);
            }
            for (auto it = chain.rbegin(); it != chain.rend(); ++it) {
                float lm[16]; nodeLocalMat(model.nodes[*it], lm);
                float out[16]; matMul4(anc, lm, out);
                std::memcpy(anc, out, 16 * sizeof(float));
            }
            std::memcpy(sk.rootTransform, anc, 16 * sizeof(float));
            break;
        }

        scene.skeletons.push_back(std::move(sk));
        scene.skinJointNodes.push_back(gskin.joints);
    }

    std::vector<int> meshSkinIndex(model.meshes.size(), -1);
    std::vector<int> meshFirstNode(model.meshes.size(), -1);
    for (size_t ni = 0; ni < model.nodes.size(); ++ni) {
        const auto& node = model.nodes[ni];
        if (node.mesh >= 0 && static_cast<size_t>(node.mesh) < meshSkinIndex.size()) {
            if (meshFirstNode[node.mesh] < 0) meshFirstNode[node.mesh] = static_cast<int>(ni);
            if (node.skin >= 0) meshSkinIndex[node.mesh] = node.skin;
        }
    }

    // Build meshes
    for (size_t mi = 0; mi < model.meshes.size(); ++mi) {
        const auto& mesh = model.meshes[mi];
        for (const auto& prim : mesh.primitives) {
            if (prim.mode != TINYGLTF_MODE_TRIANGLES) continue;

            MeshData md;
            SkinData skin;
            bool loadedViaDraco = false;

#if BROMESH_HAS_DRACO
            auto dracoIt = prim.extensions.find("KHR_draco_mesh_compression");
            if (dracoIt != prim.extensions.end()) {
                const auto& ext = dracoIt->second;
                if (ext.IsObject() && ext.Has("bufferView")) {
                    int bvIdx = ext.Get("bufferView").GetNumberAsInt();
                    if (bvIdx >= 0 && bvIdx < static_cast<int>(model.bufferViews.size())) {
                        const auto& bv = model.bufferViews[bvIdx];
                        if (bv.buffer >= 0 && bv.buffer < static_cast<int>(model.buffers.size())) {
                            const auto& buf = model.buffers[bv.buffer];
                            if (bv.byteOffset <= buf.data.size() &&
                                bv.byteLength <= buf.data.size() - bv.byteOffset) {
                                const uint8_t* compressedData = buf.data.data() + bv.byteOffset;
                                DracoDecoded decoded = decodeDraco(compressedData, bv.byteLength);
                                if (decoded.ok()) {
                                    loadedViaDraco = true;
                                    auto findAttr = [&](uint32_t id) -> const DracoAttribute* {
                                        for (const auto& a : decoded.attributes) {
                                            if (a.uniqueId == id) return &a;
                                        }
                                        return nullptr;
                                    };

                                    const tinygltf::Value& attrs = ext.Has("attributes") ? ext.Get("attributes") : tinygltf::Value();

                                    // Positions
                                    if (attrs.IsObject() && attrs.Has("POSITION")) {
                                        if (!decoded.mesh.positions.empty()) {
                                            md.positions = std::move(decoded.mesh.positions);
                                        } else {
                                            uint32_t id = static_cast<uint32_t>(attrs.Get("POSITION").GetNumberAsInt());
                                            if (const auto* a = findAttr(id)) {
                                                extractDracoFloats(*a, 3, md.positions);
                                            }
                                        }
                                    } else if (!decoded.mesh.positions.empty()) {
                                        md.positions = std::move(decoded.mesh.positions);
                                    }

                                    // Indices
                                    md.indices = std::move(decoded.mesh.indices);
                                    if (md.indices.empty() && !md.positions.empty()) {
                                        size_t n = md.positions.size() / 3;
                                        md.indices.resize(n);
                                        for (size_t i = 0; i < n; ++i) md.indices[i] = static_cast<uint32_t>(i);
                                    }

                                    // Normals
                                    if (attrs.IsObject() && attrs.Has("NORMAL")) {
                                        if (!decoded.mesh.normals.empty()) {
                                            md.normals = std::move(decoded.mesh.normals);
                                        } else {
                                            uint32_t id = static_cast<uint32_t>(attrs.Get("NORMAL").GetNumberAsInt());
                                            if (const auto* a = findAttr(id)) {
                                                extractDracoFloats(*a, 3, md.normals);
                                            }
                                        }
                                    } else if (!decoded.mesh.normals.empty()) {
                                        md.normals = std::move(decoded.mesh.normals);
                                    }

                                    // UVs
                                    if (attrs.IsObject() && attrs.Has("TEXCOORD_0")) {
                                        if (!decoded.mesh.uvs.empty()) {
                                            md.uvs = std::move(decoded.mesh.uvs);
                                        } else {
                                            uint32_t id = static_cast<uint32_t>(attrs.Get("TEXCOORD_0").GetNumberAsInt());
                                            if (const auto* a = findAttr(id)) {
                                                extractDracoFloats(*a, 2, md.uvs);
                                            }
                                        }
                                    } else if (!decoded.mesh.uvs.empty()) {
                                        md.uvs = std::move(decoded.mesh.uvs);
                                    }

                                    // Tangents
                                    if (attrs.IsObject() && attrs.Has("TANGENT")) {
                                        uint32_t id = static_cast<uint32_t>(attrs.Get("TANGENT").GetNumberAsInt());
                                        if (const auto* a = findAttr(id)) {
                                            extractDracoFloats(*a, 4, md.tangents);
                                        }
                                    }

                                    // Colors
                                    if (attrs.IsObject() && attrs.Has("COLOR_0")) {
                                        if (!decoded.mesh.colors.empty()) {
                                            md.colors = std::move(decoded.mesh.colors);
                                        } else {
                                            uint32_t id = static_cast<uint32_t>(attrs.Get("COLOR_0").GetNumberAsInt());
                                            if (const auto* a = findAttr(id)) {
                                                extractDracoFloats(*a, 4, md.colors);
                                            }
                                        }
                                    } else if (!decoded.mesh.colors.empty()) {
                                        md.colors = std::move(decoded.mesh.colors);
                                    }

                                    // Skinning: every JOINTS_n/WEIGHTS_n set,
                                    // folded into 4 influences.
                                    std::vector<std::pair<std::vector<uint32_t>, std::vector<float>>> sets;
                                    for (int n = 0; attrs.IsObject(); ++n) {
                                        const std::string jn = "JOINTS_" + std::to_string(n);
                                        const std::string wn = "WEIGHTS_" + std::to_string(n);
                                        if (!attrs.Has(jn) || !attrs.Has(wn)) break;
                                        const auto* jAttr = findAttr(static_cast<uint32_t>(attrs.Get(jn).GetNumberAsInt()));
                                        const auto* wAttr = findAttr(static_cast<uint32_t>(attrs.Get(wn).GetNumberAsInt()));
                                        if (!jAttr || !wAttr) break;
                                        std::pair<std::vector<uint32_t>, std::vector<float>> s;
                                        extractDracoUints(*jAttr, 4, s.first);
                                        extractDracoFloats(*wAttr, 4, s.second);
                                        sets.push_back(std::move(s));
                                    }
                                    mergeInfluenceSets(sets, skin.boneIndices, skin.boneWeights);
                                }
                            }
                        }
                    }
                }
            }
#endif // BROMESH_HAS_DRACO

            if (!loadedViaDraco) {
                // Indices
                if (prim.indices >= 0 && prim.indices < static_cast<int>(model.accessors.size())) {
                    AccessorWalk iw;
                    const auto& accessor = model.accessors[prim.indices];
                    if (accessorWalk(model, prim.indices, iw)) {
                        md.indices.resize(iw.count);
                        if (accessor.componentType == TINYGLTF_COMPONENT_TYPE_UNSIGNED_SHORT) {
                            for (size_t i = 0; i < iw.count; ++i) {
                                uint16_t u = 0;
                                std::memcpy(&u, iw.base + i * iw.stride, 2);
                                md.indices[i] = u;
                            }
                        } else if (accessor.componentType == TINYGLTF_COMPONENT_TYPE_UNSIGNED_INT) {
                            for (size_t i = 0; i < iw.count; ++i) {
                                uint32_t u = 0;
                                std::memcpy(&u, iw.base + i * iw.stride, 4);
                                md.indices[i] = u;
                            }
                        } else if (accessor.componentType == TINYGLTF_COMPONENT_TYPE_UNSIGNED_BYTE) {
                            for (size_t i = 0; i < iw.count; ++i) {
                                md.indices[i] = iw.base[i * iw.stride];
                            }
                        } else {
                            md.indices.clear();
                        }
                    }
                }

                // Stride-aware: interleaved vertex buffers (bufferView
                // byteStride) and quantized/normalized integer storage
                // (KHR_mesh_quantization, unorm UVs) read correctly.
                auto readVec = [&](const char* attrName, std::vector<float>& dst, int components) {
                    auto it = prim.attributes.find(attrName);
                    if (it == prim.attributes.end()) return;
                    readAccessorFloats(model, it->second, components, dst);
                };

                readVec("POSITION", md.positions, 3);
                readVec("NORMAL",   md.normals,   3);
                readVec("TEXCOORD_0", md.uvs,     2);
                readVec("TANGENT",  md.tangents,  4);

                if (prim.indices < 0 && !md.positions.empty()) {
                    size_t n = md.positions.size() / 3;
                    md.indices.resize(n);
                    for (size_t i = 0; i < n; ++i) md.indices[i] = static_cast<uint32_t>(i);
                }

                // COLOR_0
                {
                    auto it = prim.attributes.find("COLOR_0");
                    if (it != prim.attributes.end() && it->second >= 0 &&
                        it->second < static_cast<int>(model.accessors.size())) {
                        const auto& accessor = model.accessors[it->second];
                        const bool rgb = accessor.type == TINYGLTF_TYPE_VEC3;
                        if (readAccessorFloats(model, it->second, 4, md.colors) && rgb) {
                            for (size_t i = 3; i < md.colors.size(); i += 4) md.colors[i] = 1.0f;
                        }
                    }
                }

                // Joints/weights: every JOINTS_n/WEIGHTS_n set, folded into
                // SkinData's 4 influences (heaviest 4, renormalized).
                {
                    std::vector<std::pair<std::vector<uint32_t>, std::vector<float>>> sets;
                    for (int n = 0;; ++n) {
                        auto itJ = prim.attributes.find("JOINTS_" + std::to_string(n));
                        auto itW = prim.attributes.find("WEIGHTS_" + std::to_string(n));
                        if (itJ == prim.attributes.end() || itW == prim.attributes.end()) break;
                        std::pair<std::vector<uint32_t>, std::vector<float>> s;
                        if (!readAccessorUints(model, itJ->second, 4, s.first)) break;
                        if (!readAccessorFloats(model, itW->second, 4, s.second)) break;
                        sets.push_back(std::move(s));
                    }
                    mergeInfluenceSets(sets, skin.boneIndices, skin.boneWeights);
                }
            }

            int skIdx = meshSkinIndex[mi];
            if (skIdx >= 0 && skIdx < static_cast<int>(scene.skeletons.size())) {
                skin.boneCount = scene.skeletons[skIdx].bones.size();
                skin.inverseBindMatrices.resize(skin.boneCount * 16);
                for (size_t j = 0; j < skin.boneCount; ++j)
                    std::memcpy(&skin.inverseBindMatrices[j * 16],
                                scene.skeletons[skIdx].bones[j].inverseBind,
                                16 * sizeof(float));
            }

            // Morph targets (supports dense and glTF 2.0 sparse accessors).
            std::vector<std::string> targetNames;
            if (mesh.extras.IsObject() && mesh.extras.Has("targetNames")) {
                const auto& tn = mesh.extras.Get("targetNames");
                if (tn.IsArray()) {
                    targetNames.reserve(tn.ArrayLen());
                    for (size_t ti = 0; ti < tn.ArrayLen(); ++ti) {
                        const auto& v = tn.Get(static_cast<int>(ti));
                        targetNames.push_back(v.IsString() ? v.Get<std::string>() : ("target_" + std::to_string(ti)));
                    }
                }
            }
            std::vector<MorphTarget> primTargets;
            primTargets.reserve(prim.targets.size());
            for (size_t ti = 0; ti < prim.targets.size(); ++ti) {
                const auto& targ = prim.targets[ti];
                MorphTarget mt;
                mt.name = (ti < targetNames.size() && !targetNames[ti].empty())
                    ? targetNames[ti] : ("target_" + std::to_string(ti));
                auto itP = targ.find("POSITION");
                if (itP != targ.end()) {
                    readAccessorFloats(model, itP->second, 3, mt.deltaPositions);
                }
                auto itN = targ.find("NORMAL");
                if (itN != targ.end()) {
                    readAccessorFloats(model, itN->second, 3, mt.deltaNormals);
                }
                primTargets.push_back(std::move(mt));
            }
            std::vector<float> defaultWeights;
            if (!primTargets.empty()) {
                defaultWeights.assign(primTargets.size(), 0.0f);
                for (size_t wi = 0; wi < std::min(mesh.weights.size(), defaultWeights.size()); ++wi) {
                    defaultWeights[wi] = static_cast<float>(mesh.weights[wi]);
                }
            }

            scene.meshes.push_back(std::move(md));
            scene.skins.push_back(std::move(skin));
            scene.meshSkeleton.push_back(skIdx);
            scene.meshMaterial.push_back(prim.material);
            scene.meshName.push_back(mesh.name);
            scene.meshGltfIndex.push_back(static_cast<int>(mi));
            scene.meshNodeIndex.push_back(meshFirstNode[mi]);
            scene.meshMorphTargets.push_back(std::move(primTargets));
            scene.meshDefaultWeights.push_back(std::move(defaultWeights));
        }
    }

    // Build images
    scene.images.reserve(model.images.size());
    for (const auto& gi : model.images) {
        Image img;
        img.name = gi.name;
        img.mimeType = gi.mimeType;
        img.width  = gi.width;
        img.height = gi.height;

        if (gi.width > 0 && gi.height > 0 && gi.width <= 16384 && gi.height <= 16384 &&
            gi.component >= 1 && gi.component <= 4 && (gi.bits == 8 || gi.bits == 16) && !gi.image.empty()) {
            const size_t px = static_cast<size_t>(gi.width) * static_cast<size_t>(gi.height);
            const size_t bpc = (gi.bits == 16) ? 2u : 1u;
            if (gi.image.size() >= px * static_cast<size_t>(gi.component) * bpc) {
                img.data.resize(px * 4);
                const int c = gi.component;
                const int bits = gi.bits;
                const uint8_t* src = gi.image.data();

                auto get8 = [&](size_t i, int channel) -> uint8_t {
                    if (bits == 16) {
                        uint16_t v = 0;
                        std::memcpy(&v, src + (i * static_cast<size_t>(c) + static_cast<size_t>(channel)) * 2u, 2);
                        return static_cast<uint8_t>(v >> 8);
                    }
                    return src[i * static_cast<size_t>(c) + static_cast<size_t>(channel)];
                };
                for (size_t i = 0; i < px; ++i) {
                    uint8_t r = 0, g = 0, b = 0, a = 255;
                    if (c >= 1) r = get8(i, 0);
                    if (c >= 2) g = get8(i, 1); else g = r;
                    if (c >= 3) b = get8(i, 2); else b = r;
                    if (c >= 4) a = get8(i, 3);
                    img.data[i*4 + 0] = r;
                    img.data[i*4 + 1] = g;
                    img.data[i*4 + 2] = b;
                    img.data[i*4 + 3] = a;
                }
            }
        }
        scene.images.push_back(std::move(img));
    }

    // Build materials
    scene.materials.reserve(model.materials.size());
    auto resolveImage = [&](int texIdx) -> int {
        if (texIdx < 0 || texIdx >= static_cast<int>(model.textures.size())) return -1;
        int src = model.textures[texIdx].source;
        if (src < 0 || src >= static_cast<int>(scene.images.size())) return -1;
        return src;
    };
    for (const auto& gm : model.materials) {
        Material mat;
        mat.name = gm.name;
        const auto& pbr = gm.pbrMetallicRoughness;
        if (pbr.baseColorFactor.size() == 4) {
            mat.baseColorFactor[0] = static_cast<float>(pbr.baseColorFactor[0]);
            mat.baseColorFactor[1] = static_cast<float>(pbr.baseColorFactor[1]);
            mat.baseColorFactor[2] = static_cast<float>(pbr.baseColorFactor[2]);
            mat.baseColorFactor[3] = static_cast<float>(pbr.baseColorFactor[3]);
        }
        mat.metallicFactor  = static_cast<float>(pbr.metallicFactor);
        mat.roughnessFactor = static_cast<float>(pbr.roughnessFactor);
        if (gm.emissiveFactor.size() == 3) {
            mat.emissiveFactor[0] = static_cast<float>(gm.emissiveFactor[0]);
            mat.emissiveFactor[1] = static_cast<float>(gm.emissiveFactor[1]);
            mat.emissiveFactor[2] = static_cast<float>(gm.emissiveFactor[2]);
        }
        mat.baseColorTexture         = resolveImage(pbr.baseColorTexture.index);
        mat.metallicRoughnessTexture = resolveImage(pbr.metallicRoughnessTexture.index);
        mat.normalTexture            = resolveImage(gm.normalTexture.index);
        mat.occlusionTexture         = resolveImage(gm.occlusionTexture.index);
        mat.emissiveTexture          = resolveImage(gm.emissiveTexture.index);
        mat.alphaMode                = gm.alphaMode.empty() ? "OPAQUE" : gm.alphaMode;
        mat.alphaCutoff              = static_cast<float>(gm.alphaCutoff);
        mat.doubleSided              = gm.doubleSided;
        mat.baseColorTexCoord        = pbr.baseColorTexture.texCoord;
        mat.unlit = (gm.extensions.find("KHR_materials_unlit") != gm.extensions.end()) ||
                    (gm.extensions.find("VRMC_materials_mtoon") != gm.extensions.end());
        scene.materials.push_back(std::move(mat));
    }

    // Build animations
    for (const auto& ganim : model.animations) {
        Animation anim;
        anim.name = ganim.name;
        anim.duration = 0.0f;
        int associatedSkel = -1;

        for (const auto& gch : ganim.channels) {
            AnimChannel ch;

            int boneIdx = -1;
            int skelIdx = -1;
            for (size_t si = 0; si < nodeToBone.size(); ++si) {
                auto it = nodeToBone[si].find(gch.target_node);
                if (it != nodeToBone[si].end()) {
                    boneIdx = it->second;
                    skelIdx = static_cast<int>(si);
                    break;
                }
            }
            if (boneIdx < 0) continue;
            if (associatedSkel < 0) associatedSkel = skelIdx;

            ch.boneIndex = boneIdx;
            if (gch.target_path == "translation") ch.path = AnimChannel::Path::Translation;
            else if (gch.target_path == "rotation") ch.path = AnimChannel::Path::Rotation;
            else if (gch.target_path == "scale")    ch.path = AnimChannel::Path::Scale;
            else continue;

            if (gch.sampler < 0 || static_cast<size_t>(gch.sampler) >= ganim.samplers.size()) continue;
            const auto& gs = ganim.samplers[gch.sampler];
            if (gs.interpolation == "STEP") ch.interp = AnimChannel::Interp::Step;
            else if (gs.interpolation == "CUBICSPLINE") ch.interp = AnimChannel::Interp::CubicSpline;
            else ch.interp = AnimChannel::Interp::Linear;

            if (readAccessorFloats(model, gs.input, 1, ch.times) && !ch.times.empty()) {
                anim.duration = std::max(anim.duration, ch.times.back());
            }

            // The output accessor's count is already in elements: for
            // CUBICSPLINE that is 3 per keyframe (in-tangent, value,
            // out-tangent), so it is not multiplied again. Normalized
            // integer rotations (KHR_mesh_quantization) read as floats.
            int stride = (ch.path == AnimChannel::Path::Rotation) ? 4 : 3;
            readAccessorFloats(model, gs.output, stride, ch.values);

            anim.channels.push_back(std::move(ch));
        }

        scene.animations.push_back(std::move(anim));
        scene.animationSkeleton.push_back(associatedSkel);
    }

    return scene;
}

#endif // BROMESH_HAS_GLTF

} // namespace bromesh
