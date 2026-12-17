#pragma once

#include "bromesh/mesh_data.h"
#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace bromesh {

/// Decoded image payload from a glTF. RGBA8, top-left origin, tightly packed
/// (stride = width * 4).
struct Image {
    std::string name;               ///< original image name or "" if unnamed
    std::string mimeType;            ///< e.g. "image/png", "image/jpeg"
    int width  = 0;
    int height = 0;
    std::vector<uint8_t> data;       ///< RGBA8, size = width * height * 4
};

/// Flat PBR material subset (glTF metallic-roughness model). Texture indices
/// refer to entries in GltfScene::images; -1 means no texture.
///
/// Packing follows the glTF 2.0 spec:
///   - metallicRoughnessTexture: G = roughness, B = metallic.
///   - occlusionTexture:         R channel used.
///   - normalTexture:            tangent-space RGB (xyz = sampled directly).
///   - emissiveTexture:          RGB, multiplied by emissiveFactor.
struct Material {
    std::string name;
    float baseColorFactor[4] = {1.0f, 1.0f, 1.0f, 1.0f};
    float metallicFactor     = 1.0f;
    float roughnessFactor    = 1.0f;
    float emissiveFactor[3]  = {0.0f, 0.0f, 0.0f};
    int   baseColorTexture         = -1;
    int   metallicRoughnessTexture = -1;
    int   normalTexture            = -1;
    int   occlusionTexture         = -1;
    int   emissiveTexture          = -1;
    std::string alphaMode          = "OPAQUE"; ///< "OPAQUE" | "MASK" | "BLEND"
    float alphaCutoff              = 0.5f;
    bool  doubleSided              = false;
    bool  unlit                    = false;
    int   baseColorTexCoord        = 0;
};

/// glTF scene-graph node (preserving original indices for VRM humanoid,
/// expression morphTargetBinds, SpringBone, and node constraints).
struct GltfNode {
    std::string name;
    int parent = -1;
    std::vector<int> children;
    int mesh = -1; ///< index into glTF meshes[] (-1 if none)
    int skin = -1; ///< index into GltfScene::skeletons (-1 if none)
    float translation[3] = {0.0f, 0.0f, 0.0f};
    float rotation[4]    = {0.0f, 0.0f, 0.0f, 1.0f}; ///< xyzw quaternion
    float scale[3]       = {1.0f, 1.0f, 1.0f};
};

/// Result of loading a glTF/GLB/VRM file.
///
/// Parallel arrays: for each mesh primitive i,
///   - skins[i] holds its per-vertex bone weights/indices (empty if unskinned)
///   - meshSkeleton[i] is the index into skeletons (-1 if unskinned)
///   - meshMaterial[i] is the index into materials (-1 if untextured)
///   - meshName[i] is the owning glTF mesh's name
///   - meshGltfIndex[i] is the owning glTF mesh index
///   - meshNodeIndex[i] is the first glTF node referencing that mesh (-1 if none)
///   - meshMorphTargets[i] holds per-primitive morph targets (positions/normals)
///   - meshDefaultWeights[i] holds default morph target weights
///
/// Animations target skeletons by index via animationSkeleton[k]. Most files
/// have a single skeleton and all animations bound to it.
struct GltfScene {
    std::vector<MeshData>  meshes;
    std::vector<SkinData>  skins;
    std::vector<int>       meshSkeleton;
    std::vector<int>       meshMaterial;
    std::vector<std::string> meshName;
    std::vector<int>       meshGltfIndex;
    std::vector<int>       meshNodeIndex;
    std::vector<std::vector<MorphTarget>> meshMorphTargets;
    std::vector<std::vector<float>>       meshDefaultWeights;
    std::vector<Skeleton>  skeletons;
    std::vector<std::vector<int>> skinJointNodes;
    std::vector<Animation> animations;
    std::vector<int>       animationSkeleton;
    std::vector<Material>  materials;
    std::vector<Image>     images;
    std::vector<GltfNode>  nodes;
    std::string            rawJson; ///< original glTF JSON chunk / ASCII JSON
};

/// Load a glTF or GLB file. Returns empty scene on failure.
/// Populates meshes, skins, skeletons, and animations. Each mesh is paired
/// with its skin (if any) at the same index; unskinned meshes get an empty
/// SkinData and meshSkeleton[i] == -1.
GltfScene loadGLTF(const std::string& path);

struct GltfLoadOptions {
    /// Asked about each external file a .gltf names (buffers, images), with
    /// its absolute, link-resolved path: true to read it. Unset, only files
    /// under the .gltf's own directory are read, so a file cannot reach
    /// outside its folder (`../textures/a.png` included). A host with an
    /// access policy passes it here instead, and then `../textures` is read
    /// wherever the policy lets the program read.
    std::function<bool(const std::string& absPath)> allowExternal;
};
GltfScene loadGLTF(const std::string& path, const GltfLoadOptions& options);

/// Save a full glTF scene (meshes, skins, skeletons, animations, materials, images).
bool saveGLTF(const GltfScene& scene, const std::string& path);

/// Save a single unskinned mesh. Convenience wrapper.
bool saveGLTF(const MeshData& mesh, const std::string& path);

/// Save a mesh with optional skin + skeleton + animations.
/// If skin or skeleton is null/nullopt, the output is unskinned. Animations are only
/// emitted when a skeleton is provided.
bool saveGLTF(const MeshData& mesh,
              const SkinData* skin,
              const Skeleton* skeleton,
              const std::vector<Animation>& animations,
              const std::string& path);

/// Overload using explicit std::optional reference wrappers for nullable skin and skeleton contracts.
bool saveGLTF(const MeshData& mesh,
              std::optional<std::reference_wrapper<const SkinData>> skin,
              std::optional<std::reference_wrapper<const Skeleton>> skeleton,
              const std::vector<Animation>& animations,
              const std::string& path);

} // namespace bromesh
