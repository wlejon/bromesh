#pragma once

#include "embed/embed.h"
#include "host_class.h"
#include "object_builder.h"
#include "arg_reader.h"

#include <bromesh/mesh_data.h>
#include <bromesh/primitives/primitives.h>
#include <bromesh/primitives/par_primitives.h>
#include <bromesh/manipulation/transform.h>
#include <bromesh/manipulation/normals.h>
#include <bromesh/manipulation/weld.h>
#include <bromesh/manipulation/repair.h>
#include <bromesh/manipulation/simplify.h>
#include <bromesh/manipulation/subdivide.h>
#include <bromesh/manipulation/smooth.h>
#include <bromesh/manipulation/remesh.h>
#include <bromesh/manipulation/shrinkwrap.h>
#include <cstring>
#include <bromesh/manipulation/split_components.h>
#include <bromesh/manipulation/merge.h>
#include <bromesh/manipulation/skin.h>
#include <bromesh/manipulation/skin_transfer.h>
#include <bromesh/manipulation/sweep.h>
#include <bromesh/csg/boolean.h>
#include <bromesh/analysis/bbox.h>
#include <bromesh/analysis/sample.h>
#include <bromesh/analysis/raycast.h>
#include <bromesh/analysis/bvh.h>
#include <bromesh/analysis/intersect.h>
#include <bromesh/analysis/bake.h>
#include <bromesh/analysis/bake_texture.h>
#include <bromesh/analysis/bake_transfer.h>
#include <bromesh/analysis/convex_decomposition.h>
#include <bromesh/uv/projection.h>
#include <bromesh/uv/unwrap.h>
#include <bromesh/uv/uv_metrics.h>
#include <bromesh/optimization/meshlets.h>
#include <bromesh/optimization/analyze.h>
#include <bromesh/optimization/optimize.h>
#include <bromesh/optimization/spatial.h>
#include <bromesh/optimization/strips.h>
#include <bromesh/optimization/encode.h>
#include <bromesh/optimization/progressive.h>
#include <bromesh/manipulation/polygon.h>
#include <bromesh/reconstruction/reconstruct.h>
#include <bromesh/isosurface/marching_cubes.h>
#include <bromesh/isosurface/surface_nets.h>
#include <bromesh/isosurface/dual_contouring.h>
#include <bromesh/isosurface/transvoxel.h>
#include <bromesh/voxel/greedy_mesh.h>
#include <bromesh/voxel/voxel_chunk.h>
#include <bromesh/animation/pose.h>
#include <bromesh/animation/ik.h>
#include <bromesh/animation/retarget.h>
#include <bromesh/animation/locomotion.h>
#include <bromesh/rigging/rig_spec.h>
#include <bromesh/rigging/landmarks.h>
#include <bromesh/rigging/landmark_detect.h>
#include <bromesh/rigging/skeleton_fit.h>
#include <bromesh/rigging/auto_rig.h>
#include <bromesh/rigging/skin_validate.h>
#if BROMESH_HAS_GLTF
#include <bromesh/io/gltf.h>
#endif
#include <bromesh/isosurface/jit/sdf_node.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace bromesh::api {

inline constexpr uint32_t kHostMeshTag        = 0x4D455348u; // 'MESH'
inline constexpr uint32_t kHostMeshBVHTag     = 0x4D425648u; // 'MBVH'
inline constexpr uint32_t kHostProgressiveTag = 0x504D5348u; // 'PMSH'
inline constexpr uint32_t kHostSkinDataTag    = 0x534B494Eu; // 'SKIN'
inline constexpr uint32_t kHostSkeletonTag    = 0x534B454Cu; // 'SKEL'
inline constexpr uint32_t kHostJointTag       = 0x4A4F4E54u; // 'JONT'
inline constexpr uint32_t kHostSkeletonRigTag = 0x53524947u; // 'SRIG'
inline constexpr uint32_t kHostPoseTag        = 0x504F5345u; // 'POSE'
inline constexpr uint32_t kHostAnimationTag   = 0x414E494Du; // 'ANIM'
inline constexpr uint32_t kHostVoxelChunkTag  = 0x564F5843u; // 'VOXC'
inline constexpr uint32_t kHostSdfGraphTag    = 0x53444647u; // 'SDFG'

struct HostSdfGraph {
    bromesh::SdfGraph graph;
    uint32_t tag = kHostSdfGraphTag;
};

struct HostMesh {
    bromesh::MeshData mesh;
    uint32_t tag = kHostMeshTag;
};

struct HostMeshBVH {
    std::unique_ptr<bromesh::MeshBVH> bvh;
    bromesh::MeshData meshCopy;
    uint32_t tag = kHostMeshBVHTag;
};

struct HostProgressiveMesh {
    std::unique_ptr<bromesh::ProgressiveMesh> pm;
    uint32_t tag = kHostProgressiveTag;
};

struct HostSkinData {
    bromesh::SkinData skin;
    uint32_t tag = kHostSkinDataTag;
};

struct HostSkeleton {
    bromesh::Skeleton skeleton;
    uint32_t tag = kHostSkeletonTag;
};

struct HostJoint {
    bromesh::Bone bone;
    int index = -1;
    uint32_t tag = kHostJointTag;
};

struct HostSkeletonRig {
    bromesh::RigSpec spec;
    uint32_t tag = kHostSkeletonRigTag;
};

struct HostPose {
    bromesh::Pose pose;
    uint32_t tag = kHostPoseTag;
};

struct HostAnimation {
    bromesh::Animation animation;
    uint32_t tag = kHostAnimationTag;
};

struct HostVoxelChunk {
    std::unique_ptr<bromesh::VoxelChunk> chunk;
    uint32_t tag = kHostVoxelChunkTag;
};

// ---------------------------------------------------------------------------
// Host Classes
// ---------------------------------------------------------------------------
extern HostClass g_meshClass;
extern HostClass g_meshBvhClass;
extern HostClass g_progressiveMeshClass;
extern HostClass g_capsuleFieldClass;
extern HostClass g_lsystemClass;
extern HostClass g_polyMeshClass;
extern HostClass g_sdfGraphClass;

extern HostClass g_skinDataClass;
extern HostClass g_skeletonClass;
extern HostClass g_jointClass;
extern HostClass g_skeletonRigClass;
extern HostClass g_poseClass;
extern HostClass g_animationClass;
extern HostClass g_voxelChunkClass;

// ---------------------------------------------------------------------------
// Unwrap Helpers
// ---------------------------------------------------------------------------
inline HostMesh* unwrapMesh(Value v) {
    void* ptr = g_meshClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostMesh*>(ptr);
    return (h && h->tag == kHostMeshTag) ? h : nullptr;
}

// Every library routine indexes positions (and the attribute streams) with
// each triangle index unchecked, so a script-supplied index list must name
// only existing vertices before it reaches one. Throws a RangeError and
// returns false otherwise.
inline bool triangleIndicesOk(const std::vector<uint32_t>& indices, size_t vertexCount, const char* what) {
    if (indices.size() % 3 != 0) {
        ev::throwTypeError(std::string(what) + ": indices length must be a multiple of 3");
        return false;
    }
    for (uint32_t idx : indices) {
        if (idx >= vertexCount) {
            ev::throwRangeError(std::string(what) + ": index " + std::to_string(idx) +
                                " is out of range for " + std::to_string(vertexCount) + " vertices");
            return false;
        }
    }
    return true;
}

inline HostMeshBVH* unwrapBVH(Value v) {
    void* ptr = g_meshBvhClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostMeshBVH*>(ptr);
    return (h && h->tag == kHostMeshBVHTag) ? h : nullptr;
}

inline HostProgressiveMesh* unwrapPM(Value v) {
    void* ptr = g_progressiveMeshClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostProgressiveMesh*>(ptr);
    return (h && h->tag == kHostProgressiveTag) ? h : nullptr;
}

inline HostSkinData* unwrapSkinData(Value v) {
    void* ptr = g_skinDataClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostSkinData*>(ptr);
    return (h && h->tag == kHostSkinDataTag) ? h : nullptr;
}

inline HostSkeleton* unwrapSkeleton(Value v) {
    void* ptr = g_skeletonClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostSkeleton*>(ptr);
    return (h && h->tag == kHostSkeletonTag) ? h : nullptr;
}

inline HostJoint* unwrapJoint(Value v) {
    void* ptr = g_jointClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostJoint*>(ptr);
    return (h && h->tag == kHostJointTag) ? h : nullptr;
}

inline HostSkeletonRig* unwrapSkeletonRig(Value v) {
    void* ptr = g_skeletonRigClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostSkeletonRig*>(ptr);
    return (h && h->tag == kHostSkeletonRigTag) ? h : nullptr;
}

inline HostPose* unwrapPose(Value v) {
    void* ptr = g_poseClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostPose*>(ptr);
    return (h && h->tag == kHostPoseTag) ? h : nullptr;
}

inline HostAnimation* unwrapAnimation(Value v) {
    void* ptr = g_animationClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostAnimation*>(ptr);
    return (h && h->tag == kHostAnimationTag) ? h : nullptr;
}

inline HostVoxelChunk* unwrapVoxelChunk(Value v) {
    void* ptr = g_voxelChunkClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostVoxelChunk*>(ptr);
    return (h && h->tag == kHostVoxelChunkTag) ? h : nullptr;
}

inline HostSdfGraph* unwrapSdfGraph(Value v) {
    void* ptr = g_sdfGraphClass.unwrap(v);
    if (!ptr) return nullptr;
    auto* h = static_cast<HostSdfGraph*>(ptr);
    return (h && h->tag == kHostSdfGraphTag) ? h : nullptr;
}

// ---------------------------------------------------------------------------
// Wrap Helpers
// ---------------------------------------------------------------------------
inline Value wrapMesh(bromesh::MeshData mesh) {
    auto h = std::make_unique<HostMesh>();
    h->mesh = std::move(mesh);
    return g_meshClass.createInstance(std::move(h));
}

inline Value wrapSkinData(bromesh::SkinData skin) {
    auto h = std::make_unique<HostSkinData>();
    h->skin = std::move(skin);
    return g_skinDataClass.createInstance(std::move(h));
}

inline Value wrapSkeleton(bromesh::Skeleton skel) {
    auto h = std::make_unique<HostSkeleton>();
    h->skeleton = std::move(skel);
    return g_skeletonClass.createInstance(std::move(h));
}

inline Value wrapPose(bromesh::Pose pose) {
    auto h = std::make_unique<HostPose>();
    h->pose = std::move(pose);
    return g_poseClass.createInstance(std::move(h));
}

inline Value wrapAnimation(bromesh::Animation anim) {
    auto h = std::make_unique<HostAnimation>();
    h->animation = std::move(anim);
    return g_animationClass.createInstance(std::move(h));
}

inline Value wrapJoint(bromesh::Bone bone, int index = -1) {
    auto h = std::make_unique<HostJoint>();
    h->bone = std::move(bone);
    h->index = index;
    return g_jointClass.createInstance(std::move(h));
}

inline Value wrapSkeletonRig(bromesh::RigSpec spec) {
    auto h = std::make_unique<HostSkeletonRig>();
    h->spec = std::move(spec);
    return g_skeletonRigClass.createInstance(std::move(h));
}

inline Value wrapSdfGraph(bromesh::SdfGraph graph) {
    auto h = std::make_unique<HostSdfGraph>();
    h->graph = std::move(graph);
    return g_sdfGraphClass.createInstance(std::move(h));
}

// ---------------------------------------------------------------------------
// TypedArray Creation and Conversion
// ---------------------------------------------------------------------------
inline Value makeFloat32Array(const float* data, size_t count) {
    Value arr = ev::createTypedArray(ev::elements::Float32, static_cast<uint32_t>(count));
    if (data && count > 0) {
        ev::fillTypedArray(arr, std::span<const uint8_t>(reinterpret_cast<const uint8_t*>(data), count * sizeof(float)));
    }
    return arr;
}

inline Value makeUint32Array(const uint32_t* data, size_t count) {
    Value arr = ev::createTypedArray(ev::elements::Uint32, static_cast<uint32_t>(count));
    if (data && count > 0) {
        ev::fillTypedArray(arr, std::span<const uint8_t>(reinterpret_cast<const uint8_t*>(data), count * sizeof(uint32_t)));
    }
    return arr;
}

inline Value makeUint8Array(const uint8_t* data, size_t count) {
    Value arr = ev::createTypedArray(ev::elements::Uint8, static_cast<uint32_t>(count));
    if (data && count > 0) {
        ev::fillTypedArray(arr, std::span<const uint8_t>(data, count));
    }
    return arr;
}

inline bool readFloat32Array(Value val, const float*& outData, size_t& outCount) {
    outData = nullptr;
    outCount = 0;
    ev::TypedArrayInfo info = ev::typedArrayInfo(val);
    if (!info || info.elementKind != ev::elements::Float32) return false;
    outData = reinterpret_cast<const float*>(info.data);
    outCount = info.elementCount;
    return true;
}

inline bool readUint32Array(Value val, const uint32_t*& outData, size_t& outCount) {
    outData = nullptr;
    outCount = 0;
    ev::TypedArrayInfo info = ev::typedArrayInfo(val);
    if (!info || info.elementKind != ev::elements::Uint32) return false;
    outData = reinterpret_cast<const uint32_t*>(info.data);
    outCount = info.elementCount;
    return true;
}

inline bool readUint8Array(Value val, const uint8_t*& outData, size_t& outCount) {
    outData = nullptr;
    outCount = 0;
    ev::TypedArrayInfo info = ev::typedArrayInfo(val);
    if (!info || (info.elementKind != ev::elements::Uint8 && info.elementKind != ev::elements::Uint8Clamped)) {
        return false;
    }
    outData = reinterpret_cast<const uint8_t*>(info.data);
    outCount = info.elementCount;
    return true;
}

inline std::vector<float> toFloatVector(Value val) {
    const float* fptr = nullptr;
    size_t fcount = 0;
    if (readFloat32Array(val, fptr, fcount)) {
        return std::vector<float>(fptr, fptr + fcount);
    }
    std::vector<float> result;
    if (ev::isObject(val)) {
        // Property/element reads may allocate (getters, lazy shapes), so the
        // array and each element are rooted; the component reads are
        // converted to doubles at once, since a number is an immediate.
        ev::Persistent arr(val);
        Value lenVal = ev::getProperty(arr.get(), "length");
        if (ev::isNumber(lenVal)) {
            const size_t n = lengthValue(lenVal);
            if (!copyLengthOk(n)) return result;
            result.reserve(std::min<size_t>(n, kReserveCap));
            auto num = [](Value v, double& out) {
                if (ev::isUndefined(v)) return false;
                out = ev::toDouble(v);
                return true;
            };
            for (size_t i = 0; i < n; ++i) {
                ev::Persistent elem(ev::getElement(arr.get(), static_cast<uint32_t>(i)));
                if (ev::isNumber(elem.get())) {
                    result.push_back(static_cast<float>(ev::toDouble(elem.get())));
                } else if (ev::isObject(elem.get())) {
                    // Possible {x, y, z} or [x, y, z]
                    double c[3];
                    if (num(ev::getProperty(elem.get(), "x"), c[0]) &&
                        num(ev::getProperty(elem.get(), "y"), c[1]) &&
                        num(ev::getProperty(elem.get(), "z"), c[2])) {
                        for (double d : c) result.push_back(static_cast<float>(d));
                    } else if (num(ev::getElement(elem.get(), 0), c[0]) &&
                               num(ev::getElement(elem.get(), 1), c[1]) &&
                               num(ev::getElement(elem.get(), 2), c[2])) {
                        for (double d : c) result.push_back(static_cast<float>(d));
                    }
                }
            }
        }
    }
    return result;
}

inline std::vector<uint32_t> toUint32Vector(Value val) {
    const uint32_t* uptr = nullptr;
    size_t ucount = 0;
    if (readUint32Array(val, uptr, ucount)) {
        return std::vector<uint32_t>(uptr, uptr + ucount);
    }
    std::vector<uint32_t> result;
    if (ev::isObject(val)) {
        ev::Persistent arr(val);  // rooted across the allocating reads
        Value lenVal = ev::getProperty(arr.get(), "length");
        if (ev::isNumber(lenVal)) {
            const size_t n = lengthValue(lenVal);
            if (!copyLengthOk(n)) return result;
            result.reserve(std::min<size_t>(n, kReserveCap));
            for (size_t i = 0; i < n; ++i) {
                Value elem = ev::getElement(arr.get(), static_cast<uint32_t>(i));
                result.push_back(toUint32Wrap(ev::toDouble(elem)));
            }
        }
    }
    return result;
}

inline std::vector<uint8_t> toUint8Vector(Value val) {
    const uint8_t* uptr = nullptr;
    size_t ucount = 0;
    if (readUint8Array(val, uptr, ucount)) {
        return std::vector<uint8_t>(uptr, uptr + ucount);
    }
    std::vector<uint8_t> result;
    if (ev::isObject(val)) {
        ev::Persistent arr(val);  // rooted across the allocating reads
        Value lenVal = ev::getProperty(arr.get(), "length");
        if (ev::isNumber(lenVal)) {
            const size_t n = lengthValue(lenVal);
            if (!copyLengthOk(n)) return result;
            result.reserve(std::min<size_t>(n, kReserveCap));
            for (size_t i = 0; i < n; ++i) {
                Value elem = ev::getElement(arr.get(), static_cast<uint32_t>(i));
                result.push_back(static_cast<uint8_t>(toUint32Wrap(ev::toDouble(elem))));
            }
        }
    }
    return result;
}

// ---------------------------------------------------------------------------
// Module Installation Entry Points
// ---------------------------------------------------------------------------
void ensureMeshClassesInstalled();
void ensureRiggingClassesInstalled();

void initMeshCore(ObjectBuilder& proto, HostClass& cls);
void initMeshOps(ObjectBuilder& proto, HostClass& cls);
void initMeshAnalysis(ObjectBuilder& proto, HostClass& cls);
void initMeshIsosurface(HostClass& cls);

void initMeshPlants(HostClass& cls);
void initMeshIo(ObjectBuilder& proto, HostClass& cls);

void initMeshBvh(HostClass& cls);
void initProgressiveMesh(HostClass& cls);
void initCapsuleField(HostClass& cls);
void initLSystem(HostClass& cls);
void initPolyMesh(HostClass& cls);
void initMeshSdf(ObjectBuilder& proto, HostClass& cls);
void initMeshTetrahedra(ObjectBuilder& proto, HostClass& cls);
void initSdfGraph(HostClass& cls);

// A path the app handed a loader, as the host's resolver sees it (api.h
// setPathResolver; as given when none is set), after the host's access gate
// allowed reading it (embed/embed_access.h, asked with the path absolute and
// lexically normal). A refusal is thrown (an Error, code EACCES, the path) and
// never returns, so nothing is opened (native_mesh_io.cpp).
std::string meshReadPath(const std::string& path);
// The same for a file about to be written, asked as a Write: its parent
// directory is what gets resolved, since the file itself does not exist yet.
std::string meshWritePath(const std::string& path);

void initRiggingCore(HostClass& skinCls, HostClass& skelCls, HostClass& jointCls,
                     HostClass& rigCls, HostClass& voxelCls);
void initRiggingAnim(HostClass& poseCls, HostClass& animCls, HostClass& meshCls,
                     ObjectBuilder& ikBuilder);
void initRiggingMesh(HostClass& meshCls);

Value makeMeshNamespace();
Value makeRiggingNamespace();

} // namespace bromesh::api
