#include "bromesh/rigging/auto_rig.h"
#include "bromesh/animation/pose.h"
#include "bromesh/rigging/bbw.h"
#include "bromesh/rigging/bone_heat.h"
#include "bromesh/rigging/skeleton_fit.h"
#include "bromesh/rigging/voxel_bind.h"
#include "bromesh/rigging/weight_smooth.h"

#include <cmath>
#include <cstring>

namespace bromesh {

namespace {

SkinData dispatchWeighting(const MeshData& mesh,
                           const Skeleton& skeleton,
                           const WeightingOptions& w,
                           WeightingMethod& chosen) {
    WeightingMethod m = w.method;
    if (m == WeightingMethod::Auto) m = autoSelectWeightingMethod(mesh);
    chosen = m;
    switch (m) {
        case WeightingMethod::BoneHeat: return boneHeatWeights(mesh, skeleton, w.boneHeat);
        case WeightingMethod::BBW:      return bbwWeights(mesh, skeleton, w.bbw);
        case WeightingMethod::VoxelBind:
        default:                        return voxelBindWeights(mesh, skeleton, w.voxel);
    }
}

size_t countInfluences(const WeightingOptions& w, WeightingMethod m) {
    switch (m) {
        case WeightingMethod::BoneHeat: return (size_t)w.boneHeat.maxInfluences;
        case WeightingMethod::BBW:      return (size_t)w.bbw.maxInfluences;
        case WeightingMethod::VoxelBind:
        default:                        return (size_t)w.voxel.maxInfluences;
    }
}

// Detect weighting failure by scanning for non-leaf bones that are
// effectively dead — either zero total influence, OR not the top
// influence on any vertex. A bone that is nobody's dominant bone cannot
// drive any visible mesh region during animation, so rotating it is a
// no-op and the mesh tears at the boundary between neighboring bones
// that absorbed its territory.
//
// BoneHeat/BBW use ray visibility and can fully orphan interior bones
// when the skeleton lies inside overlapping shells (common in MeshyAI
// "generate" outputs). VoxelBind routes through a voxel grid and is
// typically robust enough to restore hierarchy coverage.
//
// Leaf bones losing dominance is common (tight toes/fingertips) and not
// catastrophic, so we only flag failure for non-leaf bones.
bool weightingProducedOrphanedNonLeafBones(const Skeleton& skel,
                                           const SkinData& skin,
                                           size_t stride) {
    const size_t nBones = skel.bones.size();
    if (nBones == 0 || skin.boneWeights.empty()) return false;

    std::vector<uint8_t> hasChildren(nBones, 0);
    for (size_t b = 0; b < nBones; ++b) {
        int p = skel.bones[b].parent;
        if (p >= 0 && (size_t)p < nBones) hasChildren[p] = 1;
    }

    std::vector<float> sumW(nBones, 0.0f);
    std::vector<uint32_t> dominantCount(nBones, 0);
    const size_t vCount = skin.boneWeights.size() / stride;
    for (size_t v = 0; v < vCount; ++v) {
        float bestW = 0.0f;
        uint32_t bestB = 0;
        for (size_t k = 0; k < stride; ++k) {
            uint32_t b = skin.boneIndices[v * stride + k];
            float    w = skin.boneWeights[v * stride + k];
            if (b < nBones) sumW[b] += w;
            if (w > bestW) { bestW = w; bestB = b; }
        }
        if (bestW > 0.0f && bestB < nBones) dominantCount[bestB]++;
    }

    for (size_t b = 0; b < nBones; ++b) {
        if (!hasChildren[b]) continue;
        if (sumW[b] <= 0.0f) return true;
        if (dominantCount[b] == 0) return true;
    }
    return false;
}

SkinWeightResult runComputeSkinWeights(const MeshData& mesh,
                                       const Skeleton& skeleton,
                                       const WeightingOptions& wopts) {
    SkinWeightResult r;
    Skeleton resolved = skeleton;
    ensureInverseBindMatrices(resolved);

    for (size_t i = 0; i < resolved.bones.size(); ++i) {
        const auto& b = resolved.bones[i];
        float tx = b.localT[0], ty = b.localT[1], tz = b.localT[2];
        float lenSq = tx*tx + ty*ty + tz*tz;
        if (b.parent >= 0 && lenSq < 1e-10f) {
            r.warnings.push_back("zero-length bone: " + b.name);
        }
    }

    r.skin = dispatchWeighting(mesh, resolved, wopts, r.methodUsed);

    // If Auto picked BoneHeat/BBW and it orphaned interior bones, retry with
    // VoxelBind. Only triggered for Auto — if the caller explicitly asked for
    // a method, respect that.
    if (wopts.method == WeightingMethod::Auto &&
        r.methodUsed != WeightingMethod::VoxelBind) {
        size_t stride = countInfluences(wopts, r.methodUsed);
        if (weightingProducedOrphanedNonLeafBones(resolved, r.skin, stride)) {
            r.warnings.push_back(
                std::string("weighting fallback: ") +
                weightingMethodName(r.methodUsed) +
                " orphaned non-leaf bones; retrying with voxel");
            WeightingOptions retry = wopts;
            retry.method = WeightingMethod::VoxelBind;
            r.skin = dispatchWeighting(mesh, resolved, retry, r.methodUsed);
        }
    }

    // Post-process smoothing (safe with 0 iterations; just renormalizes).
    WeightPostProcessOptions smoothOpts;
    smoothOpts.iterations = wopts.smoothIterations;
    smoothOpts.alpha      = wopts.smoothAlpha;
    smoothOpts.minWeight  = wopts.minWeight;
    postProcessWeights(mesh, r.skin, smoothOpts);

    size_t stride = countInfluences(wopts, r.methodUsed);
    size_t orphans = 0;
    for (size_t v = 0; v < mesh.vertexCount(); ++v) {
        bool any = false;
        for (size_t k = 0; k < stride; ++k) {
            if (r.skin.boneWeights[v * stride + k] > 0.0f) { any = true; break; }
        }
        if (!any) ++orphans;
    }
    if (orphans > 0) {
        r.warnings.push_back("orphan vertices without bone influence: "
                             + std::to_string(orphans));
    }
    return r;
}

AutoRigResult runAutoRig(const MeshData& mesh,
                         const RigSpec& spec,
                         const Landmarks& landmarks,
                         const WeightingOptions& wopts) {
    AutoRigResult r;
    r.missingLandmarks = bromesh::missingLandmarks(spec, landmarks);
    r.skeleton = fitSkeleton(spec, landmarks, mesh);

    SkinWeightResult wr = runComputeSkinWeights(mesh, r.skeleton, wopts);
    r.skin       = std::move(wr.skin);
    r.methodUsed = wr.methodUsed;
    r.warnings   = std::move(wr.warnings);
    return r;
}

} // namespace

SkinWeightResult computeSkinWeights(const MeshData& mesh,
                                    const Skeleton& skeleton,
                                    const WeightingOptions& wopts) {
    return runComputeSkinWeights(mesh, skeleton, wopts);
}

AutoRigResult autoRig(const MeshData& mesh,
                      const RigSpec& spec,
                      const Landmarks& landmarks,
                      const WeightingOptions& wopts) {
    return runAutoRig(mesh, spec, landmarks, wopts);
}

AutoRigResult autoRig(const MeshData& mesh,
                      const RigSpec& spec,
                      const Landmarks& landmarks,
                      const VoxelBindOptions& bindOpts) {
    WeightingOptions w;
    w.method = WeightingMethod::VoxelBind;
    w.voxel  = bindOpts;
    w.smoothIterations = bindOpts.smoothIterations;
    w.smoothAlpha      = bindOpts.smoothAlpha;
    w.minWeight        = bindOpts.minWeight;
    return runAutoRig(mesh, spec, landmarks, w);
}

} // namespace bromesh
