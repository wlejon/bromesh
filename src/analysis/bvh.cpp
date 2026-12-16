#include "bromesh/analysis/bvh.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace bromesh {

// --- Local helpers -----------------------------------------------------------

namespace {

inline void triBounds(const MeshData& mesh, uint32_t tri,
                      float outMin[3], float outMax[3],
                      float outCentroid[3])
{
    const uint32_t i0 = mesh.indices[tri * 3 + 0];
    const uint32_t i1 = mesh.indices[tri * 3 + 1];
    const uint32_t i2 = mesh.indices[tri * 3 + 2];
    const float* p0 = &mesh.positions[i0 * 3];
    const float* p1 = &mesh.positions[i1 * 3];
    const float* p2 = &mesh.positions[i2 * 3];
    for (int a = 0; a < 3; ++a) {
        float lo = std::min(p0[a], std::min(p1[a], p2[a]));
        float hi = std::max(p0[a], std::max(p1[a], p2[a]));
        outMin[a] = lo;
        outMax[a] = hi;
        outCentroid[a] = (p0[a] + p1[a] + p2[a]) * (1.0f / 3.0f);
    }
}

inline void expandBBox(float dstMin[3], float dstMax[3],
                       const float srcMin[3], const float srcMax[3])
{
    for (int a = 0; a < 3; ++a) {
        if (srcMin[a] < dstMin[a]) dstMin[a] = srcMin[a];
        if (srcMax[a] > dstMax[a]) dstMax[a] = srcMax[a];
    }
}

inline void expandPoint(float dstMin[3], float dstMax[3], const float p[3])
{
    for (int a = 0; a < 3; ++a) {
        if (p[a] < dstMin[a]) dstMin[a] = p[a];
        if (p[a] > dstMax[a]) dstMax[a] = p[a];
    }
}

// Möller-Trumbore — returns true with (t, u, v) if the ray hits the triangle
// at positive distance. u,v are the barycentric coords for v1,v2 (v0 weight
// implicit = 1 - u - v). The edge tests take a sliver of tolerance in
// barycentric space, as bromesh::raycast's do: a ray exactly on an edge two
// triangles share can round just outside both and slip between them.
constexpr float kEdgeTolerance = 1e-4f;
inline bool rayTriangle(
    const float* orig, const float* dir,
    const float* v0, const float* v1, const float* v2,
    float& t, float& u, float& v)
{
    float e1[3] = { v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2] };
    float e2[3] = { v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2] };

    float h[3] = {
        dir[1] * e2[2] - dir[2] * e2[1],
        dir[2] * e2[0] - dir[0] * e2[2],
        dir[0] * e2[1] - dir[1] * e2[0]
    };
    float a = e1[0] * h[0] + e1[1] * h[1] + e1[2] * h[2];
    if (std::fabs(a) < 1e-10f) return false;

    float f = 1.0f / a;
    float s[3] = { orig[0] - v0[0], orig[1] - v0[1], orig[2] - v0[2] };
    u = f * (s[0] * h[0] + s[1] * h[1] + s[2] * h[2]);
    if (u < -kEdgeTolerance || u > 1.0f + kEdgeTolerance) return false;

    float q[3] = {
        s[1] * e1[2] - s[2] * e1[1],
        s[2] * e1[0] - s[0] * e1[2],
        s[0] * e1[1] - s[1] * e1[0]
    };
    v = f * (dir[0] * q[0] + dir[1] * q[1] + dir[2] * q[2]);
    if (v < -kEdgeTolerance || u + v > 1.0f + kEdgeTolerance) return false;

    t = f * (e2[0] * q[0] + e2[1] * q[1] + e2[2] * q[2]);
    return t > 0.0f;
}

// Kay-Kajiya slab test. invDir is 1/direction (component-wise). Returns the
// entry distance tMin if the ray hits the box within [0, tMax], else a
// negative sentinel. Handles infinities (axis-aligned rays) correctly because
// IEEE 0*inf produces NaN which the min/max branches tolerate: we use a form
// that avoids NaN via the classic Williams "Efficient and Robust Ray-Box"
// trick.
inline bool slabTest(const float bboxMin[3], const float bboxMax[3],
                     const float origin[3], const float invDir[3],
                     float tMax, float& tEntry)
{
    float tx1 = (bboxMin[0] - origin[0]) * invDir[0];
    float tx2 = (bboxMax[0] - origin[0]) * invDir[0];
    float tmin = std::min(tx1, tx2);
    float tmax = std::max(tx1, tx2);

    float ty1 = (bboxMin[1] - origin[1]) * invDir[1];
    float ty2 = (bboxMax[1] - origin[1]) * invDir[1];
    tmin = std::max(tmin, std::min(ty1, ty2));
    tmax = std::min(tmax, std::max(ty1, ty2));

    float tz1 = (bboxMin[2] - origin[2]) * invDir[2];
    float tz2 = (bboxMax[2] - origin[2]) * invDir[2];
    tmin = std::max(tmin, std::min(tz1, tz2));
    tmax = std::min(tmax, std::max(tz1, tz2));

    if (tmax < 0.0f) return false;      // box entirely behind ray
    if (tmin > tmax) return false;      // no overlap
    if (tmin > tMax) return false;      // past the current closest hit
    tEntry = std::max(tmin, 0.0f);
    return true;
}

inline float sqDistPointAABB(const float p[3], const float bmin[3], const float bmax[3]) {
    float sqDist = 0.0f;
    for (int i = 0; i < 3; ++i) {
        float v = p[i];
        if (v < bmin[i]) {
            float d = bmin[i] - v;
            sqDist += d * d;
        } else if (v > bmax[i]) {
            float d = v - bmax[i];
            sqDist += d * d;
        }
    }
    return sqDist;
}

static void closestPointOnTriangle(
    const float* p, const float* a, const float* b, const float* c,
    float& outU, float& outV, float& outW, float* outPt) {

    float ab[3] = {b[0]-a[0], b[1]-a[1], b[2]-a[2]};
    float ac[3] = {c[0]-a[0], c[1]-a[1], c[2]-a[2]};
    float ap[3] = {p[0]-a[0], p[1]-a[1], p[2]-a[2]};

    float d1 = ab[0]*ap[0]+ab[1]*ap[1]+ab[2]*ap[2];
    float d2 = ac[0]*ap[0]+ac[1]*ap[1]+ac[2]*ap[2];
    if (d1 <= 0.0f && d2 <= 0.0f) {
        outU = 1; outV = 0; outW = 0;
        outPt[0]=a[0]; outPt[1]=a[1]; outPt[2]=a[2]; return;
    }

    float bp[3] = {p[0]-b[0], p[1]-b[1], p[2]-b[2]};
    float d3 = ab[0]*bp[0]+ab[1]*bp[1]+ab[2]*bp[2];
    float d4 = ac[0]*bp[0]+ac[1]*bp[1]+ac[2]*bp[2];
    if (d3 >= 0.0f && d4 <= d3) {
        outU = 0; outV = 1; outW = 0;
        outPt[0]=b[0]; outPt[1]=b[1]; outPt[2]=b[2]; return;
    }

    float vc = d1*d4 - d3*d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        float denomEdge = d1 - d3;
        float v2 = (denomEdge > 1e-20f) ? (d1 / denomEdge) : 0.0f;
        outU = 1-v2; outV = v2; outW = 0;
        outPt[0]=a[0]+v2*ab[0]; outPt[1]=a[1]+v2*ab[1]; outPt[2]=a[2]+v2*ab[2]; return;
    }

    float cp[3] = {p[0]-c[0], p[1]-c[1], p[2]-c[2]};
    float d5 = ab[0]*cp[0]+ab[1]*cp[1]+ab[2]*cp[2];
    float d6 = ac[0]*cp[0]+ac[1]*cp[1]+ac[2]*cp[2];
    if (d6 >= 0.0f && d5 <= d6) {
        outU = 0; outV = 0; outW = 1;
        outPt[0]=c[0]; outPt[1]=c[1]; outPt[2]=c[2]; return;
    }

    float vb = d5*d2 - d1*d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        float denomEdge = d2 - d6;
        float w2 = (denomEdge > 1e-20f) ? (d2 / denomEdge) : 0.0f;
        outU = 1-w2; outV = 0; outW = w2;
        outPt[0]=a[0]+w2*ac[0]; outPt[1]=a[1]+w2*ac[1]; outPt[2]=a[2]+w2*ac[2]; return;
    }

    float va = d3*d6 - d5*d4;
    if (va <= 0.0f && (d4-d3) >= 0.0f && (d5-d6) >= 0.0f) {
        float denomEdge = (d4-d3)+(d5-d6);
        float w2 = (denomEdge > 1e-20f) ? ((d4-d3) / denomEdge) : 0.0f;
        outU = 0; outV = 1-w2; outW = w2;
        outPt[0]=b[0]+w2*(c[0]-b[0]); outPt[1]=b[1]+w2*(c[1]-b[1]); outPt[2]=b[2]+w2*(c[2]-b[2]); return;
    }

    float sum = va + vb + vc;
    if (!std::isfinite(sum) || std::fabs(sum) < 1e-20f) {
        outU = 1; outV = 0; outW = 0;
        outPt[0]=a[0]; outPt[1]=a[1]; outPt[2]=a[2]; return;
    }
    float denom = 1.0f / sum;
    float v2 = vb * denom;
    float w2 = vc * denom;
    outU = 1-v2-w2; outV = v2; outW = w2;
    outPt[0]=a[0]+ab[0]*v2+ac[0]*w2;
    outPt[1]=a[1]+ab[1]*v2+ac[1]*w2;
    outPt[2]=a[2]+ab[2]*v2+ac[2]*w2;
}

// Per-triangle scratch used during construction.
struct TriScratch {
    float bmin[3];
    float bmax[3];
    float centroid[3];
};

} // namespace

// --- Construction ------------------------------------------------------------

MeshBVH MeshBVH::build(const MeshData& mesh, int leafSize) {
    MeshBVH bvh;
    if (mesh.indices.size() < 3 || mesh.positions.empty()) return bvh;
    if (leafSize < 1) leafSize = 1;

    const size_t rawTriCount = mesh.triangleCount();
    const size_t vCount = mesh.vertexCount();
    std::vector<TriScratch> scratch(rawTriCount);
    bvh.triIndices_.reserve(rawTriCount);
    for (size_t i = 0; i < rawTriCount; ++i) {
        const uint32_t i0 = mesh.indices[i * 3 + 0];
        const uint32_t i1 = mesh.indices[i * 3 + 1];
        const uint32_t i2 = mesh.indices[i * 3 + 2];
        if (i0 >= vCount || i1 >= vCount || i2 >= vCount) continue;
        const float* p0 = &mesh.positions[i0 * 3];
        const float* p1 = &mesh.positions[i1 * 3];
        const float* p2 = &mesh.positions[i2 * 3];
        if (!std::isfinite(p0[0]) || !std::isfinite(p0[1]) || !std::isfinite(p0[2]) ||
            !std::isfinite(p1[0]) || !std::isfinite(p1[1]) || !std::isfinite(p1[2]) ||
            !std::isfinite(p2[0]) || !std::isfinite(p2[1]) || !std::isfinite(p2[2])) {
            continue;
        }
        triBounds(mesh, (uint32_t)i,
                  scratch[i].bmin, scratch[i].bmax, scratch[i].centroid);
        if (!std::isfinite(scratch[i].centroid[0]) ||
            !std::isfinite(scratch[i].centroid[1]) ||
            !std::isfinite(scratch[i].centroid[2])) {
            continue;
        }
        bvh.triIndices_.push_back((uint32_t)i);
    }
    const size_t triCount = bvh.triIndices_.size();
    if (triCount == 0) return bvh;

    // Reserve a generous upper bound for nodes: worst case ~2N for leafSize=1.
    bvh.nodes_.reserve(triCount * 2 + 1);
    bvh.nodes_.push_back({});  // root

    // Iterative build via an explicit work stack so we don't blow the native
    // stack on huge meshes. Each entry is (nodeIndex, firstTri, triCount).
    struct Work { uint32_t node; uint32_t first; uint32_t count; };
    std::vector<Work> stack;
    stack.reserve(64);
    stack.push_back({0, 0, (uint32_t)triCount});

    const float kInf = std::numeric_limits<float>::infinity();

    while (!stack.empty()) {
        Work w = stack.back();
        stack.pop_back();

        // Compute node bbox + centroid bbox for the assigned triangle range.
        float nodeMin[3] = { kInf, kInf, kInf };
        float nodeMax[3] = { -kInf, -kInf, -kInf };
        float centMin[3] = { kInf, kInf, kInf };
        float centMax[3] = { -kInf, -kInf, -kInf };
        for (uint32_t i = 0; i < w.count; ++i) {
            const TriScratch& t = scratch[bvh.triIndices_[w.first + i]];
            expandBBox(nodeMin, nodeMax, t.bmin, t.bmax);
            expandPoint(centMin, centMax, t.centroid);
        }

        {
            Node& node = bvh.nodes_[w.node];
            for (int a = 0; a < 3; ++a) {
                node.bboxMin[a] = nodeMin[a];
                node.bboxMax[a] = nodeMax[a];
            }
        }

        // Leaf cutoff: few enough tris or degenerate centroid bounds
        // (everything sits on top of itself — further splits can't make
        // progress and would infinite-loop).
        bool degenerate =
            (centMax[0] - centMin[0] < 1e-12f) &&
            (centMax[1] - centMin[1] < 1e-12f) &&
            (centMax[2] - centMin[2] < 1e-12f);
        if (w.count <= (uint32_t)leafSize || degenerate) {
            Node& node = bvh.nodes_[w.node];
            node.leftFirst = w.first;
            node.triCount  = w.count;
            continue;
        }

        // Split axis = longest centroid extent
        int axis = 0;
        float ext0 = centMax[0] - centMin[0];
        float ext1 = centMax[1] - centMin[1];
        float ext2 = centMax[2] - centMin[2];
        if (ext1 > ext0) { axis = 1; ext0 = ext1; }
        if (ext2 > ext0) { axis = 2; }

        // Median split on centroid along `axis`. Partition triIndices_[first..first+count)
        // in place using nth_element so the left half has the smallest
        // centroid coordinates.
        auto begin = bvh.triIndices_.begin() + w.first;
        auto mid   = begin + w.count / 2;
        auto end   = begin + w.count;
        std::nth_element(begin, mid, end,
            [&](uint32_t a, uint32_t b) {
                return scratch[a].centroid[axis] < scratch[b].centroid[axis];
            });

        uint32_t leftCount  = w.count / 2;
        uint32_t rightCount = w.count - leftCount;
        // Safety: if nth_element produced an empty side (shouldn't happen for
        // count >= 2) fall back to a leaf.
        if (leftCount == 0 || rightCount == 0) {
            Node& node = bvh.nodes_[w.node];
            node.leftFirst = w.first;
            node.triCount  = w.count;
            continue;
        }

        uint32_t leftChild = (uint32_t)bvh.nodes_.size();
        bvh.nodes_.push_back({});
        bvh.nodes_.push_back({});
        // Index, not reference: nodes_ was reserved to the worst-case size at
        // the top of build(), so push_back here cannot reallocate, but writing
        // through the index documents the intent and stays safe if that ever
        // changes.
        bvh.nodes_[w.node].leftFirst = leftChild;
        bvh.nodes_[w.node].triCount  = 0;

        stack.push_back({ leftChild + 1, w.first + leftCount, rightCount });
        stack.push_back({ leftChild,     w.first,             leftCount  });
    }

    return bvh;
}

// --- Queries -----------------------------------------------------------------

bromath::AABB3 MeshBVH::bounds() const {
    bromath::AABB3 b;
    if (nodes_.empty()) return b;
    b.min = { nodes_[0].bboxMin[0], nodes_[0].bboxMin[1], nodes_[0].bboxMin[2] };
    b.max = { nodes_[0].bboxMax[0], nodes_[0].bboxMax[1], nodes_[0].bboxMax[2] };
    return b;
}

RayHit MeshBVH::raycast(const MeshData& mesh,
                        const float* origin, const float* direction,
                        float maxDistance) const
{
    RayHit result;
    if (nodes_.empty() || !origin || !direction) return result;
    if (mesh.empty() || mesh.indices.size() < 3) return result;
    if (!std::isfinite(origin[0]) || !std::isfinite(origin[1]) || !std::isfinite(origin[2]) ||
        !std::isfinite(direction[0]) || !std::isfinite(direction[1]) || !std::isfinite(direction[2])) {
        return result;
    }
    const size_t vCount = mesh.vertexCount();
    const size_t meshTriCount = mesh.triangleCount();

    float invDir[3];
    for (int a = 0; a < 3; ++a) {
        // Avoid 0 — replace with a very large finite value so slabTest's
        // min/max logic still works. (Strictly infinity would also work on
        // IEEE hardware, but this is the portable version.)
        invDir[a] = (std::fabs(direction[a]) > 1e-30f)
            ? 1.0f / direction[a]
            : std::copysign(1e30f, direction[a] >= 0.0f ? 1.0f : -1.0f);
    }

    float bestT = (maxDistance > 0.0f) ? maxDistance : std::numeric_limits<float>::max();
    float bestU = 0, bestV = 0;
    uint32_t bestTri = 0;
    bool found = false;

    // Iterative traversal with a small fixed stack. BVHs past depth ~64 are
    // pathological; we size for that.
    uint32_t stack[128];
    int sp = 0;
    stack[sp++] = 0;

    while (sp > 0) {
        uint32_t nodeIdx = stack[--sp];
        const Node& n = nodes_[nodeIdx];

        float tEntry;
        if (!slabTest(n.bboxMin, n.bboxMax, origin, invDir, bestT, tEntry))
            continue;

        if (n.triCount > 0) {
            // Leaf: test each triangle.
            for (uint32_t i = 0; i < n.triCount; ++i) {
                uint32_t tri = triIndices_[n.leftFirst + i];
                if (tri >= meshTriCount) continue;
                uint32_t i0 = mesh.indices[tri * 3 + 0];
                uint32_t i1 = mesh.indices[tri * 3 + 1];
                uint32_t i2 = mesh.indices[tri * 3 + 2];
                if (i0 >= vCount || i1 >= vCount || i2 >= vCount) continue;
                float t, u, v;
                if (rayTriangle(origin, direction,
                                &mesh.positions[i0 * 3],
                                &mesh.positions[i1 * 3],
                                &mesh.positions[i2 * 3],
                                t, u, v) && t < bestT) {
                    bestT = t;
                    bestU = u;
                    bestV = v;
                    bestTri = tri;
                    found = true;
                }
            }
        } else {
            // Internal: push both children. Push the farther one first so the
            // nearer one is traversed first — gives tighter bestT earlier and
            // prunes more aggressively.
            uint32_t leftIdx  = n.leftFirst;
            uint32_t rightIdx = n.leftFirst + 1;
            const Node& L = nodes_[leftIdx];
            const Node& R = nodes_[rightIdx];
            float tL, tR;
            bool hitL = slabTest(L.bboxMin, L.bboxMax, origin, invDir, bestT, tL);
            bool hitR = slabTest(R.bboxMin, R.bboxMax, origin, invDir, bestT, tR);
            if (hitL && hitR) {
                if (tL < tR) {
                    if (sp + 2 <= (int)(sizeof(stack) / sizeof(stack[0]))) {
                        stack[sp++] = rightIdx;
                        stack[sp++] = leftIdx;
                    }
                } else {
                    if (sp + 2 <= (int)(sizeof(stack) / sizeof(stack[0]))) {
                        stack[sp++] = leftIdx;
                        stack[sp++] = rightIdx;
                    }
                }
            } else if (hitL) {
                if (sp < (int)(sizeof(stack) / sizeof(stack[0])))
                    stack[sp++] = leftIdx;
            } else if (hitR) {
                if (sp < (int)(sizeof(stack) / sizeof(stack[0])))
                    stack[sp++] = rightIdx;
            }
        }
    }

    if (!found) return result;

    // Fill in hit result. Layout mirrors bromesh::raycast so callers can swap
    // between BVH and brute-force without changing downstream code.
    result.hit = true;
    result.distance = bestT;
    result.triangleIndex = bestTri;
    result.baryU = 1.0f - bestU - bestV;
    result.baryV = bestU;
    result.baryW = bestV;
    result.position[0] = origin[0] + direction[0] * bestT;
    result.position[1] = origin[1] + direction[1] * bestT;
    result.position[2] = origin[2] + direction[2] * bestT;

    uint32_t i0 = mesh.indices[bestTri * 3 + 0];
    uint32_t i1 = mesh.indices[bestTri * 3 + 1];
    uint32_t i2 = mesh.indices[bestTri * 3 + 2];
    if (mesh.hasNormals()) {
        for (int c = 0; c < 3; ++c) {
            result.normal[c] = result.baryU * mesh.normals[i0 * 3 + c] +
                               result.baryV * mesh.normals[i1 * 3 + c] +
                               result.baryW * mesh.normals[i2 * 3 + c];
        }
        float len = std::sqrt(result.normal[0] * result.normal[0] +
                              result.normal[1] * result.normal[1] +
                              result.normal[2] * result.normal[2]);
        if (len > 1e-8f) {
            result.normal[0] /= len;
            result.normal[1] /= len;
            result.normal[2] /= len;
        }
    } else {
        const float* p0 = &mesh.positions[i0 * 3];
        const float* p1 = &mesh.positions[i1 * 3];
        const float* p2 = &mesh.positions[i2 * 3];
        float e1[3] = { p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2] };
        float e2[3] = { p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2] };
        result.normal[0] = e1[1] * e2[2] - e1[2] * e2[1];
        result.normal[1] = e1[2] * e2[0] - e1[0] * e2[2];
        result.normal[2] = e1[0] * e2[1] - e1[1] * e2[0];
        float len = std::sqrt(result.normal[0] * result.normal[0] +
                              result.normal[1] * result.normal[1] +
                              result.normal[2] * result.normal[2]);
        if (len > 1e-8f) {
            result.normal[0] /= len;
            result.normal[1] /= len;
            result.normal[2] /= len;
        }
    }

    return result;
}

bool MeshBVH::raycastTest(const MeshData& mesh,
                          const float* origin, const float* direction,
                          float maxDistance) const
{
    if (nodes_.empty() || !origin || !direction) return false;
    if (mesh.empty() || mesh.indices.size() < 3) return false;
    if (!std::isfinite(origin[0]) || !std::isfinite(origin[1]) || !std::isfinite(origin[2]) ||
        !std::isfinite(direction[0]) || !std::isfinite(direction[1]) || !std::isfinite(direction[2])) {
        return false;
    }
    const size_t vCount = mesh.vertexCount();
    const size_t meshTriCount = mesh.triangleCount();

    float invDir[3];
    for (int a = 0; a < 3; ++a) {
        invDir[a] = (std::fabs(direction[a]) > 1e-30f)
            ? 1.0f / direction[a]
            : std::copysign(1e30f, direction[a] >= 0.0f ? 1.0f : -1.0f);
    }

    float maxT = (maxDistance > 0.0f) ? maxDistance : std::numeric_limits<float>::max();

    uint32_t stack[128];
    int sp = 0;
    stack[sp++] = 0;

    while (sp > 0) {
        uint32_t nodeIdx = stack[--sp];
        const Node& n = nodes_[nodeIdx];

        float tEntry;
        if (!slabTest(n.bboxMin, n.bboxMax, origin, invDir, maxT, tEntry))
            continue;

        if (n.triCount > 0) {
            for (uint32_t i = 0; i < n.triCount; ++i) {
                uint32_t tri = triIndices_[n.leftFirst + i];
                if (tri >= meshTriCount) continue;
                uint32_t i0 = mesh.indices[tri * 3 + 0];
                uint32_t i1 = mesh.indices[tri * 3 + 1];
                uint32_t i2 = mesh.indices[tri * 3 + 2];
                if (i0 >= vCount || i1 >= vCount || i2 >= vCount) continue;
                float t, u, v;
                if (rayTriangle(origin, direction,
                                &mesh.positions[i0 * 3],
                                &mesh.positions[i1 * 3],
                                &mesh.positions[i2 * 3],
                                t, u, v) && t < maxT) {
                    return true;
                }
            }
        } else {
            uint32_t leftIdx  = n.leftFirst;
            uint32_t rightIdx = n.leftFirst + 1;
            if (sp + 2 <= (int)(sizeof(stack) / sizeof(stack[0]))) {
                stack[sp++] = rightIdx;
                stack[sp++] = leftIdx;
            }
        }
    }

    return false;
}

RayHit MeshBVH::closestPoint(const MeshData& mesh, const float* point) const {
    RayHit result;
    if (nodes_.empty() || !point) return result;
    if (mesh.empty() || mesh.indices.size() < 3) return result;
    if (!std::isfinite(point[0]) || !std::isfinite(point[1]) || !std::isfinite(point[2])) return result;
    const size_t vCount = mesh.vertexCount();
    const size_t meshTriCount = mesh.triangleCount();

    float bestDistSq = std::numeric_limits<float>::max();
    bool found = false;

    uint32_t stack[128];
    int sp = 0;
    stack[sp++] = 0;

    while (sp > 0) {
        uint32_t nodeIdx = stack[--sp];
        const Node& n = nodes_[nodeIdx];

        // Prune if distance to this node's AABB is >= current best
        float boxDistSq = sqDistPointAABB(point, n.bboxMin, n.bboxMax);
        if (boxDistSq >= bestDistSq) {
            continue;
        }

        if (n.triCount > 0) {
            // Leaf node: test all triangles
            for (uint32_t i = 0; i < n.triCount; ++i) {
                uint32_t tri = triIndices_[n.leftFirst + i];
                if (tri >= meshTriCount) continue;
                uint32_t i0 = mesh.indices[tri * 3 + 0];
                uint32_t i1 = mesh.indices[tri * 3 + 1];
                uint32_t i2 = mesh.indices[tri * 3 + 2];
                if (i0 >= vCount || i1 >= vCount || i2 >= vCount) continue;

                float u, v, w, cp[3];
                closestPointOnTriangle(point,
                                       &mesh.positions[i0 * 3],
                                       &mesh.positions[i1 * 3],
                                       &mesh.positions[i2 * 3],
                                       u, v, w, cp);

                float dx = cp[0] - point[0];
                float dy = cp[1] - point[1];
                float dz = cp[2] - point[2];
                float distSq = dx * dx + dy * dy + dz * dz;

                if (distSq < bestDistSq) {
                    bestDistSq = distSq;
                    result.hit = true;
                    result.distance = std::sqrt(distSq);
                    result.position[0] = cp[0];
                    result.position[1] = cp[1];
                    result.position[2] = cp[2];
                    result.baryU = u;
                    result.baryV = v;
                    result.baryW = w;
                    result.triangleIndex = tri;
                    found = true;
                }
            }
        } else {
            // Internal node: compute distance to both children's AABBs
            uint32_t leftIdx  = n.leftFirst;
            uint32_t rightIdx = n.leftFirst + 1;
            const Node& L = nodes_[leftIdx];
            const Node& R = nodes_[rightIdx];

            float distSqL = sqDistPointAABB(point, L.bboxMin, L.bboxMax);
            float distSqR = sqDistPointAABB(point, R.bboxMin, R.bboxMax);

            bool canL = (distSqL < bestDistSq);
            bool canR = (distSqR < bestDistSq);

            // Push farther child first so closer child is popped and visited first
            if (canL && canR) {
                if (distSqL < distSqR) {
                    if (sp + 2 <= (int)(sizeof(stack) / sizeof(stack[0]))) {
                        stack[sp++] = rightIdx;
                        stack[sp++] = leftIdx;
                    }
                } else {
                    if (sp + 2 <= (int)(sizeof(stack) / sizeof(stack[0]))) {
                        stack[sp++] = leftIdx;
                        stack[sp++] = rightIdx;
                    }
                }
            } else if (canL) {
                if (sp < (int)(sizeof(stack) / sizeof(stack[0])))
                    stack[sp++] = leftIdx;
            } else if (canR) {
                if (sp < (int)(sizeof(stack) / sizeof(stack[0])))
                    stack[sp++] = rightIdx;
            }
        }
    }

    if (!found) return result;

    // Interpolate or compute normal
    uint32_t i0 = mesh.indices[result.triangleIndex * 3 + 0];
    uint32_t i1 = mesh.indices[result.triangleIndex * 3 + 1];
    uint32_t i2 = mesh.indices[result.triangleIndex * 3 + 2];

    if (mesh.hasNormals()) {
        for (int c = 0; c < 3; ++c) {
            result.normal[c] = result.baryU * mesh.normals[i0 * 3 + c] +
                               result.baryV * mesh.normals[i1 * 3 + c] +
                               result.baryW * mesh.normals[i2 * 3 + c];
        }
        float len = std::sqrt(result.normal[0] * result.normal[0] +
                              result.normal[1] * result.normal[1] +
                              result.normal[2] * result.normal[2]);
        if (len > 1e-8f) {
            result.normal[0] /= len;
            result.normal[1] /= len;
            result.normal[2] /= len;
        }
    } else {
        const float* p0 = &mesh.positions[i0 * 3];
        const float* p1 = &mesh.positions[i1 * 3];
        const float* p2 = &mesh.positions[i2 * 3];
        float e1[3] = { p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2] };
        float e2[3] = { p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2] };
        result.normal[0] = e1[1] * e2[2] - e1[2] * e2[1];
        result.normal[1] = e1[2] * e2[0] - e1[0] * e2[2];
        result.normal[2] = e1[0] * e2[1] - e1[1] * e2[0];
        float len = std::sqrt(result.normal[0] * result.normal[0] +
                              result.normal[1] * result.normal[1] +
                              result.normal[2] * result.normal[2]);
        if (len > 1e-8f) {
            result.normal[0] /= len;
            result.normal[1] /= len;
            result.normal[2] /= len;
        }
    }

    return result;
}

} // namespace bromesh
