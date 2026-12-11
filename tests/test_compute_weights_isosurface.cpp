#include "test_framework.h"

#include <cmath>

namespace {

float sdCapsule(float px, float py, float pz,
                float ax, float ay, float az,
                float bx, float by, float bz, float r) {
    float pax = px - ax, pay = py - ay, paz = pz - az;
    float bax = bx - ax, bay = by - ay, baz = bz - az;
    float ba2 = bax * bax + bay * bay + baz * baz;
    float h = (ba2 > 1e-12f) ? std::clamp((pax * bax + pay * bay + paz * baz) / ba2, 0.0f, 1.0f) : 0.0f;
    float dx = pax - bax * h, dy = pay - bay * h, dz = paz - baz * h;
    return std::sqrt(dx * dx + dy * dy + dz * dz) - r;
}

bromesh::MeshData makeFoldedTwoLimbMesh() {
    const int gx = 44, gy = 48, gz = 24;
    const float minX = -0.50f, maxX = 0.50f;
    const float minY = -0.10f, maxY = 1.35f;
    const float minZ = -0.28f, maxZ = 0.28f;
    const float sx = (maxX - minX) / (gx - 1);
    const float sy = (maxY - minY) / (gy - 1);
    const float sz = (maxZ - minZ) / (gz - 1);

    std::vector<float> field(static_cast<size_t>(gx) * gy * gz);
    for (int z = 0; z < gz; ++z) {
        float wz = minZ + z * sz;
        for (int y = 0; y < gy; ++y) {
            float wy = minY + y * sy;
            for (int x = 0; x < gx; ++x) {
                float wx = minX + x * sx;
                float dLeft  = sdCapsule(wx, wy, wz, -0.20f, 0.12f, 0.0f, -0.20f, 1.12f, 0.0f, 0.10f);
                float dRight = sdCapsule(wx, wy, wz,  0.20f, 0.12f, 0.0f,  0.20f, 1.12f, 0.0f, 0.10f);
                float dBridge = sdCapsule(wx, wy, wz, -0.20f, 1.12f, 0.0f,  0.20f, 1.12f, 0.0f, 0.11f);
                float d = std::min({dLeft, dRight, dBridge});
                field[static_cast<size_t>(z) * gx * gy + static_cast<size_t>(y) * gx + x] = d;
            }
        }
    }

    bromesh::MeshData m = bromesh::surfaceNets(field.data(), gx, gy, gz, 0.0f);
    for (size_t i = 0; i < m.vertexCount(); ++i) {
        m.positions[i * 3 + 0] = minX + m.positions[i * 3 + 0] * sx;
        m.positions[i * 3 + 1] = minY + m.positions[i * 3 + 1] * sy;
        m.positions[i * 3 + 2] = minZ + m.positions[i * 3 + 2] * sz;
    }
    bromesh::computeNormals(m);
    return m;
}

} // namespace

TEST(compute_skin_weights_geodesic_bone_heat) {
    bromesh::MeshData mesh = makeFoldedTwoLimbMesh();
    ASSERT(mesh.vertexCount() > 300, "folded two-limb mesh has >300 vertices");

    // Build custom Skeleton with ONLY localT (inverseBind left at default identity)
    // to verify ensureInverseBindMatrices + direct computeSkinWeights.
    bromesh::Skeleton skel;
    auto addBone = [&](const char* name, int parent, float tx, float ty, float tz) {
        bromesh::Bone b;
        b.name = name;
        b.parent = parent;
        b.localT[0] = tx; b.localT[1] = ty; b.localT[2] = tz;
        skel.bones.push_back(b);
    };
    addBone("bridge",    -1,  0.00f,  1.12f, 0.0f); // 0
    addBone("left_hip",   0, -0.20f,  0.00f, 0.0f); // 1 -> world (-0.20, 1.12, 0)
    addBone("left_tip",   1,  0.00f, -0.95f, 0.0f); // 2 -> world (-0.20, 0.17, 0)
    addBone("right_hip",  0,  0.20f,  0.00f, 0.0f); // 3 -> world ( 0.20, 1.12, 0)
    addBone("right_tip",  3,  0.00f, -0.95f, 0.0f); // 4 -> world ( 0.20, 0.17, 0)

    bromesh::WeightingOptions wopts;
    wopts.method = bromesh::WeightingMethod::BoneHeat;
    wopts.smoothIterations = 2;

    bromesh::SkinWeightResult res = bromesh::computeSkinWeights(mesh, skel, wopts);
    ASSERT(res.methodUsed == bromesh::WeightingMethod::BoneHeat, "methodUsed == BoneHeat");

    bromesh::SkinValidation sv = bromesh::validateSkin(mesh, res.skin);
    ASSERT(sv.clean(), "skin validation clean");
    ASSERT(sv.orphanCount == 0u, "zero orphan vertices");
    ASSERT(sv.badSumCount == 0u, "zero bad-sum vertices");
    ASSERT(sv.nanCount == 0u, "zero NaN weights");

    // Check geodesic separation: lower-left limb vertices (x < -0.08, y < 0.45)
    // must be strongly bound to left bones (1, 2) with negligible bleed (< 0.03)
    // from right bones (3, 4), even across the narrow air gap.
    int checked = 0;
    float maxRightBleed = 0.0f;
    float minLeftWeight = 1.0f;
    for (size_t v = 0; v < mesh.vertexCount(); ++v) {
        float x = mesh.positions[v * 3 + 0];
        float y = mesh.positions[v * 3 + 1];
        if (x < -0.08f && y < 0.45f) {
            float wLeft = 0.0f, wRight = 0.0f;
            for (int k = 0; k < 4; ++k) {
                uint32_t b = res.skin.boneIndices[v * 4 + k];
                float w = res.skin.boneWeights[v * 4 + k];
                if (b == 1 || b == 2) wLeft += w;
                if (b == 3 || b == 4) wRight += w;
            }
            maxRightBleed = std::max(maxRightBleed, wRight);
            minLeftWeight = std::min(minLeftWeight, wLeft);
            ++checked;
        }
    }
    ASSERT(checked > 30, "checked >30 lower-left vertices");
    ASSERT(maxRightBleed < 0.03f, "cross-gap boneHeat bleed < 0.03");
    ASSERT(minLeftWeight > 0.90f, "left limb weight > 0.90");

    // Verify ensureInverseBindMatrices makes bind-pose skinning matrices identity.
    bromesh::ensureInverseBindMatrices(skel);
    std::vector<float> skinMats;
    bromesh::computeSkinningMatrices(skel, bromesh::bindPose(skel), skinMats);
    ASSERT(skinMats.size() == skel.bones.size() * 16, "skinMats size matches boneCount*16");
    float maxErr = 0.0f;
    for (size_t b = 0; b < skel.bones.size(); ++b) {
        for (int k = 0; k < 16; ++k) {
            float want = (k % 5 == 0) ? 1.0f : 0.0f;
            maxErr = std::max(maxErr, std::fabs(skinMats[b * 16 + k] - want));
        }
    }
    ASSERT(maxErr < 1e-5f, "bind-pose skinning matrices are identity");
}

TEST(surface_nets_anisotropic_world_bounds_ellipsoid) {
    const int gx = 40, gy = 32, gz = 32;
    const float minX = -2.0f, maxX = 2.0f;
    const float minY =  0.0f, maxY = 2.0f;
    const float minZ = -1.2f, maxZ = 1.2f;
    const float sx = (maxX - minX) / (gx - 1);
    const float sy = (maxY - minY) / (gy - 1);
    const float sz = (maxZ - minZ) / (gz - 1);

    std::vector<float> field(static_cast<size_t>(gx) * gy * gz);
    for (int z = 0; z < gz; ++z) {
        float wz = minZ + z * sz;
        for (int y = 0; y < gy; ++y) {
            float wy = minY + y * sy;
            for (int x = 0; x < gx; ++x) {
                float wx = minX + x * sx;
                float ex = wx / 1.5f;
                float ey = (wy - 1.0f) / 0.6f;
                float ez = wz / 0.8f;
                field[static_cast<size_t>(z) * gx * gy + static_cast<size_t>(y) * gx + x] =
                    ex * ex + ey * ey + ez * ez - 1.0f;
            }
        }
    }

    bromesh::MeshData m = bromesh::surfaceNets(field.data(), gx, gy, gz, 0.0f);
    ASSERT(m.vertexCount() > 500, "ellipsoid mesh has >500 vertices");
    for (size_t i = 0; i < m.vertexCount(); ++i) {
        m.positions[i * 3 + 0] = minX + m.positions[i * 3 + 0] * sx;
        m.positions[i * 3 + 1] = minY + m.positions[i * 3 + 1] * sy;
        m.positions[i * 3 + 2] = minZ + m.positions[i * 3 + 2] * sz;
    }
    bromesh::computeNormals(m);

    auto bb = bromesh::computeBBox(m);
    ASSERT(std::fabs(bb.min.x - (-1.5f)) < sx * 1.5f, "ellipsoid minX matches -1.5");
    ASSERT(std::fabs(bb.max.x - ( 1.5f)) < sx * 1.5f, "ellipsoid maxX matches +1.5");
    ASSERT(std::fabs(bb.min.y - ( 0.4f)) < sy * 1.5f, "ellipsoid minY matches 0.4");
    ASSERT(std::fabs(bb.max.y - ( 1.6f)) < sy * 1.5f, "ellipsoid maxY matches 1.6");
    ASSERT(std::fabs(bb.min.z - (-0.8f)) < sz * 1.5f, "ellipsoid minZ matches -0.8");
    ASSERT(std::fabs(bb.max.z - ( 0.8f)) < sz * 1.5f, "ellipsoid maxZ matches +0.8");

    double dotSum = 0.0;
    for (size_t i = 0; i < m.vertexCount(); ++i) {
        float wx = m.positions[i * 3 + 0];
        float wy = m.positions[i * 3 + 1];
        float wz = m.positions[i * 3 + 2];
        float gxA = wx / (1.5f * 1.5f);
        float gyA = (wy - 1.0f) / (0.6f * 0.6f);
        float gzA = wz / (0.8f * 0.8f);
        float gl = std::sqrt(gxA * gxA + gyA * gyA + gzA * gzA);
        if (gl > 1e-6f) {
            gxA /= gl; gyA /= gl; gzA /= gl;
            float d = gxA * m.normals[i * 3 + 0] + gyA * m.normals[i * 3 + 1] + gzA * m.normals[i * 3 + 2];
            dotSum += d;
        }
    }
    double avgDot = dotSum / static_cast<double>(m.vertexCount());
    ASSERT(avgDot > 0.97, "outward ellipsoid normals match analytical gradient (>0.97)");
}
