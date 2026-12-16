#include "bromesh/analysis/bbox.h"
#include <limits>
#include <unordered_map>
#include <cmath>
#include <cstdint>
#include <tuple>
#include <utility>

namespace bromesh {

bromath::AABB3 computeBBox(const MeshData& mesh) {
    if (mesh.positions.empty()) return {};
    return bromath::afromPoints(mesh.positions.data(),
                                static_cast<int>(mesh.vertexCount()), 3);
}

bool isManifold(const MeshData& mesh) {
    const size_t vCount = mesh.vertexCount();
    const size_t triCount = mesh.triangleCount();
    if (vCount == 0 || triCount == 0) return false;

    auto qi = [](float f) -> int64_t {
        const double scaled = std::round(static_cast<double>(f) * 10000.0);
        if (!std::isfinite(scaled)) return 0;
        constexpr double kMaxCoord = 1e15;
        if (scaled < -kMaxCoord) return -static_cast<int64_t>(kMaxCoord);
        if (scaled > kMaxCoord) return static_cast<int64_t>(kMaxCoord);
        return static_cast<int64_t>(scaled);
    };
    struct Vec3iHash {
        size_t operator()(const std::tuple<int64_t,int64_t,int64_t>& v) const {
            size_t h = std::hash<int64_t>{}(std::get<0>(v));
            h ^= std::hash<int64_t>{}(std::get<1>(v)) + 0x9e3779b9 + (h << 6) + (h >> 2);
            h ^= std::hash<int64_t>{}(std::get<2>(v)) + 0x9e3779b9 + (h << 6) + (h >> 2);
            return h;
        }
    };

    std::unordered_map<std::tuple<int64_t,int64_t,int64_t>, uint32_t, Vec3iHash> posMap;
    std::vector<uint32_t> canonicalId(vCount);
    uint32_t nextId = 0;

    for (size_t v = 0; v < vCount; ++v) {
        float px = mesh.positions[v*3];
        float py = mesh.positions[v*3+1];
        float pz = mesh.positions[v*3+2];
        if (!std::isfinite(px) || !std::isfinite(py) || !std::isfinite(pz)) return false;
        auto key = std::make_tuple(qi(px), qi(py), qi(pz));
        auto it = posMap.find(key);
        if (it == posMap.end()) {
            canonicalId[v] = nextId;
            posMap[key] = nextId++;
        } else {
            canonicalId[v] = it->second;
        }
    }

    // Build edge map with canonical IDs
    std::unordered_map<uint64_t, int> edgeCount;

    for (size_t t = 0; t < triCount; ++t) {
        uint32_t i0 = mesh.indices[t * 3 + 0];
        uint32_t i1 = mesh.indices[t * 3 + 1];
        uint32_t i2 = mesh.indices[t * 3 + 2];
        if (i0 >= vCount || i1 >= vCount || i2 >= vCount) return false;
        uint32_t v[3] = { canonicalId[i0], canonicalId[i1], canonicalId[i2] };
        for (int e = 0; e < 3; ++e) {
            uint32_t a = v[e];
            uint32_t b = v[(e + 1) % 3];
            if (a > b) std::swap(a, b);
            uint64_t key = (static_cast<uint64_t>(a) << 32) | static_cast<uint64_t>(b);
            edgeCount[key]++;
        }
    }

    for (auto& [key, count] : edgeCount) {
        if (count != 2) return false;
    }
    return true;
}

float computeVolume(const MeshData& mesh) {
    if (!isManifold(mesh)) return 0.0f;

    // Divergence theorem: sum signed tetrahedron volumes
    double sum = 0.0;
    size_t triCount = mesh.triangleCount();
    for (size_t t = 0; t < triCount; ++t) {
        uint32_t i0 = mesh.indices[t * 3 + 0];
        uint32_t i1 = mesh.indices[t * 3 + 1];
        uint32_t i2 = mesh.indices[t * 3 + 2];

        double ax = mesh.positions[i0 * 3], ay = mesh.positions[i0 * 3 + 1], az = mesh.positions[i0 * 3 + 2];
        double bx = mesh.positions[i1 * 3], by = mesh.positions[i1 * 3 + 1], bz = mesh.positions[i1 * 3 + 2];
        double cx = mesh.positions[i2 * 3], cy = mesh.positions[i2 * 3 + 1], cz = mesh.positions[i2 * 3 + 2];

        // Signed volume of tetrahedron with origin = (1/6) * dot(a, cross(b, c))
        double crossX = by * cz - bz * cy;
        double crossY = bz * cx - bx * cz;
        double crossZ = bx * cy - by * cx;
        sum += ax * crossX + ay * crossY + az * crossZ;
    }

    return static_cast<float>(std::fabs(sum) / 6.0);
}

} // namespace bromesh
