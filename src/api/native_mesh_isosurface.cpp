#include "host_mesh_internal.h"
#include <algorithm>
#include <cmath>

namespace bromesh::api {

namespace {

bool fieldDims(std::span<const Value> a, size_t first, std::string_view fn, size_t samples,
               int& gx, int& gy, int& gz) {
    gx = gy = gz = 0;
    const std::string f(fn);
    if (!countArg(a, first, f + ": dimX", 1, kMaxInt32, gx) ||
        !countArg(a, first + 1, f + ": dimY", 1, kMaxInt32, gy) ||
        !countArg(a, first + 2, f + ": dimZ", 1, kMaxInt32, gz)) {
        return false;
    }
    if (gx <= 0 || gy <= 0 || gz <= 0 ||
        static_cast<double>(samples) < static_cast<double>(gx) * gy * gz) {
        ev::throwTypeError(f + ": invalid dimensions");
        return false;
    }
    return true;
}

// Optional 6th argument for isosurface extractors:
//   - positive number `cellSize`: uniform scaling of grid coordinates
//   - object `{ min: [x0,y0,z0], max: [x1,y1,z1] }` (or `{ minX..maxZ }`):
//     linearly maps grid [0..gx-1] x [0..gy-1] x [0..gz-1] into [min, max]
//     and rescales normals by inverse axis scale (renormalized).
// Returns false if a JS error was thrown.
bool applyGridBoundsTransform(bromesh::MeshData& mesh, int gx, int gy, int gz,
                              std::span<const Value> a, size_t idx, const char* fn) {
    if (a.size() <= idx || ev::isUndefined(a[idx]) || ev::isNull(a[idx])) {
        return true;
    }

    float ox = 0.0f, oy = 0.0f, oz = 0.0f;
    float sx = 1.0f, sy = 1.0f, sz = 1.0f;

    if (ev::isNumber(a[idx])) {
        double s = ev::toDouble(a[idx]);
        if (!std::isfinite(s) || s <= 0.0) {
            ev::throwRangeError(std::string(fn) + ": cellSize must be a positive finite number");
            return false;
        }
        sx = sy = sz = static_cast<float>(s);
    } else if (ev::isObject(a[idx])) {
        Rooted b(a[idx]);
        std::vector<float> mn = toFloatVector(ev::getProperty(b, "min"));
        std::vector<float> mx = toFloatVector(ev::getProperty(b, "max"));
        float minX = 0, minY = 0, minZ = 0, maxX = 0, maxY = 0, maxZ = 0;
        bool ok = false;
        if (mn.size() >= 3 && mx.size() >= 3) {
            minX = mn[0]; minY = mn[1]; minZ = mn[2];
            maxX = mx[0]; maxY = mx[1]; maxZ = mx[2];
            ok = true;
        } else {
            Value vMinX = ev::getProperty(b, "minX");
            Value vMinY = ev::getProperty(b, "minY");
            Value vMinZ = ev::getProperty(b, "minZ");
            Value vMaxX = ev::getProperty(b, "maxX");
            Value vMaxY = ev::getProperty(b, "maxY");
            Value vMaxZ = ev::getProperty(b, "maxZ");
            if (ev::isNumber(vMinX) && ev::isNumber(vMinY) && ev::isNumber(vMinZ) &&
                ev::isNumber(vMaxX) && ev::isNumber(vMaxY) && ev::isNumber(vMaxZ)) {
                minX = static_cast<float>(ev::toDouble(vMinX));
                minY = static_cast<float>(ev::toDouble(vMinY));
                minZ = static_cast<float>(ev::toDouble(vMinZ));
                maxX = static_cast<float>(ev::toDouble(vMaxX));
                maxY = static_cast<float>(ev::toDouble(vMaxY));
                maxZ = static_cast<float>(ev::toDouble(vMaxZ));
                ok = true;
            }
        }
        if (!ok) {
            ev::throwTypeError(std::string(fn) + ": bounds must be a positive cellSize or { min, max }");
            return false;
        }
        const float dx = maxX - minX;
        const float dy = maxY - minY;
        const float dz = maxZ - minZ;
        if (!std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(dz) ||
            dx <= 0.0f || dy <= 0.0f || dz <= 0.0f) {
            ev::throwRangeError(std::string(fn) + ": bounds max must be strictly greater than min");
            return false;
        }
        ox = minX; oy = minY; oz = minZ;
        sx = dx / static_cast<float>(std::max(1, gx - 1));
        sy = dy / static_cast<float>(std::max(1, gy - 1));
        sz = dz / static_cast<float>(std::max(1, gz - 1));
    } else {
        ev::throwTypeError(std::string(fn) + ": bounds must be a positive cellSize or { min, max }");
        return false;
    }

    const size_t nVerts = mesh.vertexCount();
    for (size_t i = 0; i < nVerts; ++i) {
        mesh.positions[i * 3 + 0] = ox + mesh.positions[i * 3 + 0] * sx;
        mesh.positions[i * 3 + 1] = oy + mesh.positions[i * 3 + 1] * sy;
        mesh.positions[i * 3 + 2] = oz + mesh.positions[i * 3 + 2] * sz;
    }
    if (mesh.normals.size() == nVerts * 3) {
        const float isx = 1.0f / sx;
        const float isy = 1.0f / sy;
        const float isz = 1.0f / sz;
        for (size_t i = 0; i < nVerts; ++i) {
            float nx = mesh.normals[i * 3 + 0] * isx;
            float ny = mesh.normals[i * 3 + 1] * isy;
            float nz = mesh.normals[i * 3 + 2] * isz;
            float len = std::sqrt(nx * nx + ny * ny + nz * nz);
            if (len > 1e-8f) {
                float inv = 1.0f / len;
                mesh.normals[i * 3 + 0] = nx * inv;
                mesh.normals[i * 3 + 1] = ny * inv;
                mesh.normals[i * 3 + 2] = nz * inv;
            }
        }
    }
    return true;
}

} // namespace

void initMeshIsosurface(HostClass& cls) {
    auto bindStatic = [&](const char* name, uint32_t arity, ev::NativeFn fn) {
        cls.setStatic(name, hostFunction(std::move(fn), arity, name));
    };

    bindStatic("reconstruct", 2, [](Value, std::span<const Value> a) -> Value {
        HostMesh* cloud = a.empty() ? nullptr : unwrapMesh(a[0]);
        if (!cloud) return ev::throwTypeError("Mesh.reconstruct: a Mesh point cloud (positions + normals) required");
        bromesh::ReconstructParams params;
        if (a.size() > 1 && ev::isObject(a[1])) {
            if (!countField(a[1], "gridResolution", "Mesh.reconstruct: opts.gridResolution", 1, kMaxVolumeAxis,
                            params.gridResolution)) {
                return ev::undefined();
            }
            Value sr = ev::getProperty(a[1], "supportRadius");
            params.supportRadius = finiteFloat(sr, params.supportRadius);
            Value il = ev::getProperty(a[1], "isoLevel");
            params.isoLevel = finiteFloat(il, params.isoLevel);
        }
        return wrapMesh(bromesh::reconstructFromPointCloud(cloud->mesh, params));
    });

    bindStatic("marchingCubes", 6, [](Value, std::span<const Value> a) -> Value {
        if (a.empty()) return ev::throwTypeError("Mesh.marchingCubes: field required");
        std::vector<float> field = toFloatVector(a[0]);
        ArgReader r(a);
        int gx, gy, gz;
        if (!fieldDims(a, 1, "Mesh.marchingCubes", field.size(), gx, gy, gz)) return ev::undefined();
        float iso = static_cast<float>(r.getDouble(4, 0.0));
        bromesh::MeshData mesh = bromesh::marchingCubes(field.data(), gx, gy, gz, iso);
        if (!applyGridBoundsTransform(mesh, gx, gy, gz, a, 5, "Mesh.marchingCubes")) return ev::undefined();
        return wrapMesh(std::move(mesh));
    });

    bindStatic("surfaceNets", 6, [](Value, std::span<const Value> a) -> Value {
        if (a.empty()) return ev::throwTypeError("Mesh.surfaceNets: field required");
        std::vector<float> field = toFloatVector(a[0]);
        ArgReader r(a);
        int gx, gy, gz;
        if (!fieldDims(a, 1, "Mesh.surfaceNets", field.size(), gx, gy, gz)) return ev::undefined();
        float iso = static_cast<float>(r.getDouble(4, 0.0));
        bromesh::MeshData mesh = bromesh::surfaceNets(field.data(), gx, gy, gz, iso);
        if (!applyGridBoundsTransform(mesh, gx, gy, gz, a, 5, "Mesh.surfaceNets")) return ev::undefined();
        return wrapMesh(std::move(mesh));
    });

    bindStatic("dualContouring", 6, [](Value, std::span<const Value> a) -> Value {
        if (a.empty()) return ev::throwTypeError("Mesh.dualContouring: field required");
        std::vector<float> field = toFloatVector(a[0]);
        ArgReader r(a);
        int gx, gy, gz;
        if (!fieldDims(a, 1, "Mesh.dualContouring", field.size(), gx, gy, gz)) return ev::undefined();
        float iso = static_cast<float>(r.getDouble(4, 0.0));
        bromesh::MeshData mesh = bromesh::dualContour(field.data(), gx, gy, gz, iso);
        if (!applyGridBoundsTransform(mesh, gx, gy, gz, a, 5, "Mesh.dualContouring")) return ev::undefined();
        return wrapMesh(std::move(mesh));
    });
    bindStatic("dualContour", 6, [](Value, std::span<const Value> a) -> Value {
        return callMethod(g_meshClass.constructor(), "dualContouring", a);
    });

    bindStatic("transvoxel", 6, [](Value, std::span<const Value> a) -> Value {
        if (a.empty()) return ev::throwTypeError("Mesh.transvoxel: field required");
        std::vector<float> field = toFloatVector(a[0]);
        ArgReader r(a);
        int gSize = 16;
        if (!countArg(a, 1, "Mesh.transvoxel: gridSize", 0, kMaxInt32, gSize)) return ev::undefined();
        if (gSize < 2 || static_cast<double>(field.size()) < static_cast<double>(gSize) * gSize * gSize) {
            return ev::throwTypeError("Mesh.transvoxel: values must hold gridSize^3 samples");
        }
        int maxLod = 0;
        while (maxLod < bromesh::kTransvoxelMaxLod && (2LL << maxLod) <= gSize - 1) ++maxLod;
        int lod = 0;
        if (!countArg(a, 2, "Mesh.transvoxel: lod", 0, maxLod, lod)) {
            return ev::undefined();
        }
        int nlods[6] = {-1, -1, -1, -1, -1, -1};
        if (a.size() > 3 && ev::isObject(a[3])) {
            for (uint32_t i = 0; i < 6; ++i) {
                Value e = ev::getElement(a[3], i);
                if (!ev::isNumber(e)) continue;
                int64_t n = 0;
                if (!intValue(e, "Mesh.transvoxel: neighborLods[" + std::to_string(i) + "]", -1,
                              bromesh::kTransvoxelMaxLod, n)) {
                    return ev::undefined();
                }
                nlods[i] = static_cast<int>(n);
            }
        }
        float iso = static_cast<float>(r.getDouble(4, 0.0));
        float cell = static_cast<float>(r.getDouble(5, 1.0));
        return wrapMesh(bromesh::transvoxel(field.data(), gSize, lod, nlods, iso, cell));
    });

    bindStatic("greedyMesh", 5, [](Value, std::span<const Value> a) -> Value {
        if (a.empty()) return ev::throwTypeError("Mesh.greedyMesh: voxels required");
        std::vector<uint8_t> voxels = toUint8Vector(a[0]);
        ArgReader r(a);
        int sx = 16, sy = 16, sz = 16;
        if (!countArg(a, 1, "Mesh.greedyMesh: sizeX", 1, kMaxInt32, sx) ||
            !countArg(a, 2, "Mesh.greedyMesh: sizeY", 1, kMaxInt32, sy) ||
            !countArg(a, 3, "Mesh.greedyMesh: sizeZ", 1, kMaxInt32, sz)) {
            return ev::undefined();
        }
        double scale = r.getDouble(4, 1.0);
        if (static_cast<double>(voxels.size()) < static_cast<double>(sx) * sy * sz) {
            return ev::throwTypeError("Mesh.greedyMesh: invalid dimensions");
        }
        return wrapMesh(bromesh::greedyMesh(voxels.data(), sx, sy, sz, static_cast<float>(scale)));
    });
}

} // namespace bromesh::api
