#pragma once

#include "bromesh/mesh_data.h"
#include <bromath/vec.h>

#include <vector>

namespace bromesh {

struct SweepOptions {
    /// Connect last profile vertex to first to form a closed polygon.
    bool closeProfile = true;
    bool capStart = true;
    bool capEnd = true;
    /// Per-path-point scale of the profile (1.0 = original). Size 0 or 1 =
    /// constant. If size matches `path.size()`, applied per ring.
    std::vector<float> profileScale;
    /// Per-path-point twist angle in radians. Size 0 = no twist.
    std::vector<float> twist;
    /// If true, interior path vertices place the ring on the bisector plane
    /// of incoming/outgoing tangents, longer across the bend so that the
    /// segments keep their width: up to twice, which is a turn of 120
    /// degrees, and past that a sharper one narrows them. If false, the ring sits perpendicular to the average tangent.
    bool miterJoints = true;
};

/// Sweep a 2D profile (in the local XY plane) along a 3D `path` using
/// parallel-transport (rotation-minimizing) frames. Caps at the ends
/// triangulate the profile assuming it is convex; concave profiles will
/// produce a fan from the centroid which may overlap. Output is a
/// triangulated `MeshData` with smooth ring-averaged vertex normals.
MeshData sweep(const std::vector<bromath::Vec2>& profile,
               const std::vector<bromath::Vec3>& path,
               const SweepOptions& opts = {});

struct TubeOptions {
    /// Cross-section ring resolution (>= 3).
    int sides = 8;
    bool capStart = true;
    bool capEnd = true;
    bool miterJoints = true;
};

/// Sweep a unit circle of `sides` vertices along `path`, scaled per-ring
/// by `radii`. `radii.size()` must be 0 or 1 (constant) or `path.size()`.
/// Convenience wrapper over `sweep` for the circular-cross-section case
/// — branches, vines, stems.
MeshData tube(const std::vector<bromath::Vec3>& path,
              const std::vector<float>& radii,
              const TubeOptions& opts = {});

} // namespace bromesh
