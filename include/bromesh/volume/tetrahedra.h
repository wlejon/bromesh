#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace bromesh {

struct TetOptions {
    double size = 0;      ///< length of side wanted; 0: a twelfth of the longest side of the bounds
    double error = 0;     ///< how far the new surface may be from the given one; 0: 1/500 of that side
    double crease = 30;   ///< degrees: edges where the surface turns by more are kept as edges
    double weld = 0;      ///< corners nearer than this are one; 0: a millionth of that side
    size_t most = 500000; ///< points
};

struct TetMesh {
    std::vector<double> positions;      ///< xyz
    std::vector<uint32_t> tetrahedra;   ///< four each; (b - a) x (c - a) points to d
    std::vector<uint32_t> triangles;    ///< the surface, counterclockwise from outside
    std::vector<uint32_t> source;       ///< for each of those, the given triangle it lies on
    double volume = 0;
    double error = 0;                   ///< the farthest the two surfaces were found apart
    double smallestDihedral = 0, largestDihedral = 0;  ///< degrees, between faces of one tetrahedron
    size_t poor = 0;                    ///< tetrahedra with a dihedral angle under 10 degrees
};

/// Fills a closed surface with tetrahedra that meet face to face: Delaunay's, refined
/// until size, shape and surface are as asked, with slivers taken out afterwards.
/// Creases and corners of the surface stay; on what is flat or curved between them the
/// surface is triangulated anew, within `error`. Decided by exact tests throughout.
/// std::runtime_error, saying what and where, for a surface that is open, crosses
/// itself or meets itself along an edge, and when the result would not be sound.
TetMesh tetrahedralize(const double* positions, size_t vertices, const uint32_t* indices, size_t triangles, const TetOptions& options = {});

}  // namespace bromesh
