#pragma once

#include "delaunay3.h"
#include "surface_tree.h"

namespace bromesh::volume {

/// Where a point may go.
enum class Kind : uint8_t { Inner, Face, Ridge, Corner };

struct Body {
    std::vector<V3> p;
    std::vector<Kind> kind;
    std::vector<Cell> cells;  // neighbours -1 at the surface
};

/// 1 for the regular tetrahedron, 0 for a flat one, below for one turned inside out.
double shape(V3 a, V3 b, V3 c, V3 d);

/// Takes out what Delaunay leaves of slivers, by exchanging edges and faces, moving
/// inner points, and dropping flat ones that lie on the surface, where what comes up in
/// their place is no farther than `error` from the surface that was `given`.
/// Every step makes the worst of the tetrahedra it touches better.
void improve(Body& body, const SurfaceTree& given, double error);

}  // namespace bromesh::volume
