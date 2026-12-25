#pragma once

#include "surface_tree.h"

#include <cstdint>
#include <string>
#include <vector>

namespace bromesh::volume {

/// A line along which the surface turns, from corner to corner or round.
struct Chain {
    std::vector<V3> p;       // of a closed one the first again at the end
    std::vector<double> s;   // how far along each is
    int a = -1, b = -1;      // the corners at its ends (into Input::corners); -1 when closed
    V3 at(double along) const;
    /// How far the line is from the straight one between two places on it, and where that is.
    double bend(double from, double to, double& where) const;
};

/// A closed surface, scaled so that its longest side is 1 and about the origin, on the grid of exact3.h.
struct Input {
    V3 middle;
    double scale = 1;  // times this from the given to ours
    std::vector<V3> p;
    std::vector<int> given;           // which given point each is
    std::vector<Triangle> t;
    std::vector<uint32_t> source;     // which given triangle each comes from
    std::vector<int> corners;         // of p
    std::vector<Chain> chains;
    std::vector<uint8_t> onRidge;     // for each of p
    double volume = 0, area = 0;
    long euler = 0;                   // points - edges + triangles

    V3 back(V3 q) const { return q * (1 / scale) + middle; }
    std::string where(V3 q) const;    // "(x, y, z)", as given
};

/// Reads and checks; std::runtime_error with the reason when it is no closed surface.
/// Corners nearer than `weld` are one (0: a millionth of the longest side).
Input readSurface(const double* positions, size_t vertices, const uint32_t* indices, size_t triangles, double crease, double weld);

}  // namespace bromesh::volume
