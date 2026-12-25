#pragma once

// Triangles in a tree of boxes: how far a place is from them and on which side, and
// where a line meets them.

#include "exact3.h"

#include <array>
#include <functional>
#include <vector>

namespace bromesh::volume {

using Triangle = std::array<int, 3>;

class SurfaceTree {
public:
    /// Those without an area are left out.
    SurfaceTree(std::vector<V3> points, std::vector<Triangle> triangles);

    struct Near {
        V3 at;
        double d = INFINITY;  // below zero inside, when the surface is closed
        int triangle = -1;
    };
    Near nearest(V3 p) const;
    /// The place nearest to o where the line through it along `way` (of length 1)
    /// meets the surface, at most `reach` to either side.
    bool along(V3 o, V3 way, double reach, V3& hit) const;
    /// Every triangle whose box touches this one.
    void within(V3 low, V3 high, const std::function<void(int)>& f) const;

    const std::vector<V3>& points() const { return p_; }
    const std::vector<Triangle>& triangles() const { return t_; }

private:
    struct Node {
        V3 low, high;
        int first = 0, count = 0;  // of order_, in a leaf; else the children are `first` and `first` + 1
    };
    void build(int node, int first, int count);
    std::vector<V3> p_;
    std::vector<Triangle> t_;
    std::vector<int> order_;
    std::vector<Node> nodes_;
    std::vector<V3> face_, corner_;             // normals: of triangles, and about each point
    std::vector<std::array<V3, 3>> side_;       // about each triangle's edges ab, bc, ca
};

}  // namespace bromesh::volume
