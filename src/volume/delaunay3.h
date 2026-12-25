#pragma once

// Delaunay's tetrahedra of points in space, one point at a time (Bowyer and
// Watson). All within one large tetrahedron, whose corners are points 0 to 3.

#include "exact3.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

namespace bromesh::volume {

/// Each face of a tetrahedron, seen counterclockwise from the corner across from it.
inline constexpr int kFace[4][3] = {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}};

struct Cell {
    std::array<int, 4> v{-1, -1, -1, -1};
    std::array<int, 4> n{-1, -1, -1, -1};  // beyond the face across from each corner
    bool alive = false;
    bool inside = false;                   // for the one that uses it
};

class Delaunay3 {
public:
    std::vector<V3> p;
    std::vector<Cell> cells;
    std::vector<int> cavity;  // of the last find(): the cells that would go
    std::vector<int> fresh;   // of the last add(): the cells that came

    Delaunay3() {
        p = {{40, 40, 40}, {40, -40, -40}, {-40, 40, -40}, {-40, -40, 40}};
        Cell c;
        c.v = {0, 1, 2, 3};
        if (orient(p[0], p[1], p[2], p[3]) < 0) std::swap(c.v[2], c.v[3]);
        c.alive = true;
        cells.push_back(c);
        mark_.push_back(0);
        of_.assign(4, 0);
    }

    V3 at(int v) const { return p[static_cast<size_t>(v)]; }
    Cell& cell(int c) { return cells[static_cast<size_t>(c)]; }
    const Cell& cell(int c) const { return cells[static_cast<size_t>(c)]; }
    int cellOf(int v) const { return of_[static_cast<size_t>(v)]; }

    /// Works out the cavity of a place, starting near a cell. The point that is there
    /// already, or -1.
    int find(V3 q, int from) {
        const int c = locate(q, from);
        for (const int v : cell(c).v)
            if (at(v) == q) return v;
        cavity.assign(1, c);
        ++stamp_;
        mark_[static_cast<size_t>(c)] = stamp_;
        for (size_t k = 0; k < cavity.size(); ++k)
            for (const int n : cell(cavity[k]).n) {
                if (n < 0 || mark_[static_cast<size_t>(n)] == stamp_) continue;
                const Cell& o = cell(n);
                if (inSphere(at(o.v[0]), at(o.v[1]), at(o.v[2]), at(o.v[3]), q) <= 0) continue;
                mark_[static_cast<size_t>(n)] = stamp_;
                cavity.push_back(n);
            }
        return -1;
    }

    /// Puts a point into the cavity found for it.
    int add(V3 q) {
        const auto v = static_cast<int>(p.size());
        p.push_back(q);
        of_.push_back(-1);
        fresh.clear();
        links_.clear();
        for (const int c : cavity) {
            for (int i = 0; i < 4; ++i) {
                const int n = cell(c).n[static_cast<size_t>(i)];
                if (n >= 0 && mark_[static_cast<size_t>(n)] == stamp_) continue;
                const std::array<int, 4> old = cell(c).v;
                const int a = old[static_cast<size_t>(kFace[i][0])], b = old[static_cast<size_t>(kFace[i][1])], d = old[static_cast<size_t>(kFace[i][2])];
                const int made = slot();
                Cell& m = cell(made);
                m = Cell{};
                m.alive = true;
                m.v = {a, b, d, v};
                m.n[3] = n;
                if (n >= 0)
                    for (int& back : cell(n).n)
                        if (back == c) back = made;
                for (const int w : m.v) of_[static_cast<size_t>(w)] = made;
                fresh.push_back(made);
                links_.push_back({key(b, d), made, 0});
                links_.push_back({key(a, d), made, 1});
                links_.push_back({key(a, b), made, 2});
            }
        }
        // Two new cells share the face over each edge of the hole.
        std::sort(links_.begin(), links_.end(), [](const Link& x, const Link& y) { return x.key < y.key; });
        for (size_t k = 0; k + 1 < links_.size(); k += 2) {
            const Link &x = links_[k], &y = links_[k + 1];
            cell(x.cell).n[static_cast<size_t>(x.face)] = y.cell;
            cell(y.cell).n[static_cast<size_t>(y.face)] = x.cell;
        }
        for (const int c : cavity) {
            cell(c).alive = false;
            free_.push_back(c);
        }
        return v;
    }

    /// Every cell about a point.
    void star(int v, std::vector<int>& out) {
        out.assign(1, cellOf(v));
        ++stamp_;
        mark_[static_cast<size_t>(out[0])] = stamp_;
        for (size_t k = 0; k < out.size(); ++k) {
            const Cell c = cell(out[k]);
            for (size_t i = 0; i < 4; ++i)
                if (c.v[i] != v && c.n[i] >= 0 && mark_[static_cast<size_t>(c.n[i])] != stamp_) {
                    mark_[static_cast<size_t>(c.n[i])] = stamp_;
                    out.push_back(c.n[i]);
                }
        }
    }

    static uint64_t key(int a, int b) { return static_cast<uint64_t>(std::min(a, b)) << 32 | static_cast<uint32_t>(std::max(a, b)); }

private:
    struct Link {
        uint64_t key;
        int cell, face;
    };
    int slot() {
        // (Those of the cavity come free only when all new ones are made.)
        if (!free_.empty()) {
            const int c = free_.back();
            free_.pop_back();
            return c;
        }
        cells.emplace_back();
        mark_.push_back(0);
        return static_cast<int>(cells.size() - 1);
    }
    int locate(V3 q, int c) const {
        if (c < 0 || c >= static_cast<int>(cells.size()) || !cell(c).alive) c = of_.back() >= 0 ? of_.back() : of_[0];
        for (;;) {
            const Cell& t = cell(c);
            int next = -1;
            for (int i = 0; i < 4 && next < 0; ++i)
                if (t.n[static_cast<size_t>(i)] >= 0 && orient(at(t.v[static_cast<size_t>(kFace[i][0])]), at(t.v[static_cast<size_t>(kFace[i][1])]), at(t.v[static_cast<size_t>(kFace[i][2])]), q) < 0) next = t.n[static_cast<size_t>(i)];
            if (next < 0) return c;
            c = next;
        }
    }

    std::vector<int> of_;  // a cell at each point
    std::vector<int> free_;
    std::vector<uint32_t> mark_;
    std::vector<Link> links_;
    uint32_t stamp_ = 0;
};

}  // namespace bromesh::volume
