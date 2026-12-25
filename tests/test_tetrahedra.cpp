#include "test_framework.h"

#include "../src/volume/delaunay3.h"
#include "../src/volume/surface_tree.h"
#include "bromesh/volume/tetrahedra.h"

#include <map>
#include <random>
#include <stdexcept>

using namespace bromesh;
using namespace bromesh::volume;

namespace {

std::vector<double> wide(const std::vector<float>& v) { return {v.begin(), v.end()}; }
TetMesh fill(const MeshData& m, const TetOptions& o) {
    const std::vector<double> p = wide(m.positions);
    return tetrahedralize(p.data(), p.size() / 3, m.indices.data(), m.indices.size() / 3, o);
}
bool conforms(const TetMesh& m) {
    std::map<std::array<uint32_t, 3>, int> faces;
    for (size_t c = 0; c < m.tetrahedra.size(); c += 4)
        for (const auto& f : kFace) {
            std::array<uint32_t, 3> k{m.tetrahedra[c + static_cast<size_t>(f[0])], m.tetrahedra[c + static_cast<size_t>(f[1])], m.tetrahedra[c + static_cast<size_t>(f[2])]};
            std::sort(k.begin(), k.end());
            ++faces[k];
        }
    size_t skin = 0;
    for (const auto& [k, n] : faces) {
        if (n > 2) return false;
        skin += n == 1;
    }
    // Each side of a surface triangle is another's, turned round, and used once.
    std::map<std::pair<uint32_t, uint32_t>, int> sides;
    for (size_t t = 0; t < m.triangles.size(); t += 3)
        for (size_t k = 0; k < 3; ++k) ++sides[{m.triangles[t + k], m.triangles[t + (k + 1) % 3]}];
    for (const auto& [s, n] : sides)
        if (n != 1 || !sides.count({s.second, s.first})) return false;
    return skin * 3 == m.triangles.size();
}

}  // namespace

TEST(tet_predicates) {
    const V3 a{0, 0, 0}, b{1, 0, 0}, c{0, 1, 0}, d{0, 0, 1};
    ASSERT(orient(a, b, c, d) > 0, "orient: above");
    ASSERT(orient(a, c, b, d) < 0, "orient: below");
    ASSERT(inSphere(a, b, c, d, {0.5, 0.5, 0.5}) > 0, "inSphere: the centre");
    ASSERT(inSphere(a, b, c, d, {2, 2, 2}) < 0, "inSphere: outside");
    ASSERT(inSphere(a, b, c, d, {1, 1, 1}) == 0, "inSphere: on it");
    // One step of the grid is seen, on a plane that is askew and far from the origin.
    const double step = 1.0 / 274877906944.0;
    const V3 o = snap({0.3, -0.41, 0.27}), u = snap({0.11, 0.07, -0.05}), v = snap({-0.03, 0.09, 0.13});
    const V3 on = o + u * 3 + v * 2;
    ASSERT(orient(o, o + u, o + v, on) == 0, "orient: exactly in the plane");
    const double up = orient(o, o + u, o + v, on + V3{0, 0, step}), down = orient(o, o + u, o + v, on - V3{0, 0, step});
    ASSERT(up * down < 0, "orient: a step above and a step below");
    const double in = inSphere(a, b, c, d, {1 - step, 1, 1}), out = inSphere(a, b, c, d, {1 + step, 1, 1});
    ASSERT(in > 0 && out < 0, "inSphere: a step inside and a step outside");
}

TEST(tet_delaunay) {
    // A lattice, where eight points and more lie on every sphere; then random points.
    Delaunay3 t;
    std::vector<V3> p;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            for (int k = 0; k < 6; ++k) p.push_back(snap({i / 6.0 - 0.4, j / 6.0 - 0.4, k / 6.0 - 0.4}));
    std::mt19937 random(5);
    for (int i = 0; i < 300; ++i) {
        const auto r = [&] { return static_cast<double>(random()) / 4294967296.0 - 0.5; };
        const double x = r(), y = r(), z = r();
        p.push_back(snap({x, y, z}));
    }
    int last = 0;
    for (const V3 q : p) {
        if (t.find(q, last) >= 0) continue;
        t.add(q);
        last = t.fresh.front();
    }
    ASSERT(t.find(p[7], last) >= 0, "a point that is there is found");
    bool positive = true, linked = true, empty = true;
    double volume = 0;
    for (size_t c = 0; c < t.cells.size(); ++c) {
        const Cell& x = t.cells[c];
        if (!x.alive) continue;
        const double v = orient(t.at(x.v[0]), t.at(x.v[1]), t.at(x.v[2]), t.at(x.v[3]));
        positive &= v > 0;
        volume += v;
        for (size_t i = 0; i < 4; ++i) {
            if (x.n[i] < 0) continue;
            const Cell& y = t.cell(x.n[i]);
            linked &= y.alive && std::count(y.n.begin(), y.n.end(), static_cast<int>(c)) == 1;
            for (const int w : y.v)
                if (std::find(x.v.begin(), x.v.end(), w) == x.v.end()) empty &= inSphere(t.at(x.v[0]), t.at(x.v[1]), t.at(x.v[2]), t.at(x.v[3]), t.at(w)) <= 0;
        }
    }
    ASSERT(positive, "every cell has a volume");
    ASSERT(linked, "neighbours name each other");
    ASSERT(empty, "no neighbour's corner is inside a sphere");
    const double all = std::fabs(orient({40, 40, 40}, {40, -40, -40}, {-40, 40, -40}, {-40, -40, 40}));
    ASSERT(std::fabs(volume - all) < 1e-9 * all, "the cells fill the outer one");
}

TEST(tet_surface_tree) {
    const MeshData m = sphere(1.0f, 32, 24);
    std::vector<V3> p;
    std::vector<Triangle> t;
    for (size_t i = 0; i < m.positions.size(); i += 3) p.push_back({m.positions[i], m.positions[i + 1], m.positions[i + 2]});
    for (size_t i = 0; i < m.indices.size(); i += 3) t.push_back({static_cast<int>(m.indices[i]), static_cast<int>(m.indices[i + 1]), static_cast<int>(m.indices[i + 2])});
    const SurfaceTree tree(p, t);
    const double inside = tree.nearest({0.1, 0.2, 0.1}).d, outside = tree.nearest({1, 1, 1}).d;
    ASSERT(std::fabs(std::fabs(inside) - 0.755) < 0.02, "distance from inside");
    ASSERT(std::fabs(std::fabs(outside) - 0.732) < 0.02, "distance from outside");
    ASSERT(inside * outside < 0, "the two sides differ");
    V3 hit;
    ASSERT(tree.along({0.2, 0, 0}, {1, 0, 0}, 1, hit) && std::fabs(hit.x - 1) < 0.02, "a line meets it");
    ASSERT(!tree.along({0.2, 0, 0}, {1, 0, 0}, 0.5, hit), "too far");
}

TEST(tetrahedra_box) {
    TetOptions o;
    o.size = 0.5;
    const TetMesh m = fill(box(1, 0.5f, 0.5f), o);
    ASSERT(conforms(m), "box: faces meet");
    ASSERT(std::fabs(m.volume - 2) < 1e-9, "box: volume");
    ASSERT(m.error < 1e-9, "box: surface kept");
    ASSERT(m.source.size() * 3 == m.triangles.size(), "box: sources");
    std::printf("  box: %zu tetrahedra, dihedral %.1f to %.1f, poor %zu\n", m.tetrahedra.size() / 4, m.smallestDihedral, m.largestDihedral, m.poor);
}

TEST(tetrahedra_curved) {
    TetOptions o;
    o.size = 0.4, o.error = 0.01;
    const TetMesh ball = fill(sphere(1, 48, 32), o), ring = fill(torus(1, 0.4f, 48, 24), o);
    ASSERT(conforms(ball) && conforms(ring), "curved: faces meet");
    ASSERT(ball.error <= 0.02 && ring.error <= 0.02, "curved: within twice the error");
    ASSERT(std::fabs(ball.volume - 4.18879) < 0.2, "ball: volume");
    ASSERT(std::fabs(ring.volume - 3.15827) < 0.35, "ring: volume");
    std::printf("  ball: %zu tetrahedra, dihedral from %.1f, poor %zu\n", ball.tetrahedra.size() / 4, ball.smallestDihedral, ball.poor);
}

TEST(tetrahedra_plain_bodies) {
    // Whatever is asked of a plain body, no tetrahedra may meet in an edge only.
    for (const double size : {0.3, 0.4, 0.5, 0.7, 1.0})
        for (const double error : {0.03, 0.02, 0.01, 0.006}) {
            TetOptions o;
            o.size = size, o.error = error;
            for (const MeshData& m : {sphere(1, 48, 32), cylinder(0.5f, 1, 48), torus(1, 0.35f, 48, 24)}) {
                std::string said;
                bool good = false;
                try {
                    const TetMesh t = fill(m, o);
                    good = conforms(t) && t.error <= 2 * error;
                } catch (const std::runtime_error& e) {
                    said = e.what();
                }
                if (!good) std::printf("  %zu triangles, size %g, error %g: %s\n", m.indices.size() / 3, size, error, said.empty() ? "unsound" : said.c_str());
                ASSERT(good, "a plain body is filled");
            }
        }
}

// As many as the size asks for, about, however fine the sides of a round body are.
TEST(tetrahedra_no_more_than_asked) {
    for (const int sides : {16, 48, 142})
        for (const float half : {10.0f, 100.0f}) {
            const MeshData rod = cylinder(10, half, sides);
            const TetMesh m = fill(rod, {.size = 5, .error = 0.6});
            const size_t count = m.tetrahedra.size() / 4;
            const double want = 8.5 * m.volume / (5 * 5 * 5);
            std::printf("  rod of %d sides, %g long: %zu tetrahedra, %.0f by size, dihedral from %.1f, poor %zu\n", sides, 2 * half, count, want, m.smallestDihedral, m.poor);
            ASSERT(conforms(m) && static_cast<double>(count) < 3 * want, "a rod: no more tetrahedra than its size asks for");
            ASSERT(m.poor * 10 < count && m.error < 1.2, "a rod: few poor ones, within its error");
        }
}

TEST(tetrahedra_refuses) {
    MeshData m = box(1, 1, 1);
    m.indices.resize(m.indices.size() - 3);
    std::string said;
    try {
        fill(m, {});
    } catch (const std::runtime_error& e) {
        said = e.what();
    }
    ASSERT(said.find("not closed") != std::string::npos, "an open box is refused");
}
