#include "tet_input.h"

#include <algorithm>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <unordered_map>

namespace bromesh::volume {

namespace {

size_t u(int i) { return static_cast<size_t>(i); }
uint64_t directed(int a, int b) { return static_cast<uint64_t>(static_cast<uint32_t>(a)) << 32 | static_cast<uint32_t>(b); }
[[noreturn]] void refuse(const std::string& why) { throw std::runtime_error("tetrahedra: " + why); }

/// Lower than this a triangle is a line.
constexpr double kFlat = 1e-9;

bool boxesTouch(double a0, double a1, double b0, double b1) { return std::max(std::min(a0, a1), std::min(b0, b1)) <= std::min(std::max(a0, a1), std::max(b0, b1)); }

/// Two segments in one plane, seen along an axis; ends count.
bool cross2(V3 p, V3 q, V3 a, V3 b, int axis) {
    const double o1 = turn(p, q, a, axis), o2 = turn(p, q, b, axis), o3 = turn(a, b, p, axis), o4 = turn(a, b, q, axis);
    if (o1 == 0 && o2 == 0 && o3 == 0 && o4 == 0) return boxesTouch(p.x, q.x, a.x, b.x) && boxesTouch(p.y, q.y, a.y, b.y) && boxesTouch(p.z, q.z, a.z, b.z);
    return o1 * o2 <= 0 && o3 * o4 <= 0;
}

/// Whether a segment and a triangle have a point in common.
bool pierces(V3 p, V3 q, V3 a, V3 b, V3 c) {
    const double op = orient(a, b, c, p), oq = orient(a, b, c, q);
    if (op == 0 && oq == 0) {
        int axis = 0;
        while (axis < 2 && turn(a, b, c, axis) == 0) ++axis;
        const double all = turn(a, b, c, axis);
        if (all == 0) return false;
        if (turn(a, b, p, axis) * all >= 0 && turn(b, c, p, axis) * all >= 0 && turn(c, a, p, axis) * all >= 0) return true;
        return cross2(p, q, a, b, axis) || cross2(p, q, b, c, axis) || cross2(p, q, c, a, axis);
    }
    if (op * oq > 0) return false;
    const double s1 = orient(p, q, a, b), s2 = orient(p, q, b, c), s3 = orient(p, q, c, a);
    return (s1 >= 0 && s2 >= 0 && s3 >= 0) || (s1 <= 0 && s2 <= 0 && s3 <= 0);
}

/// Whether two triangles have more in common than the corners they share.
bool collide(const std::vector<V3>& p, const Triangle& s, const Triangle& t) {
    int shared[3], alone[3], count = 0, others = 0, other = -1;
    for (const int v : s) {
        if (v == t[0] || v == t[1] || v == t[2]) shared[count++] = v;
        else alone[others++] = v;
    }
    const auto at = [&](int v) { return p[u(v)]; };
    if (count == 3) return true;
    if (count == 2) {
        for (const int v : t)
            if (v != shared[0] && v != shared[1]) other = v;
        const V3 a = at(shared[0]), b = at(shared[1]), c = at(alone[0]), d = at(other);
        if (orient(a, b, c, d) != 0) return false;
        int axis = 0;
        while (axis < 2 && turn(a, b, c, axis) == 0) ++axis;
        return turn(a, b, c, axis) * turn(a, b, d, axis) > 0;  // folded back on itself
    }
    if (count == 1) {
        int rest[2], k = 0;
        for (const int v : t)
            if (v != shared[0] && k < 2) rest[k++] = v;
        return pierces(at(alone[0]), at(alone[1]), at(t[0]), at(t[1]), at(t[2])) || pierces(at(rest[0]), at(rest[1]), at(s[0]), at(s[1]), at(s[2]));
    }
    for (size_t k = 0; k < 3; ++k)
        if (pierces(at(s[k]), at(s[(k + 1) % 3]), at(t[0]), at(t[1]), at(t[2])) || pierces(at(t[k]), at(t[(k + 1) % 3]), at(s[0]), at(s[1]), at(s[2]))) return true;
    return false;
}

/// Triangles that are lines (where a side of one meets two sides of others) go: the
/// one beyond their long side is cut in two.
void dropLines(Input& in) {
    for (int pass = 0; pass < 64; ++pass) {
        std::unordered_map<uint64_t, int> side;
        side.reserve(in.t.size() * 3);
        for (size_t i = 0; i < in.t.size(); ++i)
            for (size_t k = 0; k < 3; ++k) side[directed(in.t[i][k], in.t[i][(k + 1) % 3])] = static_cast<int>(i);
        std::vector<uint8_t> touched(in.t.size(), 0), gone(in.t.size(), 0);
        bool any = false, left = false;
        const size_t count = in.t.size();
        for (size_t i = 0; i < count; ++i) {
            const Triangle t = in.t[i];
            size_t k = 0;
            double longest = 0;
            for (size_t e = 0; e < 3; ++e)
                if (const double l = apart(in.p[u(t[e])], in.p[u(t[(e + 1) % 3])]); l > longest) longest = l, k = e;
            const int b = t[k], a = t[(k + 1) % 3], m = t[(k + 2) % 3];  // the long side runs from b to a
            const V3 A = in.p[u(a)];
            if (length(cross(in.p[u(b)] - A, in.p[u(m)] - A)) > kFlat * longest) continue;
            left = true;
            const auto it = side.find(directed(a, b));
            if (touched[i] || it == side.end() || touched[u(it->second)] || u(it->second) == i) continue;
            const size_t n = u(it->second);
            int x = -1;
            for (const int v : in.t[n])
                if (v != a && v != b) x = v;
            touched[i] = touched[n] = 1;
            gone[i] = 1;
            any = true;
            if (x == m) {
                gone[n] = 1;  // the two lie on each other
                continue;
            }
            in.t[n] = {a, m, x};
            in.t.push_back({m, b, x});
            in.source.push_back(in.source[n]);
        }
        gone.resize(in.t.size(), 0);
        size_t to = 0;
        for (size_t i = 0; i < in.t.size(); ++i)
            if (!gone[i]) in.t[to] = in.t[i], in.source[to] = in.source[i], ++to;
        in.t.resize(to), in.source.resize(to);
        if (!left) return;
        if (!any) break;
    }
    refuse("the surface has triangles without an area that could not be merged with others");
}

void checkClosed(const Input& in) {
    std::unordered_map<uint64_t, int> side;
    side.reserve(in.t.size() * 3);
    for (const Triangle& t : in.t)
        for (size_t k = 0; k < 3; ++k) ++side[directed(t[k], t[(k + 1) % 3])];
    size_t open = 0;
    const Triangle* first = nullptr;
    size_t which = 0;
    for (const Triangle& t : in.t)
        for (size_t k = 0; k < 3; ++k) {
            const int a = t[k], b = t[(k + 1) % 3];
            const auto back = side.find(directed(b, a));
            if (side[directed(a, b)] > 1) {
                const std::string edge = "the edge from " + in.where(in.p[u(a)]) + " to " + in.where(in.p[u(b)]);
                if (back == side.end()) refuse(edge + " has triangles that face opposite ways");
                refuse(edge + " has more than two triangles");
            }
            if (back == side.end()) {
                if (!first) first = &t, which = k;
                ++open;
            }
        }
    if (open) refuse("the surface is not closed: " + std::to_string(open) + (open == 1 ? " edge has" : " edges have") + " a triangle on one side only, the first from " + in.where(in.p[u((*first)[which])]) + " to " + in.where(in.p[u((*first)[(which + 1) % 3])]));
}

void checkApart(const Input& in) {
    const SurfaceTree tree(in.p, in.t);
    for (size_t i = 0; i < in.t.size(); ++i) {
        const V3 a = in.p[u(in.t[i][0])], b = in.p[u(in.t[i][1])], c = in.p[u(in.t[i][2])];
        const V3 low{std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})}, high{std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})};
        tree.within(low, high, [&](int j) {
            if (u(j) <= i || !collide(in.p, in.t[i], in.t[u(j)])) return;
            refuse("the surface crosses or touches itself: triangles " + std::to_string(in.source[i]) + " and " + std::to_string(in.source[u(j)]) + ", near " + in.where((a + b + c) * (1.0 / 3)));
        });
    }
}

/// Parts within parts: one facing outward must lie in the open, a hollow in one other.
void checkNested(const Input& in) {
    std::vector<int> root(in.p.size());
    for (size_t v = 0; v < root.size(); ++v) root[v] = static_cast<int>(v);
    const auto top = [&](int v) {
        while (root[u(v)] != v) v = root[u(v)] = root[u(root[u(v)])];
        return v;
    };
    for (const Triangle& t : in.t) root[u(top(t[1]))] = top(t[0]), root[u(top(t[2]))] = top(t[0]);
    std::map<int, double> parts;  // the volume of each
    for (const Triangle& t : in.t) parts[top(t[0])] += dot(in.p[u(t[0])], cross(in.p[u(t[1])], in.p[u(t[2])]));
    if (parts.size() < 2) return;
    for (const auto& [part, volume] : parts) {
        const V3 o = in.p[u(part)];
        double turns = 0;  // how often the others go round a point of this one
        for (const Triangle& t : in.t) {
            if (top(t[0]) == part) continue;
            const V3 a = in.p[u(t[0])] - o, b = in.p[u(t[1])] - o, c = in.p[u(t[2])] - o;
            const double la = length(a), lb = length(b), lc = length(c);
            turns += 2 * std::atan2(dot(a, cross(b, c)), la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb);
        }
        turns /= 4 * 3.14159265358979323846;
        if (volume > 0 && std::fabs(turns) > 0.5) refuse("one part of the surface lies inside another and faces the same way, near " + in.where(o) + "; a hollow faces inward");
        if (volume <= 0 && std::fabs(turns - 1) > 0.5) refuse("a part of the surface faces inward but is no hollow in another, near " + in.where(o));
    }
}

void findRidges(Input& in, double crease) {
    const double limit = std::cos(crease * 3.14159265358979323846 / 180), bend = std::cos(3.14159265358979323846 / 6);
    std::vector<V3> normal(in.t.size()), about(in.p.size());
    std::unordered_map<uint64_t, int> side;
    side.reserve(in.t.size() * 3);
    for (size_t i = 0; i < in.t.size(); ++i) {
        const Triangle& t = in.t[i];
        const V3 a = in.p[u(t[0])], n = cross(in.p[u(t[1])] - a, in.p[u(t[2])] - a);
        normal[i] = unit(n);
        in.area += length(n) / 2;
        for (size_t k = 0; k < 3; ++k) side[directed(t[k], t[(k + 1) % 3])] = static_cast<int>(i), about[u(t[k])] = about[u(t[k])] + n;
    }
    std::vector<std::vector<int>> next(in.p.size());
    for (size_t i = 0; i < in.t.size(); ++i)
        for (size_t k = 0; k < 3; ++k) {
            const int a = in.t[i][k], b = in.t[i][(k + 1) % 3];
            if (a < b && dot(normal[i], normal[u(side[directed(b, a)])]) < limit) next[u(a)].push_back(b), next[u(b)].push_back(a);
        }
    std::vector<int> corner(in.p.size(), -1);
    in.onRidge.assign(in.p.size(), 0);
    const auto makeCorner = [&](int v) {
        if (corner[u(v)] < 0) corner[u(v)] = static_cast<int>(in.corners.size()), in.corners.push_back(v);
    };
    for (size_t v = 0; v < in.p.size(); ++v) {
        in.onRidge[v] = !next[v].empty();
        if (next[v].empty()) continue;
        if (next[v].size() != 2 || dot(unit(in.p[v] - in.p[u(next[v][0])]), unit(in.p[u(next[v][1])] - in.p[v])) < bend) makeCorner(static_cast<int>(v));
    }
    // Tips, where no edge turns by much but all of them together do.
    for (size_t i = 0; i < in.t.size(); ++i)
        for (const int v : in.t[i])
            if (!in.onRidge[u(v)] && dot(normal[i], unit(about[u(v)])) < limit) makeCorner(v);

    std::map<std::pair<int, int>, bool> walked;
    const auto walk = [&](int from, int to) {
        if (walked[{std::min(from, to), std::max(from, to)}]) return;
        Chain c;
        const auto put = [&](int v) {
            const V3 q = in.p[u(v)];
            c.s.push_back(c.p.empty() ? 0 : c.s.back() + apart(c.p.back(), q));
            c.p.push_back(q);
        };
        const int start = from;
        put(from);
        for (;;) {
            walked[{std::min(from, to), std::max(from, to)}] = true;
            put(to);
            if (corner[u(to)] >= 0 || to == start) break;
            const int on = next[u(to)][0] == from ? next[u(to)][1] : next[u(to)][0];
            from = to, to = on;
        }
        if (corner[u(start)] >= 0) c.a = corner[u(start)], c.b = corner[u(to)];
        in.chains.push_back(std::move(c));
    };
    for (const int v : std::vector<int>(in.corners))
        for (const int o : next[u(v)]) walk(v, o);
    for (size_t v = 0; v < in.p.size(); ++v)
        for (const int o : next[v]) walk(static_cast<int>(v), o);
}

}  // namespace

V3 Chain::at(double along) const {
    const auto it = std::lower_bound(s.begin(), s.end(), along);
    if (it == s.end()) return p.back();
    const auto k = static_cast<size_t>(it - s.begin());
    if (k == 0 || s[k] == along) return p[k];
    const double f = (along - s[k - 1]) / (s[k] - s[k - 1]);
    return snap(p[k - 1] + (p[k] - p[k - 1]) * f);
}

double Chain::bend(double from, double to, double& where) const {
    const V3 a = at(from), ab = at(to) - a;
    const double l = dot(ab, ab);
    double worst = 0;
    for (auto k = static_cast<size_t>(std::upper_bound(s.begin(), s.end(), from) - s.begin()); k < s.size() && s[k] < to; ++k) {
        const V3 q = p[k] - a;
        const double f = l > 0 ? std::clamp(dot(q, ab) / l, 0.0, 1.0) : 0, d = length(q - ab * f);
        if (d > worst) worst = d, where = s[k];
    }
    return worst;
}

std::string Input::where(V3 q) const {
    const V3 g = back(q);
    char text[120];
    std::snprintf(text, sizeof text, "(%.6g, %.6g, %.6g)", g.x, g.y, g.z);
    return text;
}

Input readSurface(const double* positions, size_t vertices, const uint32_t* indices, size_t triangles, double crease, double weld) {
    if (triangles < 4 || vertices < 4) refuse("a closed surface has at least four triangles");
    if (vertices > 0x7ffffff0u || triangles > 0x3fffffffu) refuse("the surface is too large");
    Input in;
    V3 low{INFINITY, INFINITY, INFINITY}, high = low * -1;
    for (size_t k = 0; k < triangles * 3; ++k) {
        if (indices[k] >= vertices) refuse("a triangle names point " + std::to_string(indices[k]) + " of " + std::to_string(vertices));
        const double* q = positions + size_t{3} * indices[k];
        if (!std::isfinite(q[0]) || !std::isfinite(q[1]) || !std::isfinite(q[2])) refuse("point " + std::to_string(indices[k]) + " is not finite");
        low = {std::min(low.x, q[0]), std::min(low.y, q[1]), std::min(low.z, q[2])};
        high = {std::max(high.x, q[0]), std::max(high.y, q[1]), std::max(high.z, q[2])};
    }
    const double span = std::max({high.x - low.x, high.y - low.y, high.z - low.z});
    if (!(span > 0) || !std::isfinite(span) || !std::isfinite(1 / span)) refuse("the surface has no extent");
    in.middle = low + (high - low) * 0.5;
    in.scale = 1 / span;

    // Points by the box they are in; one that is near enough is in one of the eight boxes about.
    const double near = weld > 0 ? std::min(weld * in.scale, 0.01) : 1e-6, box = 2 * near;
    struct Hash {
        size_t operator()(const std::array<int64_t, 3>& a) const {
            size_t h = 0;
            for (const int64_t x : a) h = h * 1000003u ^ std::hash<int64_t>{}(x);
            return h;
        }
    };
    std::unordered_map<std::array<int64_t, 3>, std::vector<int>, Hash> known;
    const auto boxOf = [&](double x) { return static_cast<int64_t>(std::floor(x / box)); };
    const auto pointAt = [&](V3 s, uint32_t from) {
        const int64_t x[2] = {boxOf(s.x - near), boxOf(s.x + near)}, y[2] = {boxOf(s.y - near), boxOf(s.y + near)}, z[2] = {boxOf(s.z - near), boxOf(s.z + near)};
        int best = -1;
        double least = near;
        for (const int64_t i : x)
            for (const int64_t j : y)
                for (const int64_t k : z)
                    if (const auto it = known.find({i, j, k}); it != known.end())
                        for (const int v : it->second)
                            if (const double d = apart(in.p[u(v)], s); d <= least) least = d, best = v;
        if (best >= 0) return best;
        best = static_cast<int>(in.p.size());
        in.p.push_back(s), in.given.push_back(static_cast<int>(from));
        known[{boxOf(s.x), boxOf(s.y), boxOf(s.z)}].push_back(best);
        return best;
    };
    std::vector<int> as(vertices, -1);
    for (size_t i = 0; i < triangles; ++i) {
        Triangle t{};
        for (size_t k = 0; k < 3; ++k) {
            const uint32_t v = indices[3 * i + k];
            if (as[v] < 0) {
                const double* q = positions + size_t{3} * v;
                as[v] = pointAt(snap((V3{q[0], q[1], q[2]} - in.middle) * in.scale), v);
            }
            t[k] = as[v];
        }
        if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) continue;
        in.t.push_back(t), in.source.push_back(static_cast<uint32_t>(i));
    }
    if (in.t.size() < 4) refuse("a closed surface has at least four triangles with an area");
    checkClosed(in);
    dropLines(in);
    checkClosed(in);
    for (const Triangle& t : in.t) in.volume += dot(in.p[u(t[0])], cross(in.p[u(t[1])], in.p[u(t[2])])) / 6;
    if (std::fabs(in.volume) < 1e-12) refuse("the surface encloses no volume");
    if (in.volume < 0) {
        in.volume = -in.volume;
        for (Triangle& t : in.t) std::swap(t[1], t[2]);
    }
    checkApart(in);
    checkNested(in);
    findRidges(in, crease);
    std::vector<uint8_t> used(in.p.size(), 0);
    for (const Triangle& t : in.t)
        for (const int v : t) used[u(v)] = 1;
    in.euler = static_cast<long>(std::count(used.begin(), used.end(), 1)) - static_cast<long>(in.t.size() / 2);  // (three edges to two triangles)
    return in;
}

}  // namespace bromesh::volume
