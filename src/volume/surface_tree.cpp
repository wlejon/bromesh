#include "surface_tree.h"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <unordered_map>

namespace bromesh::volume {

namespace {

double& axisOf(V3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; }
double axisOf(const V3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; }
void grow(V3& low, V3& high, V3 p) {
    low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
    high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
}
double toBox(V3 low, V3 high, V3 p) {  // squared
    const double x = std::max({low.x - p.x, 0.0, p.x - high.x}), y = std::max({low.y - p.y, 0.0, p.y - high.y}), z = std::max({low.z - p.z, 0.0, p.z - high.z});
    return x * x + y * y + z * z;
}
uint64_t key(int a, int b) { return static_cast<uint64_t>(std::min(a, b)) << 32 | static_cast<uint32_t>(std::max(a, b)); }

/// The nearest place on a triangle (Ericson). part: 0 inside, 1 to 3 on ab, bc, ca, 4 to 6 at a, b, c.
V3 onTriangle(V3 p, V3 a, V3 b, V3 c, int& part) {
    const V3 ab = b - a, ac = c - a, ap = p - a;
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return part = 4, a;
    const V3 bp = p - b;
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return part = 5, b;
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return part = 1, a + ab * (d1 / (d1 - d3));
    const V3 cp = p - c;
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return part = 6, c;
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return part = 3, a + ac * (d2 / (d2 - d6));
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) return part = 2, b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    const double all = 1 / (va + vb + vc);
    return part = 0, a + ab * (vb * all) + ac * (vc * all);
}

}  // namespace

SurfaceTree::SurfaceTree(std::vector<V3> points, std::vector<Triangle> triangles) : p_(std::move(points)), t_(std::move(triangles)) {
    face_.resize(t_.size()), side_.resize(t_.size()), corner_.resize(p_.size());
    std::unordered_map<uint64_t, V3> edges;
    edges.reserve(t_.size() * 2);
    for (size_t i = 0; i < t_.size(); ++i) {
        const Triangle& t = t_[i];
        const V3 a = p_[static_cast<size_t>(t[0])], b = p_[static_cast<size_t>(t[1])], c = p_[static_cast<size_t>(t[2])], n = cross(b - a, c - a);
        if (!(length(n) > 1e-24)) continue;
        face_[i] = unit(n);
        order_.push_back(static_cast<int>(i));
        const V3 at[3] = {a, b, c};
        for (int k = 0; k < 3; ++k) {
            V3& e = edges[key(t[static_cast<size_t>(k)], t[static_cast<size_t>((k + 1) % 3)])];
            e = e + face_[i];
            const V3 u = unit(at[(k + 1) % 3] - at[k]), v = unit(at[(k + 2) % 3] - at[k]);
            V3& w = corner_[static_cast<size_t>(t[static_cast<size_t>(k)])];
            w = w + face_[i] * std::acos(std::clamp(dot(u, v), -1.0, 1.0));
        }
    }
    for (const int i : order_)
        for (size_t k = 0; k < 3; ++k) side_[static_cast<size_t>(i)][k] = edges[key(t_[static_cast<size_t>(i)][k], t_[static_cast<size_t>(i)][(k + 1) % 3])];
    if (order_.empty()) return;
    nodes_.reserve(order_.size());
    nodes_.emplace_back();
    build(0, 0, static_cast<int>(order_.size()));
}

void SurfaceTree::build(int node, int first, int count) {
    V3 low{INFINITY, INFINITY, INFINITY}, high = low * -1, mLow = low, mHigh = high;
    const auto middle = [&](int i) {
        const Triangle& t = t_[static_cast<size_t>(i)];
        return (p_[static_cast<size_t>(t[0])] + p_[static_cast<size_t>(t[1])] + p_[static_cast<size_t>(t[2])]) * (1.0 / 3);
    };
    for (int k = first; k < first + count; ++k) {
        const int i = order_[static_cast<size_t>(k)];
        for (const int v : t_[static_cast<size_t>(i)]) grow(low, high, p_[static_cast<size_t>(v)]);
        grow(mLow, mHigh, middle(i));
    }
    nodes_[static_cast<size_t>(node)].low = low, nodes_[static_cast<size_t>(node)].high = high;
    if (count <= 4) {
        nodes_[static_cast<size_t>(node)].first = first, nodes_[static_cast<size_t>(node)].count = count;
        return;
    }
    const V3 wide = mHigh - mLow;
    const int axis = wide.x >= wide.y && wide.x >= wide.z ? 0 : wide.y >= wide.z ? 1 : 2, half = count / 2;
    std::nth_element(order_.begin() + first, order_.begin() + first + half, order_.begin() + first + count, [&](int a, int b) { return axisOf(middle(a), axis) < axisOf(middle(b), axis); });
    const auto children = static_cast<int>(nodes_.size());
    nodes_[static_cast<size_t>(node)].first = children;
    nodes_.emplace_back(), nodes_.emplace_back();
    build(children, first, half);
    build(children + 1, first + half, count - half);
}

SurfaceTree::Near SurfaceTree::nearest(V3 p) const {
    Near out;
    if (nodes_.empty()) return out;
    double best = INFINITY;
    int part = 0;
    std::pair<int, double> stack[128];
    int depth = 0;
    stack[depth++] = {0, 0};
    while (depth) {
        const auto [at, d] = stack[--depth];
        if (d >= best) continue;
        const Node& n = nodes_[static_cast<size_t>(at)];
        if (n.count) {
            for (int k = n.first; k < n.first + n.count; ++k) {
                const int i = order_[static_cast<size_t>(k)];
                const Triangle& t = t_[static_cast<size_t>(i)];
                int which = 0;
                const V3 q = onTriangle(p, p_[static_cast<size_t>(t[0])], p_[static_cast<size_t>(t[1])], p_[static_cast<size_t>(t[2])], which);
                if (const double e = dot(q - p, q - p); e < best) best = e, out.at = q, out.triangle = i, part = which;
            }
            continue;
        }
        std::pair<int, double> a{n.first, toBox(nodes_[static_cast<size_t>(n.first)].low, nodes_[static_cast<size_t>(n.first)].high, p)};
        std::pair<int, double> b{n.first + 1, toBox(nodes_[static_cast<size_t>(n.first) + 1].low, nodes_[static_cast<size_t>(n.first) + 1].high, p)};
        if (a.second < b.second) std::swap(a, b);
        stack[depth++] = a, stack[depth++] = b;  // the nearer one first
    }
    if (out.triangle < 0) return out;
    const auto i = static_cast<size_t>(out.triangle);
    const V3 normal = part == 0 ? face_[i] : part <= 3 ? side_[i][static_cast<size_t>(part - 1)] : corner_[static_cast<size_t>(t_[i][static_cast<size_t>(part - 4)])];
    out.d = std::sqrt(best) * (dot(p - out.at, normal) < 0 ? -1 : 1);
    return out;
}

bool SurfaceTree::along(V3 o, V3 way, double reach, V3& hit) const {
    if (nodes_.empty()) return false;
    double best = reach;
    bool found = false;
    std::vector<int> stack{0};
    while (!stack.empty()) {
        const Node& n = nodes_[static_cast<size_t>(stack.back())];
        stack.pop_back();
        double from = -best, to = best;
        for (int k = 0; k < 3 && from <= to; ++k) {
            const double w = axisOf(way, k), x = axisOf(o, k), low = axisOf(n.low, k) - 1e-12, high = axisOf(n.high, k) + 1e-12;
            if (w == 0) {
                if (x < low || x > high) from = 1, to = 0;
                continue;
            }
            const double a = (low - x) / w, b = (high - x) / w;
            from = std::max(from, std::min(a, b)), to = std::min(to, std::max(a, b));
        }
        if (from > to) continue;
        if (!n.count) {
            stack.push_back(n.first), stack.push_back(n.first + 1);
            continue;
        }
        for (int k = n.first; k < n.first + n.count; ++k) {
            const Triangle& t = t_[static_cast<size_t>(order_[static_cast<size_t>(k)])];
            const V3 a = p_[static_cast<size_t>(t[0])], ab = p_[static_cast<size_t>(t[1])] - a, ac = p_[static_cast<size_t>(t[2])] - a, h = cross(way, ac);
            const double det = dot(ab, h);
            if (std::fabs(det) < 1e-300) continue;
            const V3 s = o - a, q = cross(s, ab);
            const double u = dot(s, h) / det, v = dot(way, q) / det, d = dot(ac, q) / det;
            if (u < -1e-9 || v < -1e-9 || u + v > 1 + 1e-9 || std::fabs(d) > best) continue;
            best = std::fabs(d), found = true;
            hit = o + way * d;
        }
    }
    return found;
}

void SurfaceTree::within(V3 low, V3 high, const std::function<void(int)>& f) const {
    if (nodes_.empty()) return;
    const auto touches = [&](V3 a, V3 b) { return a.x <= high.x && b.x >= low.x && a.y <= high.y && b.y >= low.y && a.z <= high.z && b.z >= low.z; };
    std::vector<int> stack{0};
    while (!stack.empty()) {
        const Node& n = nodes_[static_cast<size_t>(stack.back())];
        stack.pop_back();
        if (!touches(n.low, n.high)) continue;
        if (!n.count) stack.push_back(n.first), stack.push_back(n.first + 1);
        else
            for (int k = n.first; k < n.first + n.count; ++k) f(order_[static_cast<size_t>(k)]);
    }
}

}  // namespace bromesh::volume
