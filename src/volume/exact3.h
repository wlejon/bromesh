#pragma once

// Points on a grid so fine that it does not matter, and so coarse that a
// difference of two is exact; and the questions a triangulation in space stands on,
// answered without a rounding error (Shewchuk's way: plain numbers first, and a sum
// kept in parts where those cannot tell).

#include <cmath>

namespace bromesh::volume {

struct V3 {
    double x = 0, y = 0, z = 0;
};
inline V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V3 operator*(V3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline bool operator==(V3 a, V3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
inline double dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V3 cross(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double length(V3 a) { return std::sqrt(dot(a, a)); }
inline double apart(V3 a, V3 b) { return length(a - b); }
inline V3 unit(V3 a) {
    const double l = length(a);
    return l > 0 ? a * (1 / l) : V3{};
}

/// Everything lies within 64 of the origin, on steps of 2^-38.
inline V3 snap(V3 p) {
    constexpr double k = 274877906944.0;
    return {std::round(p.x * k) / k, std::round(p.y * k) / k, std::round(p.z * k) / k};
}

namespace exact {

/// A number as a sum of doubles that do not overlap, the smallest first.
template <int N>
struct Parts {
    int n = 0;
    double v[N];
    void put(double x) {
        if (x != 0) v[n++] = x;
    }
    double sign() const { return n ? v[n - 1] : 0; }
};
inline void twoSum(double a, double b, double& s, double& e) {
    s = a + b;
    const double t = s - a;
    e = (a - (s - t)) + (b - t);
}
inline Parts<2> product(double a, double b) {
    Parts<2> out;
    const double p = a * b;
    out.put(std::fma(a, b, -p));
    out.put(p);
    return out;
}
template <int N, int M>
Parts<N + M> plus(const Parts<N>& a, const Parts<M>& b, double sign = 1) {
    Parts<N + M> out;
    int i = 0, j = 0;
    double sum = 0, e = 0;
    bool any = false;
    while (i < a.n || j < b.n) {
        const bool first = j == b.n || (i < a.n && std::fabs(a.v[i]) < std::fabs(b.v[j]));
        const double next = first ? a.v[i++] : sign * b.v[j++];
        if (!any) {
            sum = next, any = true;
            continue;
        }
        twoSum(sum, next, sum, e);
        out.put(e);
    }
    out.put(sum);
    return out;
}
template <int N>
Parts<2 * N> times(const Parts<N>& a, double b) {
    Parts<2 * N> out;
    if (!a.n || b == 0) return out;
    double sum = a.v[0] * b, e = std::fma(a.v[0], b, -sum);
    out.put(e);
    for (int i = 1; i < a.n; ++i) {
        const double p = a.v[i] * b, q = std::fma(a.v[i], b, -p);
        twoSum(sum, q, sum, e);
        out.put(e);
        twoSum(p, sum, sum, e);
        out.put(e);
    }
    out.put(sum);
    return out;
}
template <int N, int M>
Parts<2 * N * M> product(const Parts<N>& a, const Parts<M>& b) {
    Parts<2 * N * M> out;
    for (int j = 0; j < b.n; ++j) {
        const auto more = plus(out, times(a, b.v[j]));
        out.n = 0;
        for (int k = 0; k < more.n; ++k) out.put(more.v[k]);
    }
    return out;
}
inline Parts<4> minor(double a, double b, double c, double d) { return plus(product(a, b), product(c, d), -1); }  // a b - c d
/// a . (b x c), of exact numbers
inline Parts<24> triple(V3 a, V3 b, V3 c) {
    return plus(plus(times(minor(b.y, c.z, b.z, c.y), a.x), times(minor(b.z, c.x, b.x, c.z), a.y)), times(minor(b.x, c.y, b.y, c.x), a.z));
}
inline Parts<6> square(V3 a) { return plus(plus(product(a.x, a.x), product(a.y, a.y)), product(a.z, a.z)); }

inline double tripleSize(V3 a, V3 b, V3 c) {
    return std::fabs(a.x) * (std::fabs(b.y * c.z) + std::fabs(b.z * c.y)) + std::fabs(a.y) * (std::fabs(b.z * c.x) + std::fabs(b.x * c.z)) + std::fabs(a.z) * (std::fabs(b.x * c.y) + std::fabs(b.y * c.x));
}

}  // namespace exact

/// Above zero when d lies on the side of a, b, c that sees them counterclockwise;
/// zero only when the four are in one plane. Six times the volume, about.
inline double orient(V3 a, V3 b, V3 c, V3 d) {
    const V3 u = b - a, v = c - a, w = d - a;
    const double det = dot(u, cross(v, w));
    if (std::fabs(det) > 1e-15 * exact::tripleSize(u, v, w)) return det;
    return exact::triple(u, v, w).sign();
}

/// For orient(a, b, c, d) above zero: above zero when e is inside their sphere, zero
/// when it is on it.
inline double inSphere(V3 a, V3 b, V3 c, V3 d, V3 e) {
    a = a - e, b = b - e, c = c - e, d = d - e;
    const double al = dot(a, a), bl = dot(b, b), cl = dot(c, c), dl = dot(d, d);
    const double det = al * dot(b, cross(c, d)) - bl * dot(a, cross(c, d)) + cl * dot(a, cross(b, d)) - dl * dot(a, cross(b, c));
    const double size = al * exact::tripleSize(b, c, d) + bl * exact::tripleSize(a, c, d) + cl * exact::tripleSize(a, b, d) + dl * exact::tripleSize(a, b, c);
    if (std::fabs(det) > 2e-15 * size) return det;
    using namespace exact;
    const auto one = plus(product(triple(b, c, d), square(a)), product(triple(a, c, d), square(b)), -1);
    const auto two = plus(product(triple(a, b, d), square(c)), product(triple(a, b, c), square(d)), -1);
    return plus(one, two).sign();
}

/// Which way a, b, c turn as seen along an axis (0 x, 1 y, 2 z).
inline double turn(V3 a, V3 b, V3 c, int axis) {
    const V3 u = b - a, v = c - a;
    if (axis == 0) return exact::minor(u.y, v.z, u.z, v.y).sign();
    if (axis == 1) return exact::minor(u.z, v.x, u.x, v.z).sign();
    return exact::minor(u.x, v.y, u.y, v.x).sign();
}

}  // namespace bromesh::volume
