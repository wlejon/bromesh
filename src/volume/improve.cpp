#include "improve.h"

#include <algorithm>
#include <cmath>

namespace bromesh::volume {

double shape(V3 a, V3 b, V3 c, V3 d) {
    const V3 u = b - a, v = c - a, w = d - a;
    const double s = (dot(u, u) + dot(v, v) + dot(w, w) + dot(c - b, c - b) + dot(d - b, d - b) + dot(d - c, d - c)) / 6;
    return s > 0 ? std::sqrt(2.0) * dot(u, cross(v, w)) / (s * std::sqrt(s)) : 0;
}

namespace {

size_t u(int i) { return static_cast<size_t>(i); }

class Improver {
public:
    Improver(Body& b, const SurfaceTree& given, double error) : B(b), given_(given), error_(error) {}

    void run() {
        for (int round = 0; round < 8; ++round) {
            size_t done = 0;
            const auto count = static_cast<int>(B.cells.size());
            for (int c = 0; c < count; ++c) {
                if (!B.cells[u(c)].alive || worth(c) > 0.3) continue;
                if (dropFlat(c) || turnFaces(c) || turnEdges(c)) ++done;
            }
            done += movePoints();
            if (!done) break;
        }
        std::vector<Cell> kept;
        for (const Cell& c : B.cells)
            if (c.alive) kept.push_back(c);
        B.cells = std::move(kept);  // (whose neighbours are no longer meant)
    }

private:
    V3 at(int v) const { return B.p[u(v)]; }
    double worth(const std::array<int, 4>& v) const { return shape(at(v[0]), at(v[1]), at(v[2]), at(v[3])); }
    double worth(int c) const { return worth(B.cells[u(c)].v); }
    bool sound(const std::array<int, 4>& v) const { return orient(at(v[0]), at(v[1]), at(v[2]), at(v[3])) > 0; }
    static std::array<int, 3> faceOf(const Cell& c, int i) {
        std::array<int, 3> f{c.v[u(kFace[i][0])], c.v[u(kFace[i][1])], c.v[u(kFace[i][2])]};
        std::sort(f.begin(), f.end());
        return f;
    }

    /// Puts `made` where `old` are. Faces between them and to the rest are joined again.
    void replace(const std::vector<int>& old, const std::vector<std::array<int, 4>>& made) {
        struct Side {
            std::array<int, 3> f;
            int cell, face;
        };
        std::vector<Side> open;
        const auto gone = [&](int c) { return std::find(old.begin(), old.end(), c) != old.end(); };
        for (const int c : old)
            for (int i = 0; i < 4; ++i) {
                const int n = B.cells[u(c)].n[u(i)];
                if (n >= 0 && gone(n)) continue;
                int back = -1;
                if (n >= 0)
                    for (int k = 0; k < 4; ++k)
                        if (B.cells[u(n)].n[u(k)] == c) back = k;
                open.push_back({faceOf(B.cells[u(c)], i), n, back});
            }
        for (const int c : old) B.cells[u(c)].alive = false;
        for (size_t m = 0; m < made.size(); ++m) {
            int c = 0;
            if (m < old.size()) c = old[m];
            else c = static_cast<int>(B.cells.size()), B.cells.emplace_back();
            Cell& t = B.cells[u(c)];
            t = Cell{};
            t.alive = t.inside = true;
            t.v = made[m];
            for (int i = 0; i < 4; ++i) {
                const std::array<int, 3> f = faceOf(B.cells[u(c)], i);
                const auto it = std::find_if(open.begin(), open.end(), [&](const Side& s) { return s.f == f; });
                if (it == open.end()) {
                    open.push_back({f, c, i});
                    continue;
                }
                B.cells[u(c)].n[u(i)] = it->cell;
                if (it->cell >= 0) B.cells[u(it->cell)].n[u(it->face)] = c;
                open.erase(it);
            }
        }
    }

    /// Two over one face become three about the line between their tips.
    bool turnFaces(int c) {
        for (int i = 0; i < 4; ++i) {
            const Cell s = B.cells[u(c)];
            const int n = s.n[u(i)];
            if (n < 0) continue;
            const int a = s.v[u(kFace[i][0])], b = s.v[u(kFace[i][1])], d = s.v[u(kFace[i][2])], top = s.v[u(i)];
            int low = -1;
            for (int k = 0; k < 4; ++k)
                if (B.cells[u(n)].n[u(k)] == c) low = B.cells[u(n)].v[u(k)];
            const std::vector<std::array<int, 4>> made{{a, b, low, top}, {b, d, low, top}, {d, a, low, top}};
            if (!better(made, std::min(worth(c), worth(n)))) continue;
            replace({c, n}, made);
            return true;
        }
        return false;
    }

    /// The cells about an edge; false when it lies on the surface.
    bool about(int c, int a, int b, std::vector<int>& ring) const {
        ring.assign(1, c);
        int from = -1, now = c;
        for (int guard = 0; guard < 200; ++guard) {
            int next = -1;
            for (int i = 0; i < 4; ++i) {
                const Cell& t = B.cells[u(now)];
                if (t.v[u(i)] == a || t.v[u(i)] == b) continue;
                if (t.n[u(i)] < 0) return false;
                if (t.n[u(i)] != from && next < 0) next = t.n[u(i)];
            }
            if (next < 0) return false;
            if (next == c) return true;
            from = now, now = next;
            ring.push_back(now);
        }
        return false;
    }
    /// Three about an edge become two.
    bool turnEdges(int c) {
        std::vector<int> ring;
        for (int i = 0; i < 4; ++i)
            for (int k = i + 1; k < 4; ++k) {
                const int a = B.cells[u(c)].v[u(i)], b = B.cells[u(c)].v[u(k)];
                if (!about(c, a, b, ring) || ring.size() != 3) continue;
                std::vector<int> round;
                double worst = 1;
                for (const int r : ring) {
                    worst = std::min(worst, worth(r));
                    for (const int v : B.cells[u(r)].v)
                        if (v != a && v != b && std::find(round.begin(), round.end(), v) == round.end()) round.push_back(v);
                }
                if (round.size() != 3) continue;
                if (orient(at(round[0]), at(round[1]), at(round[2]), at(a)) < 0) std::swap(round[1], round[2]);
                const std::vector<std::array<int, 4>> made{{round[0], round[1], round[2], a}, {round[0], round[2], round[1], b}};
                if (!better(made, worst)) continue;
                replace(ring, made);
                return true;
            }
        return false;
    }
    bool better(const std::vector<std::array<int, 4>>& made, double than) const {
        for (const auto& m : made)
            if (!(worth(m) > than * 1.01 + 1e-6) || !sound(m)) return false;
        return true;
    }

    /// One with two faces on the surface that bend little, whose other two do as well for it.
    bool dropFlat(int c) {
        const Cell t = B.cells[u(c)];
        if (worth(c) > 0.1) return false;
        int out[4], count = 0;
        for (int i = 0; i < 4; ++i)
            if (t.n[u(i)] < 0) out[count++] = i;
        if (count != 2) return false;
        for (const int v : t.v)
            if (B.kind[u(v)] == Kind::Inner) return false;
        // The surface's faces are across from out[0] and out[1]; what comes up is the edge between those two.
        const V3 p = at(t.v[u(out[0])]), q = at(t.v[u(out[1])]);
        int rest[2], k = 0;
        for (int i = 0; i < 4; ++i)
            if (i != out[0] && i != out[1]) rest[k++] = t.v[u(i)];
        const V3 r = at(rest[0]), s = at(rest[1]);
        const V3 n1 = unit(cross(s - r, p - r)), n2 = unit(cross(q - r, s - r));
        const auto onRidge = [&](int v) { return B.kind[u(v)] == Kind::Ridge || B.kind[u(v)] == Kind::Corner; };
        if (dot(n1, n2) < (onRidge(rest[0]) && onRidge(rest[1]) ? 0.98 : 0.85)) return false;  // a ridge may run between them
        if (orient(r, s, p, q) != 0)
            for (const V3 m : {(p + q) * 0.5, (p + q + r) * (1.0 / 3), (p + q + s) * (1.0 / 3)})
                if (std::fabs(given_.nearest(m).d) > error_) return false;
        std::vector<int> ring;
        if (!about(c, t.v[u(out[0])], t.v[u(out[1])], ring)) return false;  // that edge is on the surface already
        for (const int i : {0, 1, 2, 3})
            if (const int n = t.n[u(i)]; n >= 0)
                for (int& back : B.cells[u(n)].n)
                    if (back == c) back = -1;
        B.cells[u(c)].alive = false;
        return true;
    }

    size_t movePoints() {
        std::vector<std::vector<int>> about(B.p.size());
        std::vector<uint8_t> poor(B.p.size(), 0);
        for (size_t c = 0; c < B.cells.size(); ++c) {
            if (!B.cells[c].alive) continue;
            const bool bad = worth(static_cast<int>(c)) < 0.35;
            for (const int v : B.cells[c].v) {
                about[u(v)].push_back(static_cast<int>(c));
                if (bad) poor[u(v)] = 1;
            }
        }
        size_t moved = 0;
        for (size_t v = 0; v < B.p.size(); ++v) {
            if (!poor[v] || B.kind[v] != Kind::Inner || about[v].empty()) continue;
            const auto worst = [&] {
                double w = 1;
                for (const int c : about[v]) w = std::min(w, worth(c));
                return w;
            };
            const V3 start = B.p[v];
            V3 middle{}, best = start;
            double weight = 0, reach = INFINITY;
            for (const int c : about[v])
                for (const int o : B.cells[u(c)].v)
                    if (o != static_cast<int>(v)) middle = middle + at(o), weight += 1, reach = std::min(reach, apart(at(o), start));
            const double before = worst();
            double now = before;
            const auto offer = [&](V3 q) {
                B.p[v] = snap(q);
                if (const double w = worst(); w > now) now = w, best = B.p[v];
                B.p[v] = best;
            };
            offer(middle * (1 / weight));
            static constexpr double kWay[14][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}, {.577, .577, .577}, {-.577, .577, .577}, {.577, -.577, .577}, {.577, .577, -.577}, {-.577, -.577, .577}, {-.577, .577, -.577}, {.577, -.577, -.577}, {-.577, -.577, -.577}};
            for (double step = reach * 0.3; step > reach * 0.02; step /= 2)
                for (const auto& w : kWay) offer(best + V3{w[0], w[1], w[2]} * step);
            bool good = now > before * 1.01 + 1e-6;
            for (size_t k = 0; good && k < about[v].size(); ++k) good = sound(B.cells[u(about[v][k])].v);
            if (good) ++moved;
            else B.p[v] = start;
        }
        return moved;
    }

    Body& B;
    const SurfaceTree& given_;
    double error_;
};

}  // namespace

void improve(Body& body, const SurfaceTree& given, double error) { Improver(body, given, error).run(); }

}  // namespace bromesh::volume
