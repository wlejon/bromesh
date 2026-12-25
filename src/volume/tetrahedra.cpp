#include "bromesh/volume/tetrahedra.h"

#include "improve.h"
#include "tet_input.h"

#include <algorithm>
#include <cstdio>
#include <stdexcept>
#include <unordered_map>

namespace bromesh {

using namespace volume;

namespace {

size_t u(int i) { return static_cast<size_t>(i); }
[[noreturn]] void refuse(const std::string& why) { throw std::runtime_error("tetrahedra: " + why); }

/// Points are put where the surface, its creases or a tetrahedron ask for one: on
/// creases first, on the surface next, inside last. A point that would crowd a piece
/// of crease gives way to one in the middle of that piece.
class Mesher {
public:
    Mesher(const Input& in, double size, double error, size_t most) : in_(in), size_(size), error_(error), least_(size / 200), most_(most), surface_(in.p, in.t) {
        kind_.assign(4, Kind::Inner);
        given_.assign(4, -1);
        depth_.clear();
        for (int v = 0; v < 4; ++v) depth_.push_back(surface_.nearest(d_.at(v)).d);
    }

    void run() {
        start();
        settle();
        for (int round = 0;; ++round) {
            if (!repair()) break;
            if (round == 20) break;
            settle();
        }
        mend();
        check();
    }

    Body body(std::vector<int>& given) const {
        Body out;
        std::vector<int> as(d_.p.size(), -1), to(d_.cells.size(), -1);
        for (size_t c = 0; c < d_.cells.size(); ++c) {
            const Cell& t = d_.cells[c];
            if (!t.alive || !t.inside) continue;
            to[c] = static_cast<int>(out.cells.size());
            Cell m = t;
            for (int& v : m.v) {
                if (as[u(v)] < 0) {
                    as[u(v)] = static_cast<int>(out.p.size());
                    out.p.push_back(d_.at(v)), out.kind.push_back(kind_[u(v)]), given.push_back(given_[u(v)]);
                }
                v = as[u(v)];
            }
            out.cells.push_back(m);
        }
        for (Cell& c : out.cells)
            for (size_t i = 0; i < 4; ++i) {
                c.n[i] = c.n[i] < 0 ? -1 : to[u(c.n[i])];
                if (c.n[i] < 0)
                    for (const int k : kFace[i])
                        if (Kind& at = out.kind[u(c.v[u(k)])]; at == Kind::Inner) at = Kind::Face;
            }
        return out;
    }

private:
    struct Segment {
        int a, b, chain;
        double from, to;
        bool alive = true;
    };
    struct Job {
        int cell;
        std::array<int, 4> v;
    };

    // ── points ──────────────────────────────────────────────────────

    /// Puts a point where the last find() was.
    int put(V3 q, Kind kind, int given = -1) {
        if (d_.p.size() - 4 >= most_) refuse("more than " + std::to_string(most_) + " points are needed: ask for a larger `size` or `error`, or raise `most`");
        const int v = d_.add(q);
        kind_.push_back(kind), given_.push_back(given);
        depth_.push_back(kind == Kind::Inner ? surface_.nearest(q).d : 0);
        last_ = d_.fresh.front();
        for (const int c : d_.fresh) label(c);
        for (const int c : d_.fresh) {
            faces_.push_back({c, d_.cell(c).v});
            if (d_.cell(c).inside) cells_.push_back({c, d_.cell(c).v});
        }
        return v;
    }
    void label(int c) {
        Cell& t = d_.cell(c);
        const V3 g = middle(t.v);
        for (const int v : t.v)
            if (std::fabs(depth_[u(v)]) > apart(d_.at(v), g)) {  // nothing of the surface is between
                t.inside = depth_[u(v)] < 0;
                return;
            }
        t.inside = surface_.nearest(g).d < -1e-9;
    }
    V3 middle(const std::array<int, 4>& v) const { return (d_.at(v[0]) + d_.at(v[1]) + d_.at(v[2]) + d_.at(v[3])) * 0.25; }
    double room(V3 q) const {  // to the nearest point there is, after find()
        double r = INFINITY;
        for (const int c : d_.cavity)
            for (const int v : d_.cell(c).v) r = std::min(r, apart(d_.at(v), q));
        return r;
    }

    /// Whether anything came of it: the point itself, or pieces of crease cut in its place.
    bool offer(V3 q, Kind kind, double limit, int from, int given = -1) {
        q = snap(q);
        if (d_.find(q, from) >= 0 || room(q) < limit) return false;
        std::vector<int> crowded = touched();
        std::erase_if(crowded, [&](int s) { return !crowds(q, segments_[u(s)]); });
        if (!crowded.empty()) {
            bool any = false;
            for (const int s : crowded) any |= cut(s, limit);
            return any;
        }
        const std::vector<int> near = touched();
        put(q, kind, given);
        open_.insert(open_.end(), near.begin(), near.end());
        return true;
    }

    // ── creases ─────────────────────────────────────────────────────

    bool crowds(V3 q, const Segment& s) const { return dot(d_.at(s.a) - q, d_.at(s.b) - q) < -1e-14; }
    /// The pieces of crease that are edges of the cavity.
    std::vector<int> touched() const {
        std::vector<int> out;
        for (const int c : d_.cavity) {
            const auto& v = d_.cell(c).v;
            for (size_t i = 0; i < 4; ++i)
                for (size_t k = i + 1; k < 4; ++k) {
                    if (kind_[u(v[i])] < Kind::Ridge || kind_[u(v[k])] < Kind::Ridge) continue;
                    if (const auto it = segmentOf_.find(Delaunay3::key(v[i], v[k])); it != segmentOf_.end()) out.push_back(it->second);
                }
        }
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        return out;
    }
    void addSegment(int a, int b, int chain, double from, double to) {
        if (a == b) return;
        const auto s = static_cast<int>(segments_.size());
        segments_.push_back({a, b, chain, from, to});
        segmentOf_[Delaunay3::key(a, b)] = s;
        open_.push_back(s);
    }
    double place(const Segment& s) const {
        const Chain& c = in_.chains[u(s.chain)];
        double where = 0;
        if (c.bend(s.from, s.to, where) > error_ / 2) return where;
        const double l = s.to - s.from;
        // About a corner all creases are cut at the same distances, so that none crowds another for ever.
        const double shell = std::exp2(std::round(std::log2(l / 2)));
        if (kind_[u(s.a)] == Kind::Corner) return s.from + shell;
        if (kind_[u(s.b)] == Kind::Corner) return s.to - shell;
        return s.from + l / 2;
    }
    bool cut(int which, double limit) {
        const Segment s = segments_[u(which)];
        if (!s.alive) return false;
        const double at = place(s);
        if (std::min(at - s.from, s.to - at) < std::max(limit * 0.7, least_)) return false;
        const V3 q = in_.chains[u(s.chain)].at(at);
        int v = d_.find(q, d_.cellOf(s.a));
        if (v == s.a || v == s.b) return false;
        std::vector<int> near;
        if (v < 0) {
            near = touched();
            v = put(q, Kind::Ridge);
        } else if (kind_[u(v)] < Kind::Ridge) {
            kind_[u(v)] = Kind::Ridge;
        }
        segments_[u(which)].alive = false;
        segmentOf_.erase(Delaunay3::key(s.a, s.b));
        addSegment(s.a, v, s.chain, s.from, at);
        addSegment(v, s.b, s.chain, at, s.to);
        open_.insert(open_.end(), near.begin(), near.end());
        return true;
    }
    void examineSegment(int which) {
        const Segment s = segments_[u(which)];
        if (!s.alive) return;
        double where = 0;
        bool bad = s.to - s.from > size_ || in_.chains[u(s.chain)].bend(s.from, s.to, where) > error_ / 2;
        if (!bad) {
            bool there = false;
            d_.star(s.a, star_);
            for (const int c : star_) {
                const auto& v = d_.cell(c).v;
                if (std::find(v.begin(), v.end(), s.b) == v.end()) continue;
                there = true;
                for (const int o : v)
                    if (o != s.a && o != s.b && crowds(d_.at(o), s)) bad = true;
            }
            bad |= !there;
        }
        if (bad) cut(which, 0);
    }

    // ── the surface ─────────────────────────────────────────────────

    /// The point about which three others lie, in their plane.
    static V3 centre(V3 a, V3 b, V3 c) {
        const V3 v = b - a, w = c - a, n = cross(v, w);
        return a + (cross(n, v) * dot(w, w) + cross(w, n) * dot(v, v)) * (1 / (2 * dot(n, n)));
    }
    /// True when something was done about the face across from corner i of a cell.
    bool examineFace(int c, int i) {
        const Cell t = d_.cell(c);
        const int n = t.n[u(i)];
        if (n < 0 || d_.cell(n).inside == t.inside) return false;
        const int v[3] = {t.v[u(kFace[i][0])], t.v[u(kFace[i][1])], t.v[u(kFace[i][2])]};
        for (const int o : v)
            if (kind_[u(o)] == Kind::Inner && -depth_[u(o)] > error_ / 2)
                if (offer(surface_.nearest(d_.at(o)).at, Kind::Face, least_, c)) return true;
        const V3 p = d_.at(v[0]), q = d_.at(v[1]), r = d_.at(v[2]), g = (p + q + r) * (1.0 / 3), m = centre(p, q, r);
        const double sides[3] = {apart(p, q), apart(q, r), apart(r, p)};
        const double shortest = std::min({sides[0], sides[1], sides[2]}), longest = std::max({sides[0], sides[1], sides[2]}), radius = apart(m, p);
        const bool thin = !(radius < 1.2 * shortest);
        const auto near = surface_.nearest(g);
        const bool off = std::fabs(near.d) > error_, large = longest > 1.3 * size_ || (!thin && radius > 0.72 * size_);
        if (!thin && !off && !large) return false;
        std::vector<V3> to;
        if (std::isfinite(radius) && radius < 4) {
            V3 hit;
            if (surface_.along(m, unit(cross(q - p, r - p)), std::max(radius, 4 * error_), hit)) to.push_back(hit);
            else to.push_back(surface_.nearest(m).at);
        }
        to.push_back(near.at);
        to.push_back(surface_.nearest((sides[0] == longest ? p + q : sides[1] == longest ? q + r : r + p) * 0.5).at);
        if (!off && !large) return offer(to.front(), Kind::Face, std::max(least_, shortest), c);
        const double wide = std::min(radius, longest) * 0.35;
        // (Nearer than its own shortest side only where the surface is missed: a smaller side makes smaller ones all about it.)
        for (const double limit : {std::max(least_, wide), off ? least_ : std::max(least_, std::min(wide, shortest))})
            for (const V3 x : to)
                if (offer(x, Kind::Face, limit, c)) return true;
        return false;
    }

    // ── inside ──────────────────────────────────────────────────────

    bool examineCell(int c) {
        const Cell t = d_.cell(c);
        const V3 a = d_.at(t.v[0]), b = d_.at(t.v[1]) - a, e = d_.at(t.v[2]) - a, f = d_.at(t.v[3]) - a;
        const double det = 2 * dot(b, cross(e, f));
        const V3 o = (cross(e, f) * dot(b, b) + cross(f, b) * dot(e, e) + cross(b, e) * dot(f, f)) * (1 / det);
        const double radius = length(o);
        if (!std::isfinite(radius)) return false;
        const double shortest = std::min({length(b), length(e), length(f), length(b - e), length(e - f), length(f - b)});
        const bool large = radius > 0.75 * size_;
        if (!large && radius <= 2 * shortest) return false;
        const V3 q = a + o;
        const double limit = std::max(least_, large ? std::min(radius, size_) * 0.5 : shortest);
        const auto near = surface_.nearest(q);
        if (near.d < -0.3 * std::min(radius, size_)) return offer(q, Kind::Inner, limit, c);
        if (near.d <= 0.3 * radius) return offer(near.at, Kind::Face, limit, c);
        const V3 g = middle(t.v);
        V3 hit;
        if (!surface_.along((g + q) * 0.5, unit(q - g), apart(g, q) * 0.5, hit)) return false;
        return offer(hit, Kind::Face, limit, c);
    }

    // ── all of it ───────────────────────────────────────────────────

    void start() {
        std::vector<int> corner;
        for (const int v : in_.corners) {
            const int at = d_.find(in_.p[u(v)], last_);
            corner.push_back(at >= 0 ? at : put(in_.p[u(v)], Kind::Corner, in_.given[u(v)]));
        }
        for (size_t k = 0; k < in_.chains.size(); ++k) {
            const Chain& c = in_.chains[k];
            const double all = c.s.back();
            std::vector<double> stops{0};
            const auto divide = [&](const auto& self, double from, double to, int deep) -> void {
                double where = 0;
                const bool bent = c.bend(from, to, where) > error_ / 2;
                if (deep < 40 && (bent || to - from > size_)) {
                    const double at = bent ? where : (from + to) / 2;
                    self(self, from, at, deep + 1), self(self, at, to, deep + 1);
                    return;
                }
                stops.push_back(to);
            };
            if (c.a >= 0) divide(divide, 0, all, 0);
            else
                for (int q = 0; q < 4; ++q) divide(divide, all * q / 4, q == 3 ? all : all * (q + 1) / 4, 0);
            int before = -1, first = -1;
            for (size_t i = 0; i < stops.size(); ++i) {
                int v = 0;
                if (c.a >= 0 && i == 0) v = corner[u(c.a)];
                else if (c.b >= 0 && i + 1 == stops.size()) v = corner[u(c.b)];
                else if (i + 1 == stops.size()) v = first;
                else if (const V3 q = c.at(stops[i]); (v = d_.find(q, last_)) < 0) v = put(q, Kind::Ridge);
                if (i) addSegment(before, v, static_cast<int>(k), stops[i - 1], stops[i]);
                else first = v;
                before = v;
            }
        }
        // Some of the given points, so that no part of the surface is overlooked.
        for (size_t v = 0; v < in_.p.size(); ++v)
            if (!in_.onRidge[v]) offer(in_.p[v], Kind::Face, size_ * 0.7, last_, in_.given[v]);
    }

    bool still(const Job& j) const { return d_.cell(j.cell).alive && d_.cell(j.cell).v == j.v; }
    void settle() {
        for (;;) {
            if (!open_.empty()) {
                const int s = open_.back();
                open_.pop_back();
                examineSegment(s);
            } else if (!faces_.empty()) {
                const Job j = faces_.back();
                faces_.pop_back();
                for (int i = 0; i < 4 && still(j); ++i)
                    if (examineFace(j.cell, i)) {
                        if (still(j)) faces_.push_back(j);
                        break;
                    }
            } else if (next_ < cells_.size()) {
                const Job j = cells_[next_++];
                if (still(j) && examineCell(j.cell) && still(j)) cells_.push_back(j);
                if (next_ > 100000 && next_ * 2 > cells_.size()) cells_.erase(cells_.begin(), cells_.begin() + static_cast<std::ptrdiff_t>(next_)), next_ = 0;
            } else {
                return;
            }
        }
    }

    std::vector<Triangle> skin() const {
        std::vector<Triangle> out;
        for (const Cell& c : d_.cells) {
            if (!c.alive || !c.inside) continue;
            for (size_t i = 0; i < 4; ++i)
                if (c.n[i] < 0 || !d_.cell(c.n[i]).inside) out.push_back({c.v[u(kFace[i][0])], c.v[u(kFace[i][2])], c.v[u(kFace[i][1])]});
        }
        return out;
    }

    /// Where the skin of the tetrahedra is not the surface, more points. False when none were put.
    bool repair() {
        const std::vector<Triangle> skin = this->skin();
        const SurfaceTree tree(d_.p, skin);
        std::vector<std::pair<V3, int>> to;
        const auto miss = [&](V3 q, int given) {
            if (std::fabs(tree.nearest(q).d) > error_) to.push_back({q, given});
        };
        for (size_t v = 0; v < in_.p.size(); ++v) miss(in_.p[v], in_.given[v]);
        for (const Triangle& t : in_.t) miss((in_.p[u(t[0])] + in_.p[u(t[1])] + in_.p[u(t[2])]) * (1.0 / 3), -1);
        std::unordered_map<uint64_t, int> count;
        for (const Triangle& t : skin)
            for (size_t k = 0; k < 3; ++k) ++count[Delaunay3::key(t[k], t[(k + 1) % 3])];
        bool any = false;
        // Where it meets itself in an edge a point may help; mend() sees to what is left.
        for (const auto& [key, n] : count) {
            const V3 a = d_.at(static_cast<int>(key >> 32)), b = d_.at(static_cast<int>(key & 0xffffffffu));
            if (n != 2) any |= offer(surface_.nearest((a + b) * 0.5).at, Kind::Face, std::max(least_, 0.3 * apart(a, b)), last_);
        }
        for (const auto& [q, given] : to) any |= offer(q, Kind::Face, least_, last_, given);
        for (const Segment& s : std::vector<Segment>(segments_))
            if (s.alive && !count.contains(Delaunay3::key(s.a, s.b)))
                if (const auto it = segmentOf_.find(Delaunay3::key(s.a, s.b)); it != segmentOf_.end()) any |= cut(it->second, 0);
        return any;
    }

    /// The cells about a point in parts that hang together by faces, each all inside or all outside.
    std::vector<std::vector<int>> partsAbout(int v) {
        d_.star(v, star_);
        std::vector<int> left = star_;
        std::vector<std::vector<int>> parts;
        while (!left.empty()) {
            auto& part = parts.emplace_back(1, left.back());
            left.pop_back();
            for (size_t k = 0; k < part.size(); ++k) {
                const Cell& c = d_.cell(part[k]);
                for (size_t i = 0; i < 4; ++i) {
                    if (c.v[i] == v || c.n[i] < 0 || d_.cell(c.n[i]).inside != c.inside) continue;
                    if (const auto it = std::find(left.begin(), left.end(), c.n[i]); it != left.end()) part.push_back(*it), left.erase(it);
                }
            }
        }
        return parts;
    }
    /// Whether both inside and outside are found about an edge.
    bool divides(int a, int b) {
        bool in = false, out = false;
        d_.star(a, star_);
        for (const int c : star_)
            if (const Cell& t = d_.cell(c); std::find(t.v.begin(), t.v.end(), b) != t.v.end()) (t.inside ? in : out) = true;
        return in && out;
    }
    /// Cells taken in or left out, unless a crease would be lost by it.
    bool turn(const std::vector<int>& part, std::unordered_map<int, int>& turned) {
        for (const int c : part) {
            const Cell& t = d_.cell(c);
            if (*std::min_element(t.v.begin(), t.v.end()) < 4) return false;
            if (const auto it = turned.find(c); it != turned.end() && it->second >= 2) return false;
        }
        for (const int c : part) d_.cell(c).inside = !d_.cell(c).inside;
        for (const int c : part) {
            const std::array<int, 4> v = d_.cell(c).v;
            for (size_t i = 0; i < 4; ++i)
                for (size_t k = i + 1; k < 4; ++k)
                    if (segmentOf_.contains(Delaunay3::key(v[i], v[k])) && !divides(v[i], v[k])) {
                        for (const int o : part) d_.cell(o).inside = !d_.cell(o).inside;
                        return false;
                    }
        }
        for (const int c : part) ++turned[c];
        return true;
    }
    /// About a point of a sound surface there is one part inside and one outside. Where
    /// there are more, the tetrahedra meet in an edge or a point only, and the part that
    /// lies nearest to the surface changes sides: such are the flat ones upon it.
    void mend() {
        std::vector<int> open;
        std::vector<uint8_t> waits(d_.p.size(), 0);
        const auto look = [&](int v) {
            if (v >= 4 && !waits[u(v)]) waits[u(v)] = 1, open.push_back(v);
        };
        for (const Triangle& t : skin())
            for (const int v : t) look(v);
        std::unordered_map<int, int> turned;
        while (!open.empty()) {
            const int v = open.back();
            open.pop_back();
            waits[u(v)] = 0;
            const std::vector<std::vector<int>> parts = partsAbout(v);
            if (parts.size() <= 2) continue;
            std::vector<std::pair<double, size_t>> order;
            for (size_t k = 0; k < parts.size(); ++k) {
                double far = 0;
                for (const int c : parts[k]) far = std::max(far, std::fabs(surface_.nearest(middle(d_.cell(c).v)).d));
                order.push_back({far, k});
            }
            std::sort(order.begin(), order.end());
            for (const auto& [far, k] : order) {
                if (!turn(parts[k], turned)) continue;
                for (const int c : parts[k])
                    for (const int w : d_.cell(c).v) look(w);
                break;
            }
        }
    }

    void check() const {
        const std::string advice = "; a smaller `size` or `error` may do it";
        const std::vector<Triangle> skin = this->skin();
        if (skin.empty()) refuse("nothing of the inside was found" + advice);
        std::unordered_map<uint64_t, int> count;
        std::vector<uint8_t> used(d_.p.size(), 0);
        for (const Triangle& t : skin)
            for (size_t k = 0; k < 3; ++k) ++count[Delaunay3::key(t[k], t[(k + 1) % 3])], used[u(t[k])] = 1;
        for (const auto& [key, n] : count)
            if (n != 2) refuse("the tetrahedra meet along an edge only, near " + in_.where(d_.at(static_cast<int>(key >> 32))) + advice);
        for (int v = 0; v < 4; ++v)
            if (used[u(v)]) refuse("the inside is not closed off from the outside" + advice);
        for (const Segment& s : segments_)
            if (s.alive && !count.contains(Delaunay3::key(s.a, s.b))) refuse("the crease near " + in_.where(d_.at(s.a)) + " could not be kept" + advice);
        const long euler = static_cast<long>(std::count(used.begin(), used.end(), 1)) - static_cast<long>(skin.size() / 2);
        if (euler != in_.euler) refuse("the surface of the tetrahedra has other holes or parts than the one given" + advice);
    }

    const Input& in_;
    double size_, error_, least_;
    size_t most_;
    SurfaceTree surface_;
    Delaunay3 d_;
    std::vector<Kind> kind_;
    std::vector<int> given_;      // which given point each is, or -1
    std::vector<double> depth_;   // to the surface, below zero inside
    std::vector<Segment> segments_;
    std::unordered_map<uint64_t, int> segmentOf_;
    std::vector<int> open_, star_;  // segments to look at
    std::vector<Job> faces_, cells_;
    size_t next_ = 0;
    int last_ = 0;
};

void measure(TetMesh& out) {
    const auto at = [&](uint32_t v) { return V3{out.positions[size_t{3} * v], out.positions[size_t{3} * v + 1], out.positions[size_t{3} * v + 2]}; };
    out.smallestDihedral = 180, out.largestDihedral = 0;
    for (size_t c = 0; c + 3 < out.tetrahedra.size(); c += 4) {
        V3 p[4], n[4];
        for (size_t k = 0; k < 4; ++k) p[k] = at(out.tetrahedra[c + k]);
        const double volume = dot(p[1] - p[0], cross(p[2] - p[0], p[3] - p[0])) / 6;
        if (!(volume > 0)) refuse("a tetrahedron came out without a volume; a smaller `size` or `error` may avoid it");
        out.volume += volume;
        for (int i = 0; i < 4; ++i) n[i] = unit(cross(p[kFace[i][1]] - p[kFace[i][0]], p[kFace[i][2]] - p[kFace[i][0]]));
        double least = 180;
        for (int i = 0; i < 4; ++i)
            for (int k = i + 1; k < 4; ++k) {
                const double angle = std::acos(std::clamp(-dot(n[i], n[k]), -1.0, 1.0)) * 180 / 3.14159265358979323846;
                least = std::min(least, angle), out.largestDihedral = std::max(out.largestDihedral, angle);
            }
        out.smallestDihedral = std::min(out.smallestDihedral, least);
        if (least < 10) ++out.poor;
    }
}

}  // namespace

TetMesh tetrahedralize(const double* positions, size_t vertices, const uint32_t* indices, size_t triangles, const TetOptions& options) {
    if (!(options.size >= 0) || !(options.error >= 0) || !std::isfinite(options.size) || !std::isfinite(options.error)) refuse("`size` and `error` are lengths");
    if (!(options.crease >= 15 && options.crease <= 180)) refuse("`crease` is an angle from 15 to 180 degrees");
    if (!(options.weld >= 0)) refuse("`weld` is a length");
    const Input in = readSurface(positions, vertices, indices, triangles, options.crease, options.weld);
    const double size = options.size > 0 ? std::min(options.size * in.scale, 1.0) : 1.0 / 12;
    const double error = options.error > 0 ? std::min(options.error * in.scale, 0.1) : 1.0 / 500;
    if (size < 1e-4 || error < 1e-7) refuse("`size` is under 1/10000 of the body, or `error` under 1e-7 of it");

    std::vector<int> given;
    Body body;
    {
        Mesher mesher(in, size, error, options.most);
        mesher.run();
        body = mesher.body(given);
    }
    const SurfaceTree given3(in.p, in.t);
    improve(body, given3, error);

    TetMesh out;
    std::vector<int> as(body.p.size(), -1);
    std::vector<V3> p;
    std::vector<Triangle> skin;
    for (const Cell& c : body.cells) {
        for (const int v : c.v) {
            if (as[u(v)] < 0) {
                as[u(v)] = static_cast<int>(p.size());
                p.push_back(body.p[u(v)]);
                if (const int g = given[u(v)]; g >= 0) out.positions.insert(out.positions.end(), positions + size_t{3} * u(g), positions + size_t{3} * u(g) + 3);
                else {
                    const V3 q = in.back(body.p[u(v)]);
                    out.positions.insert(out.positions.end(), {q.x, q.y, q.z});
                }
            }
            out.tetrahedra.push_back(static_cast<uint32_t>(as[u(v)]));
        }
        for (size_t i = 0; i < 4; ++i)
            if (c.n[i] < 0) skin.push_back({as[u(c.v[u(kFace[i][0])])], as[u(c.v[u(kFace[i][2])])], as[u(c.v[u(kFace[i][1])])]});
    }
    const SurfaceTree made(p, skin);
    double worst = 0;
    for (const Triangle& t : skin) {
        const auto near = given3.nearest((p[u(t[0])] + p[u(t[1])] + p[u(t[2])]) * (1.0 / 3));
        worst = std::max(worst, std::fabs(near.d));
        for (const int v : t) out.triangles.push_back(static_cast<uint32_t>(v));
        out.source.push_back(in.source[u(near.triangle)]);
    }
    for (const V3 q : in.p) worst = std::max(worst, std::fabs(made.nearest(q).d));
    for (const Triangle& t : in.t) worst = std::max(worst, std::fabs(made.nearest((in.p[u(t[0])] + in.p[u(t[1])] + in.p[u(t[2])]) * (1.0 / 3)).d));
    out.error = worst / in.scale;
    if (worst > 2 * error) {
        char text[160];
        std::snprintf(text, sizeof text, "the surface was met within %.3g only, not %.3g; a smaller `size` may do it", out.error, error / in.scale);
        refuse(text);
    }
    measure(out);
    const double scale3 = in.scale * in.scale * in.scale;
    if (std::fabs(out.volume * scale3 - in.volume) > 3 * error * in.area + 1e-6 * in.volume) refuse("the tetrahedra do not fill what the surface encloses; a smaller `size` or `error` may do it");
    return out;
}

}  // namespace bromesh
