#include "test_framework.h"

#include "bromesh/manipulation/sweep.h"
#include "bromesh/manipulation/bezier_sweep.h"
#include "bromesh/procedural/lsystem.h"
#include "bromesh/procedural/lsystem_turtle.h"
#include "bromesh/procedural/space_colonization.h"
#include "bromesh/procedural/branches.h"
#include "bromesh/procedural/leaf_scatter.h"
#include "bromesh/procedural/obstacle_field.h"
#include "bromesh/procedural/plants.h"

#include <algorithm>
#include <cmath>
#include <random>
#include <set>

using namespace bromesh;
using namespace bromath;

TEST(sweep_straight_triangle_profile) {
    std::vector<Vec2> profile = {{1, 0}, {-0.5f, 0.866f}, {-0.5f, -0.866f}};
    std::vector<Vec3> path = {{0,0,0}, {0,1,0}, {0,2,0}, {0,3,0}};
    MeshData m = sweep(profile, path);
    ASSERT(!m.empty(), "sweep produced output");
    // 3 verts/ring * 4 rings + 2 cap centroids
    ASSERT(m.vertexCount() == 3 * 4 + 2, "expected vertex count");
    ASSERT(m.hasNormals(), "has normals");
    // Sides: 3 quads * 3 strips = 9 quads = 18 tris; caps: 3 + 3 = 6 tris.
    ASSERT(m.triangleCount() == 18 + 6, "expected triangle count");
    // No degenerate triangles.
    bool degen = false;
    for (size_t t = 0; t < m.triangleCount(); ++t) {
        uint32_t a = m.indices[t*3], b = m.indices[t*3+1], c = m.indices[t*3+2];
        if (a == b || b == c || a == c) { degen = true; break; }
    }
    ASSERT(!degen, "no degenerate triangles");
}

TEST(sweep_circular_path_no_frame_flip) {
    // Quarter circle in XZ plane.
    std::vector<Vec3> path;
    const int N = 24;
    for (int i = 0; i <= N; ++i) {
        float a = 1.5707963f * static_cast<float>(i) / static_cast<float>(N);
        path.push_back({ std::cos(a), 0.0f, std::sin(a) });
    }
    std::vector<Vec2> profile = {{0.05f, 0}, {0, 0.05f}, {-0.05f, 0}, {0, -0.05f}};
    SweepOptions opts;
    opts.capStart = false;
    opts.capEnd = false;
    MeshData m = sweep(profile, path, opts);
    ASSERT(!m.empty(), "sweep produced output");
    // Check that consecutive ring vertex offsets from path points rotate
    // smoothly (no sudden flips). The "ring centroid -> first vertex" offset
    // should make a small angle (< 60 degrees) with the previous one.
    bool flipped = false;
    Vec3 prevOffset{0,0,0};
    for (int i = 0; i <= N; ++i) {
        Vec3 ringFirst{ m.positions[i*4*3 + 0], m.positions[i*4*3 + 1], m.positions[i*4*3 + 2] };
        Vec3 off = ringFirst - path[i];
        off = vnorm(off);
        if (i > 0) {
            float c = vdot(off, prevOffset);
            if (c < 0.5f) { flipped = true; break; }
        }
        prevOffset = off;
    }
    ASSERT(!flipped, "frames do not flip along circular path");
}

TEST(lsystem_algae_fibonacci) {
    LSystem ls;
    ls.setAxiom({{'A', {}}});
    ProductionRule a;
    a.predecessor = 'A';
    a.successor = [](const std::vector<float>&) {
        return std::vector<Module>{ {'A', {}}, {'B', {}} };
    };
    ProductionRule b;
    b.predecessor = 'B';
    b.successor = [](const std::vector<float>&) {
        return std::vector<Module>{ {'A', {}} };
    };
    ls.addRule(a);
    ls.addRule(b);
    // Lengths: 1, 2, 3, 5, 8, 13 ...
    auto r5 = ls.derive(5);
    ASSERT(r5.size() == 13, "fibonacci length after 5 iterations");
    auto r6 = ls.derive(6);
    ASSERT(r6.size() == 21, "fibonacci length after 6 iterations");

    // deriveWithin: the same word under the budget, false past it.
    std::vector<Module> out;
    int passes = -1;
    ASSERT(ls.deriveWithin(6, 0, 21, out, &passes) && out.size() == 21 && passes == 6,
           "deriveWithin at exactly the budget is the derive() word");
    ASSERT(!ls.deriveWithin(6, 0, 20, out, &passes) && out.empty() && passes == 5,
           "deriveWithin one module short stops in pass 6 with an empty word");
    ASSERT(!ls.deriveWithin(0, 0, 0, out), "an axiom over the budget is refused");
}

TEST(lsystem_stochastic_determinism) {
    LSystem ls;
    ls.setAxiom({{'X', {}}});
    ProductionRule r1; r1.predecessor='X'; r1.weight=1.0f;
    r1.successor = [](const std::vector<float>&){
        return std::vector<Module>{ {'X', {}}, {'A', {}} };
    };
    ProductionRule r2; r2.predecessor='X'; r2.weight=1.0f;
    r2.successor = [](const std::vector<float>&){
        return std::vector<Module>{ {'X', {}}, {'B', {}} };
    };
    ls.addRule(r1);
    ls.addRule(r2);
    auto a = ls.derive(8, 12345);
    auto b = ls.derive(8, 12345);
    ASSERT(a.size() == b.size(), "same seed: same length");
    bool same = true;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].symbol != b[i].symbol) { same = false; break; }
    }
    ASSERT(same, "same seed: same output");
    auto c = ls.derive(8, 999);
    bool different = (c.size() != a.size());
    if (!different) {
        for (size_t i = 0; i < a.size(); ++i) {
            if (c[i].symbol != a[i].symbol) { different = true; break; }
        }
    }
    ASSERT(different, "different seeds eventually diverge");
}

TEST(lsystem_parse_modules) {
    auto m = parseModules("F(1.0)[+(25)F]F");
    ASSERT(m.size() == 6, "parsed 6 modules");
    ASSERT(m[0].symbol == 'F' && m[0].params.size() == 1, "F(1.0)");
    ASSERT(std::fabs(m[0].params[0] - 1.0f) < 1e-5f, "F param");
    ASSERT(m[1].symbol == '[', "bracket");
    ASSERT(m[2].symbol == '+' && m[2].params.size() == 1 && m[2].params[0] == 25.0f, "+(25)");
    ASSERT(m[3].symbol == 'F', "inner F");
    ASSERT(m[4].symbol == ']', "close bracket");
    ASSERT(m[5].symbol == 'F', "trailing F");
}

TEST(space_colonization_never_grows_the_same_twig_twice) {
    // Two attractors, one to each side of a tip: every child of it stands no
    // nearer to either than the tip does, unless it makes for one of them.
    SpaceColonizationOptions opts;
    opts.attractionRadius = 6.0f;
    opts.killRadius = 0.55f;
    opts.segmentLength = 0.34f;
    opts.maxIterations = 200;
    std::vector<std::vector<Vec3>> fields = {{{-2.0f, 1.0f, 0.0f}, {2.0f, 1.0f, 0.0f}}};
    for (int seed = 1; seed <= 24; ++seed) {
        std::mt19937 rng(seed);
        std::uniform_real_distribution<float> uni(-2.5f, 2.5f);
        std::vector<Vec3> ball;
        while (ball.size() < 420) {
            Vec3 p{uni(rng), uni(rng), uni(rng)};
            if (vdot(p, p) <= 6.25f) ball.push_back({p.x, p.y + 4.6f, p.z});
        }
        fields.push_back(ball);
    }
    for (const auto& attractors : fields) {
        auto segs = spaceColonize(attractors, {{0, 0, 0}}, {0, 1, 0}, opts);
        ASSERT(segs.size() > 4, "produced segments");
        size_t twice = 0;
        for (size_t i = 0; i < segs.size(); ++i) {
            for (size_t j = i + 1; j < segs.size(); ++j) {
                Vec3 d = segs[i].to - segs[j].to;
                if (vdot(d, d) < 1e-6f) ++twice;
            }
        }
        ASSERT(twice == 0, "no two twigs end in one place");
        // All that could be reached was: no attractor is left out of a killRadius.
        size_t left = 0;
        for (const Vec3& a : attractors) {
            float best = 1e9f;
            for (const auto& s : segs) { Vec3 d = a - s.to; best = std::min(best, vdot(d, d)); }
            if (best > opts.killRadius * opts.killRadius) ++left;
        }
        ASSERT(left == 0, "every attractor was reached");
    }
}

TEST(space_colonization_connectivity) {
    std::vector<Vec3> attractors;
    std::mt19937 rng(7);
    std::uniform_real_distribution<float> uni(-1.0f, 1.0f);
    for (int i = 0; i < 200; ++i) {
        attractors.push_back({ uni(rng), 1.0f + uni(rng) * 0.5f, uni(rng) });
    }
    SpaceColonizationOptions opts;
    opts.attractionRadius = 1.5f;
    opts.killRadius = 0.15f;
    opts.segmentLength = 0.12f;
    opts.maxIterations = 80;
    opts.tropism = {0,1,0};
    opts.tropismWeight = 0.2f;
    auto segs = spaceColonize(attractors, {{0,0,0}}, {0,1,0}, opts);
    ASSERT(segs.size() > 1, "produced segments");
    // Every non-root segment's parent must be a valid earlier index.
    bool valid = true;
    int roots = 0;
    for (size_t i = 0; i < segs.size(); ++i) {
        if (segs[i].parent == -1) ++roots;
        else if (segs[i].parent < 0 || static_cast<size_t>(segs[i].parent) >= i) { valid = false; break; }
    }
    ASSERT(valid, "parent indices are well-formed");
    ASSERT(roots >= 1, "at least one root");

    thickenBranches(segs, 0.02f, 2.5f);
    // Every parent radius >= max child radius (monotonic non-decreasing).
    bool monotonic = true;
    std::vector<std::vector<int>> kids(segs.size());
    for (size_t i = 0; i < segs.size(); ++i) {
        if (segs[i].parent >= 0) kids[segs[i].parent].push_back(static_cast<int>(i));
    }
    for (size_t i = 0; i < segs.size(); ++i) {
        for (int c : kids[i]) {
            if (segs[i].radius + 1e-5f < segs[c].radius) { monotonic = false; break; }
        }
        if (!monotonic) break;
    }
    ASSERT(monotonic, "thicken: parent radius >= child radius");
}

TEST(mesh_branches_smoke) {
    // Three-segment Y: trunk + two children share a fork. meshBranches must
    // produce a non-empty merged mesh and not duplicate the parent ring at
    // the fork (chain-aware sweep).
    std::vector<BranchSegment> segs;
    BranchSegment root;
    root.parent = -1; root.from = {0, 0, 0}; root.to = {0, 0, 0};
    root.radius = 0.1f; root.depth = 0;
    segs.push_back(root);
    BranchSegment trunk;
    trunk.parent = 0; trunk.from = {0, 0, 0}; trunk.to = {0, 1, 0};
    trunk.radius = 0.08f; trunk.depth = 1;
    segs.push_back(trunk);
    BranchSegment left;
    left.parent = 1; left.from = {0, 1, 0}; left.to = {-0.5f, 1.7f, 0};
    left.radius = 0.04f; left.depth = 2;
    segs.push_back(left);
    BranchSegment right;
    right.parent = 1; right.from = {0, 1, 0}; right.to = {0.5f, 1.7f, 0};
    right.radius = 0.04f; right.depth = 2;
    segs.push_back(right);

    MeshData m = meshBranches(segs, 6);
    ASSERT(!m.empty(), "meshBranches Y mesh non-empty");
    ASSERT(m.vertexCount() > 0, "meshBranches has vertices");
}

static bool allFinite(const std::vector<float>& v) {
    for (float x : v) if (!std::isfinite(x)) return false;
    return true;
}

TEST(leaf_card_basic_grid) {
    LeafCardOptions o;
    o.widthSegments = 4;
    o.lengthSegments = 8;
    MeshData m = leafCard(LeafShape::Oval, o);
    ASSERT(!m.empty(), "leafCard non-empty");
    ASSERT(m.vertexCount() == 5u * 9u, "leafCard vertex count = (w+1)*(l+1)");
    ASSERT(m.triangleCount() == 4u * 8u * 2u, "leafCard tri count = w*l*2");
    ASSERT(m.hasNormals(), "leafCard has normals");
    ASSERT(m.hasUVs(), "leafCard has uvs");
    ASSERT(m.hasColors(), "leafCard has colors (windBend)");
    ASSERT(allFinite(m.positions), "leafCard positions finite");
    ASSERT(allFinite(m.normals), "leafCard normals finite");
    // Normals roughly unit length.
    bool unit = true;
    for (size_t i = 0; i < m.normals.size(); i += 3) {
        float L = std::sqrt(m.normals[i]*m.normals[i] + m.normals[i+1]*m.normals[i+1] + m.normals[i+2]*m.normals[i+2]);
        if (L < 0.9f || L > 1.1f) { unit = false; break; }
    }
    ASSERT(unit, "leafCard normals unit length");
    // Color R goes 0..1 along length.
    bool baseZero = m.colors[0] < 0.01f;
    size_t tipBase = (m.vertexCount() - 1u) * 4u;
    bool tipOne = m.colors[tipBase] > 0.99f;
    ASSERT(baseZero, "leafCard base windBend == 0");
    ASSERT(tipOne, "leafCard tip windBend == 1");
}

TEST(leaf_card_bend_curls_forward) {
    LeafCardOptions o;
    o.bend = 1.0f;
    MeshData straight = leafCard(LeafShape::Pointed, {});
    MeshData bent     = leafCard(LeafShape::Pointed, o);
    ASSERT(straight.vertexCount() == bent.vertexCount(), "bend preserves topology");
    // The bent mesh should have positive Y at the tip; the straight one stays at y=0.
    size_t tipIdx = (bent.vertexCount() - 1u) * 3u;
    ASSERT(bent.positions[tipIdx + 1] > 0.05f, "bent tip lifts in +Y");
    ASSERT(std::fabs(straight.positions[tipIdx + 1]) < 1e-5f, "straight tip at y=0");
}

TEST(flower_merges_petals_and_center) {
    FlowerOptions f;
    f.petalCount = 6;
    f.layers = 2;
    MeshData m = flower(f);
    ASSERT(!m.empty(), "flower non-empty");
    ASSERT(m.hasNormals(), "flower has normals");
    ASSERT(m.hasUVs(), "flower has uvs");
    ASSERT(m.hasColors(), "flower has colors");
    ASSERT(allFinite(m.positions), "flower positions finite");
    // 12 petals + 1 center; should be > 100 verts.
    ASSERT(m.vertexCount() > 100u, "flower has nontrivial vertex count");
    ASSERT(m.triangleCount() > 0u, "flower has triangles");
}

TEST(bezier_sweep_single_segment) {
    std::vector<Vec3> ctrl = {
        {0, 0, 0}, {0, 1, 0}, {0, 1, 1}, {0, 0, 1}
    };
    std::vector<Vec2> profile = {{0.05f, 0}, {0, 0.05f}, {-0.05f, 0}, {0, -0.05f}};
    BezierSweepOptions o;
    o.samples = 16;
    MeshData m = bezierSweep(ctrl, profile, o);
    ASSERT(!m.empty(), "bezier sweep non-empty");
    ASSERT(m.hasNormals(), "bezier sweep normals");
    // 4 verts/ring * 16 rings + 2 cap centroids
    ASSERT(m.vertexCount() == 4u * 16u + 2u, "bezier sweep vertex count");
    ASSERT(allFinite(m.positions), "bezier sweep positions finite");
}

TEST(bezier_sweep_multi_segment) {
    // Two cubic segments sharing endpoint: 7 control points.
    std::vector<Vec3> ctrl = {
        {0, 0, 0}, {0.2f, 0.5f, 0}, {0.8f, 0.5f, 0}, {1.0f, 0.0f, 0},
        {1.2f, -0.5f, 0}, {1.8f, -0.5f, 0}, {2.0f, 0.0f, 0}
    };
    std::vector<Vec2> profile = {{0.04f, 0}, {0, 0.04f}, {-0.04f, 0}, {0, -0.04f}};
    BezierSweepOptions o;
    o.samples = 24;
    o.profileScale = {1.0f, 0.5f}; // taper
    MeshData m = bezierSweep(ctrl, profile, o);
    ASSERT(!m.empty(), "multi-segment bezier non-empty");
    ASSERT(m.vertexCount() == 4u * 24u + 2u, "multi-segment vertex count");
}

TEST(bezier_sweep_rejects_bad_input) {
    std::vector<Vec2> profile = {{0.1f, 0}, {0, 0.1f}, {-0.1f, 0}};
    // 3 control points -> not enough for a cubic.
    std::vector<Vec3> bad3 = {{0,0,0}, {0,1,0}, {0,2,0}};
    MeshData m1 = bezierSweep(bad3, profile);
    ASSERT(m1.empty(), "bezier rejects N<4");
    // 5 points -> (5-1)%3 != 0
    std::vector<Vec3> bad5 = {{0,0,0},{0,1,0},{0,2,0},{0,3,0},{0,4,0}};
    MeshData m2 = bezierSweep(bad5, profile);
    ASSERT(m2.empty(), "bezier rejects malformed segment count");
}

// --- Leaf scatter ----------------------------------------------------------

static std::vector<BranchSegment> yForkSegments() {
    // Same shape as mesh_branches_smoke: root marker, trunk, two children.
    std::vector<BranchSegment> segs;
    BranchSegment root;
    root.parent = -1; root.from = {0, 0, 0}; root.to = {0, 0, 0};
    root.radius = 0.10f; root.depth = 0;
    segs.push_back(root);
    BranchSegment trunk;
    trunk.parent = 0; trunk.from = {0, 0, 0}; trunk.to = {0, 1, 0};
    trunk.radius = 0.08f; trunk.depth = 1;
    segs.push_back(trunk);
    BranchSegment left;
    left.parent = 1; left.from = {0, 1, 0}; left.to = {-0.5f, 1.7f, 0};
    left.radius = 0.02f; left.depth = 2;
    segs.push_back(left);
    BranchSegment right;
    right.parent = 1; right.from = {0, 1, 0}; right.to = {0.5f, 1.7f, 0};
    right.radius = 0.02f; right.depth = 2;
    segs.push_back(right);
    return segs;
}

TEST(leaf_scatter_filters_by_radius_and_depth) {
    auto segs = yForkSegments();
    LeafPlacementOptions o;
    o.maxRadius = 0.05f;   // excludes trunk (0.08), root marker (0.10)
    o.minDepth  = 1;        // excludes root marker (depth 0)
    o.perUnitLength = 50.0f;
    o.seed = 1;
    LeafPlacements pl = placeLeavesOnBranches(segs, o);
    ASSERT(pl.count() > 0, "produced leaves on twigs");
    // Every accepted leaf must be on a thin enough branch.
    bool ok = true;
    for (size_t i = 0; i < pl.count(); ++i) {
        if (pl.branchRadius[i] > 0.05f + 1e-6f) { ok = false; break; }
        if (pl.branchDepth[i] < 1) { ok = false; break; }
    }
    ASSERT(ok, "all accepted leaves respect filters");

    // With a tighter maxRadius excluding the twigs too, count -> 0.
    o.maxRadius = 0.01f;
    LeafPlacements none = placeLeavesOnBranches(segs, o);
    ASSERT(none.count() == 0, "no leaves when nothing passes the filter");
}

TEST(leaf_scatter_density_scales_with_length) {
    // Single segment, depth 1, thin enough to pass default filter.
    auto makeSeg = [](float length) {
        std::vector<BranchSegment> segs;
        BranchSegment root;
        root.parent = -1; root.from = {0,0,0}; root.to = {0,0,0};
        root.radius = 0.0f; root.depth = 0;
        segs.push_back(root);
        BranchSegment s;
        s.parent = 0; s.from = {0,0,0}; s.to = {0, length, 0};
        s.radius = 0.02f; s.depth = 1;
        segs.push_back(s);
        return segs;
    };
    LeafPlacementOptions o;
    o.perUnitLength = 100.0f;
    o.seed = 7;
    o.dedupRadius = 0.0f;
    o.tiltJitter = 0.0f;
    o.rollJitter = 0.0f;
    o.scaleJitter = 0.0f;

    auto a = placeLeavesOnBranches(makeSeg(1.0f), o);
    auto b = placeLeavesOnBranches(makeSeg(2.0f), o);
    ASSERT(a.count() > 0 && b.count() > 0, "both produced leaves");
    // Allow ±20% slop from stochastic rounding.
    float ratio = static_cast<float>(b.count()) / static_cast<float>(a.count());
    ASSERT(ratio > 1.6f && ratio < 2.4f, "doubling length roughly doubles leaf count");
}

TEST(leaf_scatter_deterministic) {
    auto segs = yForkSegments();
    LeafPlacementOptions o;
    o.maxRadius = 0.05f;
    o.perUnitLength = 30.0f;
    o.seed = 123;
    LeafPlacements a = placeLeavesOnBranches(segs, o);
    LeafPlacements b = placeLeavesOnBranches(segs, o);
    ASSERT(a.count() == b.count(), "same seed: same leaf count");
    bool same = (a.transforms.size() == b.transforms.size());
    if (same) {
        for (size_t i = 0; i < a.transforms.size(); ++i) {
            if (a.transforms[i] != b.transforms[i]) { same = false; break; }
        }
    }
    ASSERT(same, "same seed: identical transforms");

    o.seed = 456;
    LeafPlacements c = placeLeavesOnBranches(segs, o);
    bool different = (c.transforms.size() != a.transforms.size());
    if (!different && !a.transforms.empty()) {
        for (size_t i = 0; i < a.transforms.size(); ++i) {
            if (std::fabs(c.transforms[i] - a.transforms[i]) > 1e-5f) {
                different = true; break;
            }
        }
    }
    ASSERT(different, "different seed: diverges");
}

TEST(leaf_scatter_dedup_enforces_spacing) {
    // One thin segment, packed densely, with dedup on. Origins must respect spacing.
    std::vector<BranchSegment> segs;
    BranchSegment root;
    root.parent = -1; root.from = {0,0,0}; root.to = {0,0,0};
    root.radius = 0.0f; root.depth = 0;
    segs.push_back(root);
    BranchSegment s;
    s.parent = 0; s.from = {0,0,0}; s.to = {0, 1.0f, 0};
    s.radius = 0.02f; s.depth = 1;
    segs.push_back(s);

    LeafPlacementOptions o;
    o.perUnitLength = 200.0f;
    o.dedupRadius = 0.05f;
    o.seed = 99;
    LeafPlacements pl = placeLeavesOnBranches(segs, o);
    ASSERT(pl.count() > 0, "dedup leaves something behind");
    // Brute-force check spacing.
    bool ok = true;
    for (size_t i = 0; i < pl.count() && ok; ++i) {
        Vec3 pi{pl.transforms[i*16+3], pl.transforms[i*16+7], pl.transforms[i*16+11]};
        for (size_t j = i + 1; j < pl.count(); ++j) {
            Vec3 pj{pl.transforms[j*16+3], pl.transforms[j*16+7], pl.transforms[j*16+11]};
            if (vdist(pi, pj) < o.dedupRadius - 1e-5f) { ok = false; break; }
        }
    }
    ASSERT(ok, "all leaf origins respect dedupRadius");
}

TEST(leaf_scatter_smoke_y_fork) {
    auto segs = yForkSegments();
    MeshData leaf = leafCard(LeafShape::Oval, {});
    LeafPlacementOptions o;
    o.maxRadius = 0.05f;
    o.perUnitLength = 20.0f;
    o.baseScale = 0.3f;
    o.seed = 42;
    MeshData m = scatterLeaves(segs, leaf, o);
    ASSERT(!m.empty(), "scatterLeaves non-empty");
    ASSERT(m.hasNormals(), "scattered leaves have normals");
    ASSERT(m.hasUVs(), "scattered leaves have UVs");
    ASSERT(m.hasColors(), "scattered leaves have colors (windBend)");
    ASSERT(allFinite(m.positions), "positions finite");
    ASSERT(allFinite(m.normals), "normals finite");
    // Every triangle is a unique-vertex triangle.
    bool degen = false;
    for (size_t t = 0; t < m.triangleCount(); ++t) {
        uint32_t a = m.indices[t*3], b = m.indices[t*3+1], c = m.indices[t*3+2];
        if (a == b || b == c || a == c) { degen = true; break; }
    }
    ASSERT(!degen, "no degenerate triangles in scattered output");
}

TEST(leaf_scatter_terminal_only) {
    auto segs = yForkSegments();
    LeafPlacementOptions o;
    o.maxRadius = 1.0f;     // pass everything by radius
    o.minDepth = 0;          // and by depth
    o.terminalOnly = true;   // only chain tips
    o.perUnitLength = 30.0f;
    o.seed = 5;
    LeafPlacements pl = placeLeavesOnBranches(segs, o);
    ASSERT(pl.count() > 0, "terminal-only still produces leaves on the two tips");
    bool ok = true;
    for (size_t i = 0; i < pl.count(); ++i) {
        // Tips are at depth 2 in our Y-fork.
        if (pl.branchDepth[i] != 2) { ok = false; break; }
    }
    ASSERT(ok, "terminalOnly selects only the Y-fork tips");
}

TEST(blade_strip_explicit_path) {
    // Straight upright path of 9 points (segs=8). Default opts: capStart
    // off, capEnd on, miterJoints on. Expect (segs+1)·4 ring vertices plus
    // a single capEnd centroid (since the diamond profile has 4 verts the
    // cap is a 4-tri fan from the centroid).
    std::vector<Vec3> path;
    const int segs = 8;
    for (int i = 0; i <= segs; ++i) {
        path.push_back({0.0f, 0.1f * i, 0.0f});
    }
    BladeStripOptions opts;
    opts.width = 0.05f;
    opts.thickness = 0.01f;
    MeshData m = bladeStrip(path, opts);
    ASSERT(!m.empty(), "bladeStrip produced output");
    ASSERT(m.vertexCount() == (size_t)((segs + 1) * 4 + 1),
           "ring verts + 1 cap centroid");
    ASSERT(m.hasNormals(), "bladeStrip has normals");
    ASSERT(allFinite(m.positions), "positions finite");
    ASSERT(allFinite(m.normals), "normals finite");
}

TEST(blade_strip_linear_taper_tip_radius) {
    // Linear taper from 1.0 at base to 0.1 at tip. The last ring's vertex
    // along profile-X should sit at width · 0.1.
    std::vector<Vec3> path;
    const int segs = 8;
    for (int i = 0; i <= segs; ++i) {
        path.push_back({0.0f, 0.1f * i, 0.0f});
    }
    BladeStripOptions opts;
    opts.width = 0.05f;
    opts.thickness = 0.0f;
    opts.profileScale.resize(path.size());
    for (size_t i = 0; i < path.size(); ++i) {
        float t = (float)i / (float)(path.size() - 1);
        opts.profileScale[i] = 1.0f - 0.9f * t;
    }
    MeshData m = bladeStrip(path, opts);
    ASSERT(!m.empty(), "tapered bladeStrip non-empty");
    // Last ring starts at index segs · 4. Profile vertex 0 is (+width, 0)
    // in profile-XY → first vertex of every ring lands on the lateral axis
    // at distance width · scaleAt(ring). For a vertical path, the lateral
    // axis lands on world +X (sweep's anyPerpendicular fallback).
    size_t lastRingFirst = (size_t)segs * 4;
    float x = m.positions[lastRingFirst * 3 + 0];
    float z = m.positions[lastRingFirst * 3 + 2];
    float r = std::sqrt(x*x + z*z);
    float expected = 0.05f * 0.1f;
    ASSERT(std::fabs(r - expected) < 1e-5f,
           "tip ring radius matches profileScale.back() · width");
}

TEST(blade_strip_zero_thickness) {
    std::vector<Vec3> path;
    const int segs = 6;
    for (int i = 0; i <= segs; ++i) {
        path.push_back({0.0f, 0.1f * i, 0.0f});
    }
    BladeStripOptions opts;
    opts.width = 0.05f;
    opts.thickness = 0.0f;
    MeshData m = bladeStrip(path, opts);
    ASSERT(!m.empty(), "zero-thickness bladeStrip non-empty");
    ASSERT(allFinite(m.positions), "zero-thickness positions finite");
    ASSERT(allFinite(m.normals), "zero-thickness normals finite");
}

TEST(blade_path_endpoints) {
    BladePathOptions opts;
    opts.base = {1.0f, 2.0f, 3.0f};
    opts.tipDir = {0.0f, 1.0f, 0.0f};
    opts.length = 5.0f;
    opts.bend = 0.0f;
    opts.lift = 0.0f;
    opts.segments = 8;
    auto pts = bladePath(opts);
    ASSERT(pts.size() == 9u, "segments+1 points");
    ASSERT(vdist(pts.front(), opts.base) < 1e-5f, "starts at base");
    Vec3 expectedTip = {1.0f, 7.0f, 3.0f};
    ASSERT(vdist(pts.back(), expectedTip) < 1e-5f, "ends at base + tipDir·length");
}

TEST(tree_archetype_smoke) {
    TreeOptions opts;
    opts.base = {0.0f, 0.0f, 0.0f};
    opts.canopyCenter = {0.0f, 4.0f, 0.0f};
    opts.canopyRadius = 2.0f;
    opts.attractorCount = 80;
    opts.sides = 6;
    opts.leafRadius = 0.04f;
    opts.pipeExp = 2.5f;
    opts.colonize.attractionRadius = 6.0f;   // base must see canopy attractors
    opts.colonize.killRadius = 0.3f;
    opts.colonize.segmentLength = 0.25f;
    opts.colonize.maxIterations = 300;
    opts.colonize.tropism = {0.0f, 1.0f, 0.0f};
    opts.colonize.tropismWeight = 0.4f;
    opts.seed = 42;

    TreeResult r = tree(opts);
    ASSERT(!r.segments.empty(), "tree produced segments");
    ASSERT(!r.branches.empty(), "tree produced a branch mesh");
    ASSERT(r.branches.hasNormals(), "branch mesh has normals");
    // First (root) segment should originate at base.
    ASSERT(vdist(r.segments.front().from, opts.base) < 1e-3f,
           "root segment starts at base");
    // Some branch should reach near the canopy.
    bool reachedCanopy = false;
    for (const auto& s : r.segments) {
        if (vdist(s.to, opts.canopyCenter) < opts.canopyRadius * 1.2f) {
            reachedCanopy = true;
            break;
        }
    }
    ASSERT(reachedCanopy, "at least one segment reaches the canopy region");
    ASSERT(allFinite(r.branches.positions), "branch positions finite");
    ASSERT(allFinite(r.branches.normals), "branch normals finite");
}

TEST(tree_archetype_deterministic) {
    TreeOptions opts;
    opts.canopyCenter = {0.0f, 4.0f, 0.0f};
    opts.canopyRadius = 2.0f;
    opts.attractorCount = 50;
    opts.seed = 7;
    auto a = tree(opts);
    auto b = tree(opts);
    ASSERT(a.segments.size() == b.segments.size(), "deterministic segment count");
    ASSERT(a.branches.vertexCount() == b.branches.vertexCount(),
           "deterministic mesh vertex count");
}

TEST(blade_path_bend_offsets_midpoint) {
    BladePathOptions opts;
    opts.base = {0.0f, 0.0f, 0.0f};
    opts.tipDir = {0.0f, 1.0f, 0.0f};
    opts.length = 1.0f;
    opts.bend = 0.5f;
    opts.lift = 0.0f;
    opts.segments = 8;
    auto pts = bladePath(opts);
    // Midpoint (index 4 of 9) should have positive x (lateral axis falls
    // on world +X for a +Y tipDir).
    ASSERT(pts[4].x > 0.1f, "bend pulls midpoint laterally");
}

