#include "bromesh/voxel/voxel_dag.h"

#include <algorithm>
#include <cmath>

namespace bromesh {

namespace {

constexpr int kMaxDagEditDepth = 20;

} // namespace

bool VoxelDagPool::solidBounds(uint32_t ref, bool isLeaf, float lo[3], float hi[3]) const noexcept {
    for (int k = 0; k < 3; ++k) {
        lo[k] = 1.0f;
        hi[k] = 0.0f;
    }
    // Grows the box by a cube of `size` at `at`, unless it is already inside.
    auto inside = [&](const float at[3], float size) {
        for (int k = 0; k < 3; ++k) {
            if (at[k] < lo[k] || at[k] + size > hi[k]) return false;
        }
        return true;
    };
    auto grow = [&](const float a[3], const float b[3]) {
        for (int k = 0; k < 3; ++k) {
            lo[k] = std::min(lo[k], a[k]);
            hi[k] = std::max(hi[k], b[k]);
        }
    };
    auto brick = [&](uint32_t b, const float at[3], float size) {
        if (b >= bricks_.size()) return;
        const DagBrick& br = bricks_[b];
        const uint64_t bits = (static_cast<uint64_t>(br.solidHi) << 32u) | br.solidLo;
        if (bits == 0u) return;
        int mn[3] = {4, 4, 4}, mx[3] = {-1, -1, -1};
        for (int i = 0; i < 64; ++i) {
            if (((bits >> i) & 1u) == 0u) continue;
            const int v[3] = {i & 3, (i >> 2) & 3, (i >> 4) & 3};
            for (int k = 0; k < 3; ++k) {
                mn[k] = std::min(mn[k], v[k]);
                mx[k] = std::max(mx[k], v[k] + 1);
            }
        }
        const float q = size * 0.25f;
        const float a[3] = {at[0] + mn[0] * q, at[1] + mn[1] * q, at[2] + mn[2] * q};
        const float c[3] = {at[0] + mx[0] * q, at[1] + mx[1] * q, at[2] + mx[2] * q};
        grow(a, c);
    };
    auto node = [&](auto&& self, uint32_t n, const float at[3], float size, int depth) -> void {
        if (n >= nodes_.size() || depth > kMaxDagEditDepth) return;
        const DagNode& nd = nodes_[n];
        const uint32_t solid = dag_pack::solidMaskOf(nd);
        const uint32_t leaf = dag_pack::leafMaskOf(nd);
        const uint32_t valid = dag_pack::validMaskOf(nd);
        const float half = size * 0.5f;
        uint32_t slot = 0u;
        for (uint32_t o = 0u; o < 8u; ++o) {
            if ((valid & (1u << o)) == 0u) continue;
            if (nd.childBase + slot >= children_.size()) return;
            const uint32_t c = children_[nd.childBase + slot++];
            if ((solid & (1u << o)) == 0u || c == kDagNullNode) continue;
            const float sub[3] = {at[0] + ((o & 1u) ? half : 0.0f), at[1] + ((o & 2u) ? half : 0.0f),
                                  at[2] + ((o & 4u) ? half : 0.0f)};
            if (inside(sub, half)) continue;
            if ((c & kDagAnimBit) != 0u) {
                const float e[3] = {sub[0] + half, sub[1] + half, sub[2] + half};
                grow(sub, e);
            } else if (leaf & (1u << o)) {
                brick(c, sub, half);
            } else {
                self(self, c, sub, half, depth + 1);
            }
        }
    };
    const float origin[3] = {0.0f, 0.0f, 0.0f};
    if (ref == kDagNullNode) return false;
    if ((ref & kDagAnimBit) != 0u) {
        const float one[3] = {1.0f, 1.0f, 1.0f};
        grow(origin, one);
    } else if (isLeaf) {
        brick(ref, origin, 1.0f);
    } else {
        node(node, ref, origin, 1.0f, 0);
    }
    return lo[0] <= hi[0] && lo[1] <= hi[1] && lo[2] <= hi[2];
}

uint32_t VoxelDagPool::setRecursive(
    uint32_t curNode,
    int curDepth,
    int targetDepth,
    int ix,
    int iy,
    int iz,
    uint32_t childRef,
    bool childIsLeaf) {
    const int sh = targetDepth - 1 - curDepth;
    const uint32_t oct = static_cast<uint32_t>(((ix >> sh) & 1) | (((iy >> sh) & 1) << 1) | (((iz >> sh) & 1) << 2));

    uint32_t refs[8];
    uint8_t leaves[8] = {}, solids[8] = {}, carves[8] = {}, uni[8] = {};
    for (int o = 0; o < 8; ++o) refs[o] = kDagNullNode;

    if (curNode != kDagNullNode && curNode < nodes_.size()) {
        const DagNode& n = nodes_[curNode];
        const uint32_t vm = dag_pack::validMaskOf(n);
        const uint32_t sm = dag_pack::solidMaskOf(n);
        const uint32_t cm = dag_pack::carveMaskOf(n);
        const uint32_t lm = dag_pack::leafMaskOf(n);
        uint32_t cursor = 0u;
        for (uint32_t o = 0u; o < 8u; ++o) {
            if ((vm & (1u << o)) == 0u) continue;
            refs[o] = children_[n.childBase + cursor++];
            leaves[o] = (lm & (1u << o)) ? 1u : 0u;
            uint8_t s, c, u;
            uint32_t co, nm;
            describeRef(refs[o], leaves[o] != 0, s, c, u, co, nm);
            solids[o] = (sm & (1u << o)) ? 1u : s;
            carves[o] = (cm & (1u << o)) ? 1u : c;
            uni[o] = u;
        }
    }

    if (curDepth + 1 == targetDepth) {
        refs[oct] = childRef;
        leaves[oct] = childIsLeaf ? 1u : 0u;
        uint8_t s, c, u;
        uint32_t co, nm;
        describeRef(childRef, childIsLeaf, s, c, u, co, nm);
        solids[oct] = s;
        carves[oct] = c;
        uni[oct] = u;
    } else {
        uint32_t existing = refs[oct];
        if (leaves[oct] != 0) existing = promoteBrickToNode(existing);
        const uint32_t updated = setRecursive(existing, curDepth + 1, targetDepth, ix, iy, iz, childRef, childIsLeaf);
        refs[oct] = updated;
        leaves[oct] = 0u;
        uint8_t s, c, u;
        uint32_t co, nm;
        describeRef(updated, false, s, c, u, co, nm);
        solids[oct] = s;
        carves[oct] = c;
        uni[oct] = u;
    }

    return internNode(refs, leaves, solids, carves, uni);
}

uint32_t VoxelDagPool::setSubtreeAt(
    uint32_t rootNode,
    int /*maxDepth*/,
    int targetDepth,
    int ix,
    int iy,
    int iz,
    uint32_t childRef,
    bool childIsLeaf) {
    if (targetDepth <= 0) return childRef;
    if (targetDepth > kMaxDagEditDepth) return rootNode;
    return setRecursive(rootNode, 0, targetDepth, ix, iy, iz, childRef, childIsLeaf);
}

uint32_t VoxelDagPool::batchSetRecursive(
    uint32_t curNode,
    int curDepth,
    int targetDepth,
    const DagPlacement* items,
    const uint64_t* keys,
    size_t count) {
    if (count == 0u) return curNode;

    uint32_t refs[8];
    uint8_t leaves[8] = {}, solids[8] = {}, carves[8] = {}, uni[8] = {};
    for (int o = 0; o < 8; ++o) refs[o] = kDagNullNode;

    if (curNode != kDagNullNode && curNode < nodes_.size()) {
        const DagNode& n = nodes_[curNode];
        const uint32_t vm = dag_pack::validMaskOf(n);
        const uint32_t sm = dag_pack::solidMaskOf(n);
        const uint32_t cm = dag_pack::carveMaskOf(n);
        const uint32_t lm = dag_pack::leafMaskOf(n);
        uint32_t cursor = 0u;
        for (uint32_t o = 0u; o < 8u; ++o) {
            if ((vm & (1u << o)) == 0u) continue;
            refs[o] = children_[n.childBase + cursor++];
            leaves[o] = (lm & (1u << o)) ? 1u : 0u;
            uint8_t s, c, u;
            uint32_t co, nm;
            describeRef(refs[o], leaves[o] != 0, s, c, u, co, nm);
            solids[o] = (sm & (1u << o)) ? 1u : s;
            carves[o] = (cm & (1u << o)) ? 1u : c;
            uni[o] = u;
        }
    }

    const int sh = targetDepth - 1 - curDepth;
    if (curDepth + 1 == targetDepth) {
        for (size_t i = 0; i < count; ++i) {
            const DagPlacement& p = items[i];
            const uint32_t oct = static_cast<uint32_t>(
                ((p.ix >> sh) & 1) | (((p.iy >> sh) & 1) << 1) | (((p.iz >> sh) & 1) << 2));
            refs[oct] = p.childRef;
            leaves[oct] = p.isLeaf ? 1u : 0u;
            uint8_t s, c, u;
            uint32_t co, nm;
            describeRef(p.childRef, p.isLeaf, s, c, u, co, nm);
            solids[oct] = s;
            carves[oct] = c;
            uni[oct] = u;
        }
    } else {
        // Sorted by key, so an octant's placements are one run.
        const uint32_t keyShift = static_cast<uint32_t>(3 * sh);
        for (size_t b = 0; b < count;) {
            const uint32_t oct = static_cast<uint32_t>((keys[b] >> keyShift) & 7u);
            size_t e = b + 1;
            while (e < count && static_cast<uint32_t>((keys[e] >> keyShift) & 7u) == oct) ++e;
            uint32_t existing = refs[oct];
            if (leaves[oct] != 0) existing = promoteBrickToNode(existing);
            const uint32_t updated = batchSetRecursive(
                existing, curDepth + 1, targetDepth, items + b, keys + b, e - b);
            b = e;
            refs[oct] = updated;
            leaves[oct] = 0u;
            uint8_t s, c, u;
            uint32_t co, nm;
            describeRef(updated, false, s, c, u, co, nm);
            solids[oct] = s;
            carves[oct] = c;
            uni[oct] = u;
        }
    }

    return internNode(refs, leaves, solids, carves, uni);
}

uint32_t VoxelDagPool::setSubtreesBatch(
    uint32_t rootNode,
    int targetDepth,
    const std::vector<DagPlacement>& placements) {
    if (placements.empty() || targetDepth <= 0 || targetDepth > kMaxDagEditDepth) return rootNode;
    // Each cell's octants from the root down, 3 bits a level: sorted, a
    // subtree's placements are one run at every level. Stable, so a cell
    // placed twice keeps the later placement.
    const size_t n = placements.size();
    std::vector<uint64_t> cellKeys(n);
    for (size_t i = 0; i < n; ++i) {
        const DagPlacement& p = placements[i];
        uint64_t k = 0u;
        for (int s = targetDepth - 1; s >= 0; --s) {
            const uint64_t oct = static_cast<uint64_t>(
                ((p.ix >> s) & 1) | (((p.iy >> s) & 1) << 1) | (((p.iz >> s) & 1) << 2));
            k = (k << 3u) | oct;
        }
        cellKeys[i] = k;
    }
    std::vector<uint32_t> order(n);
    for (size_t i = 0; i < n; ++i) order[i] = static_cast<uint32_t>(i);
    std::stable_sort(order.begin(), order.end(),
                     [&](uint32_t a, uint32_t b) { return cellKeys[a] < cellKeys[b]; });
    std::vector<DagPlacement> items(n);
    std::vector<uint64_t> keys(n);
    for (size_t i = 0; i < n; ++i) {
        items[i] = placements[order[i]];
        keys[i] = cellKeys[order[i]];
    }
    return batchSetRecursive(rootNode, 0, targetDepth, items.data(), keys.data(), n);
}

uint32_t VoxelDagPool::promoteBrickToNode(uint32_t brickIdx) {
    if (brickIdx == kDagNullNode || brickIdx >= bricks_.size()) return kDagNullNode;
    const DagBrick b = bricks_[brickIdx];
    const uint64_t solidBits = (static_cast<uint64_t>(b.solidHi) << 32u) | b.solidLo;
    const uint64_t carveBits = (static_cast<uint64_t>(b.carveHi) << 32u) | b.carveLo;
    const bool uniAttr = (b.flags & kBrickFlagUniformAttr) != 0u;

    uint32_t refs[8];
    uint8_t leaves[8] = {}, solids[8] = {}, carves[8] = {}, uni[8] = {};
    for (int o = 0; o < 8; ++o) {
        refs[o] = kDagNullNode;
        const int ox = (o & 1) << 1;
        const int oy = ((o >> 1) & 1) << 1;
        const int oz = ((o >> 2) & 1) << 1;

        uint64_t subSolid = 0u, subCarve = 0u;
        std::vector<DagVoxelAttr> subAttrs;
        for (int lz = 0; lz < 4; ++lz) {
            for (int ly = 0; ly < 4; ++ly) {
                for (int lx = 0; lx < 4; ++lx) {
                    const int srcBit = (ox + (lx >> 1)) + ((oy + (ly >> 1)) << 2) + ((oz + (lz >> 1)) << 4);
                    const int dstBit = lx + (ly << 2) + (lz << 4);
                    if ((carveBits >> srcBit) & 1ull) subCarve |= (1ull << dstBit);
                    if ((solidBits >> srcBit) & 1ull) {
                        subSolid |= (1ull << dstBit);
                        const uint32_t rank = uniAttr ? 0u : dag_pack::popcount64Below(b.solidLo, b.solidHi, srcBit);
                        if (b.attrOffset + rank < attrs_.size()) {
                            subAttrs.push_back(attrs_[b.attrOffset + rank]);
                        }
                    }
                }
            }
        }
        const uint32_t childBrick = internBrick(
            static_cast<uint32_t>(subSolid),
            static_cast<uint32_t>(subSolid >> 32u),
            static_cast<uint32_t>(subCarve),
            static_cast<uint32_t>(subCarve >> 32u),
            subAttrs);
        if (childBrick != kDagNullNode) {
            refs[o] = childBrick;
            leaves[o] = 1u;
            uint8_t s, c, u;
            uint32_t co, nm;
            describeRef(childBrick, true, s, c, u, co, nm);
            solids[o] = s;
            carves[o] = c;
            uni[o] = u;
        }
    }
    return internNode(refs, leaves, solids, carves, uni);
}

uint32_t VoxelDagPool::mergeSubtrees(uint32_t baseRef, bool baseIsLeaf, uint32_t overlayRef, bool overlayIsLeaf) {
    if (overlayRef == kDagNullNode) return baseRef;
    if (baseRef == kDagNullNode) return overlayRef;
    if (baseRef == overlayRef && baseIsLeaf == overlayIsLeaf) return baseRef;

    if (baseIsLeaf && overlayIsLeaf) {
        if (baseRef >= bricks_.size() || overlayRef >= bricks_.size()) return kDagNullNode;
        const DagBrick a = bricks_[baseRef];
        const DagBrick b = bricks_[overlayRef];
        const uint64_t aSolid = (static_cast<uint64_t>(a.solidHi) << 32u) | a.solidLo;
        const uint64_t bSolid = (static_cast<uint64_t>(b.solidHi) << 32u) | b.solidLo;
        const uint64_t mSolid = aSolid | bSolid;
        const uint64_t mCarve = ((static_cast<uint64_t>(a.carveHi) << 32u) | a.carveLo) |
                                ((static_cast<uint64_t>(b.carveHi) << 32u) | b.carveLo);

        const bool aUni = (a.flags & kBrickFlagUniformAttr) != 0u;
        const bool bUni = (b.flags & kBrickFlagUniformAttr) != 0u;
        std::vector<DagVoxelAttr> mergedAttrs;
        for (int bit = 0; bit < 64; ++bit) {
            if (((mSolid >> bit) & 1ull) == 0ull) continue;
            if ((bSolid >> bit) & 1ull) {
                const uint32_t r = bUni ? 0u : dag_pack::popcount64Below(b.solidLo, b.solidHi, bit);
                if (b.attrOffset + r < attrs_.size()) mergedAttrs.push_back(attrs_[b.attrOffset + r]);
            } else {
                const uint32_t r = aUni ? 0u : dag_pack::popcount64Below(a.solidLo, a.solidHi, bit);
                if (a.attrOffset + r < attrs_.size()) mergedAttrs.push_back(attrs_[a.attrOffset + r]);
            }
        }
        return internBrick(
            static_cast<uint32_t>(mSolid),
            static_cast<uint32_t>(mSolid >> 32u),
            static_cast<uint32_t>(mCarve),
            static_cast<uint32_t>(mCarve >> 32u),
            mergedAttrs);
    }

    if (baseIsLeaf) {
        baseRef = promoteBrickToNode(baseRef);
    }
    if (overlayIsLeaf) {
        overlayRef = promoteBrickToNode(overlayRef);
    }

    if (baseRef >= nodes_.size() || overlayRef >= nodes_.size()) return kDagNullNode;
    const DagNode na = nodes_[baseRef];
    const DagNode nb = nodes_[overlayRef];

    uint32_t refs[8];
    uint8_t leaves[8] = {}, solids[8] = {}, carves[8] = {}, uni[8] = {};
    uint32_t cursorA = 0u, cursorB = 0u;
    const uint32_t vmA = dag_pack::validMaskOf(na);
    const uint32_t vmB = dag_pack::validMaskOf(nb);
    const uint32_t lmA = dag_pack::leafMaskOf(na);
    const uint32_t lmB = dag_pack::leafMaskOf(nb);

    for (uint32_t o = 0u; o < 8u; ++o) {
        const bool hasA = (vmA & (1u << o)) != 0u;
        const bool hasB = (vmB & (1u << o)) != 0u;
        const uint32_t refA = hasA ? children_[na.childBase + cursorA++] : kDagNullNode;
        const uint32_t refB = hasB ? children_[nb.childBase + cursorB++] : kDagNullNode;
        const bool leafA = (lmA & (1u << o)) != 0u;
        const bool leafB = (lmB & (1u << o)) != 0u;

        if (!hasA && !hasB) {
            refs[o] = kDagNullNode;
            continue;
        }
        if (!hasA) {
            refs[o] = refB;
            leaves[o] = leafB ? 1u : 0u;
        } else if (!hasB) {
            refs[o] = refA;
            leaves[o] = leafA ? 1u : 0u;
        } else {
            refs[o] = mergeSubtrees(refA, leafA, refB, leafB);
            leaves[o] = (leafA && leafB) ? 1u : 0u;
        }

        uint8_t s, c, u;
        uint32_t co, nm;
        describeRef(refs[o], leaves[o] != 0u, s, c, u, co, nm);
        solids[o] = s;
        carves[o] = c;
        uni[o] = u;
    }

    return internNode(refs, leaves, solids, carves, uni);
}

uint32_t VoxelDagPool::stampPairAt(
    uint32_t rootNode,
    int maxDepth,
    int targetDepth,
    int ix,
    int iy,
    int iz,
    uint32_t carveRoot,
    uint32_t solidRoot) {
    uint32_t combined = kDagNullNode;
    if (carveRoot != kDagNullNode && solidRoot != kDagNullNode) {
        combined = mergeSubtrees(carveRoot, false, solidRoot, false);
    } else if (carveRoot != kDagNullNode) {
        combined = carveRoot;
    } else {
        combined = solidRoot;
    }
    if (combined == kDagNullNode) return rootNode;
    return setSubtreeAt(rootNode, maxDepth, targetDepth, ix, iy, iz, combined, false);
}

VoxelState VoxelDagPool::queryPoint(
    uint32_t rootNode,
    float ux,
    float uy,
    float uz,
    DagVoxelAttr* outAttr,
    uint32_t animTick) const {
    if (rootNode == kDagNullNode ||
        !(ux >= 0.0f && ux < 1.0f && uy >= 0.0f && uy < 1.0f && uz >= 0.0f && uz < 1.0f)) {
        return VoxelState::Empty;
    }
    uint32_t curRef = resolveChildRef(rootNode, animTick);
    bool curIsLeaf = false;
    float px = ux, py = uy, pz = uz;

    for (int iter = 0; iter < 16; ++iter) {
        if (curRef == kDagNullNode) return VoxelState::Empty;
        if (curIsLeaf) {
            if (curRef >= bricks_.size()) return VoxelState::Empty;
            const DagBrick& b = bricks_[curRef];
            const int lx = std::clamp(static_cast<int>(std::floor(px * 4.0f)), 0, 3);
            const int ly = std::clamp(static_cast<int>(std::floor(py * 4.0f)), 0, 3);
            const int lz = std::clamp(static_cast<int>(std::floor(pz * 4.0f)), 0, 3);
            const int bit = lx + (ly << 2) + (lz << 4);
            const uint64_t solidBits = (static_cast<uint64_t>(b.solidHi) << 32u) | b.solidLo;
            if ((solidBits >> bit) & 1ull) {
                if (outAttr != nullptr) {
                    const uint32_t rank = (b.flags & kBrickFlagUniformAttr)
                        ? 0u
                        : dag_pack::popcount64Below(b.solidLo, b.solidHi, bit);
                    if (b.attrOffset + rank < attrs_.size()) {
                        *outAttr = attrs_[b.attrOffset + rank];
                    }
                }
                return VoxelState::Solid;
            }
            const uint64_t carveBits = (static_cast<uint64_t>(b.carveHi) << 32u) | b.carveLo;
            return ((carveBits >> bit) & 1ull) ? VoxelState::Carve : VoxelState::Empty;
        }

        if (curRef >= nodes_.size()) return VoxelState::Empty;
        const DagNode& n = nodes_[curRef];
        const int ox = (px >= 0.5f) ? 1 : 0;
        const int oy = (py >= 0.5f) ? 1 : 0;
        const int oz = (pz >= 0.5f) ? 1 : 0;
        const uint32_t oct = static_cast<uint32_t>(ox | (oy << 1) | (oz << 2));
        const uint32_t bit = 1u << oct;
        const uint32_t vm = dag_pack::validMaskOf(n);
        if ((vm & bit) == 0u) return VoxelState::Empty;

        const uint32_t slot = dag_pack::popcount8(vm & (bit - 1u));
        if (n.childBase + slot >= children_.size()) return VoxelState::Empty;
        curIsLeaf = (dag_pack::leafMaskOf(n) & bit) != 0u;
        curRef = children_[n.childBase + slot];
        if (!curIsLeaf) curRef = resolveChildRef(curRef, animTick);
        px = px * 2.0f - static_cast<float>(ox);
        py = py * 2.0f - static_cast<float>(oy);
        pz = pz * 2.0f - static_cast<float>(oz);
    }
    return VoxelState::Empty;
}

} // namespace bromesh
