// Argument validation in the bromesh JS bindings. Counts, sizes, segments,
// resolutions and indices used to go through a bare static_cast of the JS
// double, so -1 wrapped to ~1.8e19 (then sized an allocation) and NaN or a
// fraction was undefined behaviour. They now throw: TypeError for a
// non-number, RangeError for NaN, a fraction or a value out of range.
#include "eval/eval.h"
#include "embed/embed.h"
#include "../src/api/host_mesh_internal.h"

#include <bromesh/primitives/primitives.h>

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <span>
#include <string>

namespace {
namespace ev = bronze::embed;
using Value = bronze::Value;
}

void bromeshTestValidation() {
    std::cout << "[validation] Exercising count / index validation..." << std::endl;

    const char* script = R"JS(
        function expectThrow(kind, label, fn) {
            let err = null;
            try { fn(); } catch (e) { err = e; }
            if (err === null) throw new Error(label + ": expected a " + kind + ", nothing was thrown");
            if (err.name !== kind) throw new Error(label + ": expected a " + kind + ", got " + err.name + ": " + err.message);
        }

        // ── primitives: negative, NaN, fractional, non-number ──────────────
        expectThrow("RangeError", "sphere segments -1", () => Mesh.sphere(1, -1));
        expectThrow("RangeError", "sphere segments NaN", () => Mesh.sphere(1, NaN));
        expectThrow("RangeError", "sphere segments 2.5", () => Mesh.sphere(1, 2.5));
        expectThrow("RangeError", "sphere segments 2 (< 3)", () => Mesh.sphere(1, 2));
        expectThrow("RangeError", "sphere segments 1e12", () => Mesh.sphere(1, 1e12));
        expectThrow("TypeError", "sphere segments '8'", () => Mesh.sphere(1, "8"));
        expectThrow("RangeError", "torus tubeSegments -3", () => Mesh.torus(1, 0.25, 16, -3));
        expectThrow("RangeError", "geodesicSphere subdivisions 40", () => Mesh.geodesicSphere(1, 40));
        // ── measures: what is no number made a mesh of nought ───────────────
        for (const make of ["box", "sphere", "cylinder", "capsule", "cone", "plane", "torus", "icosahedron", "disc"]) {
            expectThrow("TypeError", make + "({...})", () => Mesh[make]({ radius: 1 }));
            expectThrow("RangeError", make + "(NaN)", () => Mesh[make](NaN));
            if (Mesh[make]().triangleCount === 0) throw new Error(make + "() is empty");
        }
        expectThrow("TypeError", "box halfH '2'", () => Mesh.box(1, "2"));
        if (Mesh.sphere(1, 8, 6).triangleCount === 0) throw new Error("a valid sphere is empty");

        // ── ops: iteration counts, 0 is a no-op ─────────────────────────────
        const cube = Mesh.box(1, 1, 1);
        const tris = cube.triangleCount;
        cube.subdivideMidpoint(0);
        if (cube.triangleCount !== tris) throw new Error("subdivideMidpoint(0) should be a no-op");
        expectThrow("RangeError", "subdivideLoop -1", () => Mesh.box(1, 1, 1).subdivideLoop(-1));
        expectThrow("RangeError", "subdivideLoop 9", () => Mesh.box(1, 1, 1).subdivideLoop(9));
        expectThrow("RangeError", "smooth iterations -2", () => Mesh.box(1, 1, 1).smooth(0.5, -2));
        expectThrow("RangeError", "fillHoles -1", () => Mesh.box(1, 1, 1).fillHoles(-1));
        expectThrow("RangeError", "bakeAOToTexture width -512", () => Mesh.box(1, 1, 1).bakeAOToTexture(-512, 64, 8));
        expectThrow("RangeError", "bakeAmbientOcclusion rays 0", () => Mesh.box(1, 1, 1).bakeAmbientOcclusion(0));
        expectThrow("RangeError", "shrinkwrap mode 7", () => Mesh.box(1, 1, 1).shrinkwrap(Mesh.box(2, 2, 2), 7));
        expectThrow("RangeError", "convexDecomposition maxHulls -1",
                    () => Mesh.box(1, 1, 1).convexDecomposition({ maxHulls: -1 }));

        // ── analysis: meshlets, sampling, transvoxel lod ────────────────────
        expectThrow("RangeError", "sampleSurface -5", () => Mesh.box(1, 1, 1).sampleSurface(-5));
        expectThrow("RangeError", "buildMeshlets maxVertices 1024",
                    () => Mesh.box(1, 1, 1).buildMeshlets({ maxVertices: 1024 }));
        const G = 9;
        const field = new Float32Array(G * G * G);
        for (let z = 0; z < G; z++) for (let y = 0; y < G; y++) for (let x = 0; x < G; x++)
            field[(z * G + y) * G + x] = y - 4.3;
        expectThrow("RangeError", "transvoxel lod -1", () => Mesh.transvoxel(field, G, -1));
        expectThrow("RangeError", "transvoxel lod 4 (stride 16 > 8 cells)", () => Mesh.transvoxel(field, G, 4));
        expectThrow("RangeError", "transvoxel lod 1.5", () => Mesh.transvoxel(field, G, 1.5));
        expectThrow("RangeError", "transvoxel neighbour lod 31",
                    () => Mesh.transvoxel(field, G, 0, [31, -1, -1, -1, -1, -1]));
        if (Mesh.transvoxel(field, G, 3).triangleCount === 0) throw new Error("transvoxel lod 3 should mesh");

        // ── compression: stripify / decode reject what meshopt only asserts ─
        expectThrow("RangeError", "stripify index >= vertexCount", () => Mesh.stripify([0, 1, 5], 3));
        expectThrow("RangeError", "stripify vertexCount -1", () => Mesh.stripify([0, 1, 2], -1));
        const enc = Mesh.box(1, 1, 1).encode();
        const back = Mesh.decode(enc);
        if (back.triangleCount !== 12) throw new Error("decode round trip lost triangles: " + back.triangleCount);
        expectThrow("RangeError", "decode vertexSize 6", () => Mesh.decode(Object.assign({}, enc, { vertexSize: 6 })));
        expectThrow("RangeError", "decode vertexCount -1", () => Mesh.decode(Object.assign({}, enc, { vertexCount: -1 })));
        expectThrow("RangeError", "decode 4e9 vertices",
                    () => Mesh.decode(Object.assign({}, enc, { vertexCount: 4e9 })));

        // ── a Mesh never holds an index past its vertices ────────────────────
        // (the constructor used to take any, and computeNormals then wrote
        // through positions[idx * 3] with no check)
        const tri = new Float32Array([0, 0, 0, 1, 0, 0, 0, 1, 0]);
        expectThrow("RangeError", "Mesh({indices: [0, 1, 99999]})",
                    () => new Mesh({ positions: tri, indices: new Uint32Array([0, 1, 99999]) }));
        expectThrow("RangeError", "Mesh(positional, index 3)",
                    () => new Mesh(tri, undefined, undefined, undefined, new Uint32Array([0, 1, 3])));
        expectThrow("TypeError", "Mesh indices length 2",
                    () => new Mesh({ positions: tri, indices: new Uint32Array([0, 1]) }));
        // Shrinking positions under the triangles drops the stale index list
        // (a reused Mesh is rebuilt as "positions, then indices").
        const shrink = new Mesh({ positions: tri, indices: new Uint32Array([0, 1, 2]) });
        shrink.positions = new Float32Array([0, 0, 0]);
        if (shrink.vertexCount !== 1 || shrink.triangleCount !== 0)
            throw new Error("shrunk positions should drop the stale triangles");
        shrink.computeNormals();
        const keep = new Mesh({ positions: tri, indices: new Uint32Array([0, 1, 2]) });
        keep.positions = new Float32Array([0, 0, 1, 1, 0, 1, 0, 1, 1]);
        if (keep.triangleCount !== 1) throw new Error("positions of the same count should keep the triangles");
        const grow = new Mesh({ positions: tri, indices: new Uint32Array([0, 1, 2]) });
        grow.positions = new Float32Array(12);
        grow.indices = new Uint32Array([0, 1, 3]);
        grow.computeNormals();

        // ── plants ──────────────────────────────────────────────────────────
        expectThrow("RangeError", "tube sides 2", () => Mesh.tube([[0, 0, 0], [0, 1, 0]], 0.1, 2));
        expectThrow("RangeError", "leafCard widthSegments 0", () => Mesh.leafCard("oval", { widthSegments: 0 }));
        expectThrow("RangeError", "flower petalCount -6", () => Mesh.flower({ petalCount: -6 }));
        expectThrow("RangeError", "blob nsub 20", () => Mesh.blob({ nsub: 20 }));
        const ls = new LSystem("F");
        ls.addRule("F", "FF");
        expectThrow("RangeError", "LSystem.derive -1", () => ls.derive(-1));
        expectThrow("RangeError", "LSystem.derive 1000", () => ls.derive(1000));
        if (ls.derive(3) !== "FFFFFFFF") throw new Error("LSystem.derive(3) gave " + ls.derive(3));
        // The depth cap does not bound the word: F -> FF doubles it every
        // pass, so 40 passes would be 2^40 modules. Past 2^20 it throws.
        expectThrow("RangeError", "LSystem.derive F->FF x 40", () => ls.derive(40));
        expectThrow("RangeError", "LSystem.deriveModules F->FF x 40", () => ls.deriveModules(40));
        if (ls.derive(20).length !== 1 << 20) throw new Error("2^20 modules is within the cap");
        expectThrow("RangeError", "LSystem.derive 21 passes", () => ls.derive(21));

        // ── seeds: integers in [0, max]; negatives used to wrap ─────────────
        for (const bad of [-1, 1.5, NaN, Infinity]) {
            expectThrow("RangeError", "derive seed " + bad, () => ls.derive(2, bad));
            expectThrow("RangeError", "rock seed " + bad, () => Mesh.rock(1, bad));
            expectThrow("RangeError", "blob seed " + bad, () => Mesh.blob({ seed: bad }));
            expectThrow("RangeError", "blob positional seed " + bad, () => Mesh.blob(0.5, bad));
            expectThrow("RangeError", "tree seed " + bad, () => Mesh.tree({ seed: bad, attractorCount: 10 }));
            expectThrow("RangeError", "sampleSurface seed " + bad, () => Mesh.box(1, 1, 1).sampleSurface(4, bad));
            expectThrow("RangeError", "packAnchors seed " + bad, () => Mesh.packAnchors([[0, 0, 0]], { seed: bad }));
            expectThrow("RangeError", "placeLeavesOnBranches seed " + bad,
                        () => Mesh.placeLeavesOnBranches([], { seed: bad }));
        }
        expectThrow("RangeError", "rock seed 2^31", () => Mesh.rock(1, 2 ** 31));
        expectThrow("RangeError", "sampleSurface seed 2^32", () => Mesh.box(1, 1, 1).sampleSurface(4, 2 ** 32));
        expectThrow("RangeError", "derive seed 2^53", () => ls.derive(2, 2 ** 53));
        expectThrow("TypeError", "derive seed '3'", () => ls.derive(2, "3"));
        ls.derive(2, 2 ** 53 - 1);
        Mesh.rock(1, 2 ** 31 - 1);
        Mesh.box(1, 1, 1).sampleSurface(4, 2 ** 32 - 1);

        // ── lists whose length lies ───────────────────────────────────────
        // Over 2^24 elements is a RangeError (it used to size a vector of
        // that many, or loop four billion times); under it, a missing
        // element ends the read before anything is sized by the length.
        const huge = { length: 4294967295 };
        expectThrow("RangeError", "thickenBranches huge", () => Mesh.thickenBranches(huge));
        expectThrow("RangeError", "lsystemToBranches huge", () => Mesh.lsystemToBranches(huge));
        expectThrow("RangeError", "capsuleField huge", () => Mesh.capsuleField(huge));
        expectThrow("RangeError", "sweep path huge", () => Mesh.sweep([[0, 0], [1, 0]], huge));
        expectThrow("RangeError", "Mesh indices huge", () => new Mesh({ positions: tri, indices: huge }));
        expectThrow("RangeError", "polygon2D holes huge", () => Mesh.polygon2D([0, 0, 1, 0, 0, 1], huge));
        expectThrow("RangeError", "polygon2D outer huge", () => Mesh.polygon2D(huge));
        expectThrow("RangeError", "Pose.blendN huge", () => Pose.blendN(huge, [1]));
        const lying = { length: 16777216 };
        expectThrow("TypeError", "thickenBranches lying", () => Mesh.thickenBranches(lying));
        expectThrow("TypeError", "lsystemToBranches lying", () => Mesh.lsystemToBranches(lying));
        expectThrow("TypeError", "capsuleField lying", () => Mesh.capsuleField(lying));
        expectThrow("TypeError", "capsuleField spheres lying", () => Mesh.capsuleField([], lying));
        if (Mesh.capsuleField([{ a: [0, 0, 0], b: [0, 1, 0], radius: 0.1 }]).capsuleCount !== 1)
            throw new Error("a valid capsule list was refused");

        // ── SDF graph: node ids must exist (a self-reference recursed forever)
        const sdf = Mesh.createSDF();
        const s0 = sdf.sphere(1);
        expectThrow("RangeError", "opUnion with its own id", () => sdf.opUnion(s0, 1));
        expectThrow("RangeError", "translate node -1", () => sdf.translate(-1, [0, 0, 0]));
        expectThrow("RangeError", "marchingCubes dims -4", () => sdf.marchingCubes({ dims: -4 }));
        expectThrow("RangeError", "marchingCubes dims 513", () => sdf.marchingCubes({ dims: [513, 8, 8] }));
        expectThrow("RangeError", "marchingCubes resolution 1e6", () => sdf.marchingCubes({ resolution: 1e6 }));

        // ── PolyMesh: vertex references index the vertex table unchecked ─────
        const pm = PolyMesh.fromPolygon([0, 0, 0, 1, 0, 0, 1, 1, 0], [0, 0, 1]);
        expectThrow("RangeError", "addFace vertex 99", () => pm.addFace([0, 1, 99]));
        expectThrow("RangeError", "fromMeshData index 7", () => PolyMesh.fromMeshData([0, 0, 0, 1, 0, 0, 0, 1, 0], [0, 1, 7]));
        expectThrow("RangeError", "fromPolygons offset past polyVerts",
                    () => PolyMesh.fromPolygons([0, 0, 0, 1, 0, 0, 0, 1, 0], [0, 1, 2], [0, 9]));

        // ── rigging: bone counts, parents, pose/skeleton agreement ──────────
        expectThrow("RangeError", "Pose(-1)", () => new Pose(-1));
        expectThrow("RangeError", "Skeleton parent 5 of 2", () => new Skeleton({ bones: [
            { name: "a", parent: -1 }, { name: "b", parent: 5 } ] }));
        const skel = new Skeleton({ bones: [
            { name: "root", parent: -1, localT: [0, 0, 0] },
            { name: "mid",  parent: 0,  localT: [0, 1, 0] },
            { name: "end",  parent: 1,  localT: [0, 1, 0] } ] });
        expectThrow("RangeError", "computeWorldMatrices with a 1-bone pose", () => new Pose(1).computeWorldMatrices(skel));
        expectThrow("RangeError", "IK.twoBone with a 1-bone pose", () => IK.twoBone(skel, new Pose(1), 0, 1, 2, [1, 1, 0]));
        const pose = skel.bindPose();
        expectThrow("RangeError", "Pose.blend with a short mask", () => Pose.blend(pose, skel.bindPose(), 0.5, [1]));
        expectThrow("RangeError", "AnimationClip values short of times", () => new AnimationClip({ channels: [
            { boneIndex: 0, path: "translation", times: [0, 1], values: [0, 0, 0] } ] }));
        expectThrow("RangeError", "VoxelChunk size -8", () => new VoxelChunk(-8, 8, 8));
        expectThrow("RangeError", "VoxelChunk.set material 300", () => new VoxelChunk(4, 4, 4).set(0, 0, 0, 300));
        const vc = new VoxelChunk(4, 4, 4);
        vc.fill(1);
        expectThrow("RangeError", "buildMesh paletteCount past the palette", () => vc.buildMesh([1, 1, 1, 1], 5));
        if (vc.buildMesh([1, 0, 0, 1, 0, 1, 0, 1], 2).triangleCount === 0) throw new Error("voxel mesh is empty");

        "SUCCESS";
    )JS";

    auto res = bronze::eval::evalScript(script);
    if (res.thrown) {
        std::cerr << "  validation script threw: " << ev::toUtf8(res.value) << std::endl;
        std::exit(1);
    }
    if (ev::toUtf8(res.value) != "SUCCESS") {
        std::cerr << "  validation script returned: " << ev::toUtf8(res.value) << std::endl;
        std::exit(1);
    }
    std::cout << "  validation OK." << std::endl;

    // ── Receivers are brand-checked ───────────────────────────────────────
    // A handle bromesh's classes did not make is never unwrapped as theirs,
    // even when its payload is a HostMesh with the right tag and it sits on
    // Mesh.prototype. (Tag checks alone read the tag out of whatever payload
    // a foreign handle carries, past the end of a smaller one.) Both forged
    // handles are built here with ev::makeHandle, bypassing HostClass::make.
    ev::Persistent meshCtor(ev::globalValue("Mesh").value);
    ev::Persistent proto(ev::getProperty(meshCtor.get(), "prototype"));
    {
        ev::Persistent forgeFn(ev::makeFunction(
            [&proto](Value, std::span<const Value> a) -> Value {
                const bool small = !a.empty() && ev::toBool(a[0]);
                if (small) {
                    // A foreign 4-byte payload: the tag offset lies past it.
                    return ev::makeHandle(new uint32_t(0), [](void* p) { delete static_cast<uint32_t*>(p); },
                                          ev::Finalize::InSweep, proto.get());
                }
                auto* hm = new bromesh::api::HostMesh();
                hm->mesh = bromesh::box(1, 1, 1);
                return ev::makeHandle(hm, [](void* p) { delete static_cast<bromesh::api::HostMesh*>(p); },
                                      ev::Finalize::InSweep, proto.get());
            },
            1, "forgeMesh"));
        ev::registerGlobal("forgeMesh", forgeFn.get());
    }
    const char* brandScript = R"JS(
        const real = Mesh.box(1, 1, 1);
        if (real.triangleCount !== 12) throw new Error("a real box has " + real.triangleCount + " triangles");
        for (const small of [false, true]) {
            const forged = forgeMesh(small);
            if (!(forged instanceof Mesh)) throw new Error("the forged handle should sit on Mesh.prototype");
            if (forged.triangleCount !== 0) {
                throw new Error("a forged handle was unwrapped as a Mesh: triangleCount " + forged.triangleCount);
            }
            // Every method and getter on a forged receiver: a throw or an
            // empty answer, never a read of the payload.
            for (const k of Object.getOwnPropertyNames(Mesh.prototype)) {
                if (k === "constructor") continue;
                const d = Object.getOwnPropertyDescriptor(Mesh.prototype, k);
                try {
                    if (typeof d.value === "function") d.value.call(forged);
                    else if (d.get) d.get.call(forged);
                } catch (e) {}
            }
            // A mesh argument is checked the same way.
            let threw = false, r;
            try { r = real.intersectsMesh(forged); } catch (e) { threw = true; }
            if (!threw && r === true) throw new Error("intersectsMesh read a forged mesh argument");
        }
        "SUCCESS";
    )JS";
    auto brandRes = bronze::eval::evalScript(brandScript);
    if (brandRes.thrown || ev::toUtf8(brandRes.value) != "SUCCESS") {
        std::cerr << "  brand script failed: " << ev::toUtf8(brandRes.value) << std::endl;
        std::exit(1);
    }
    std::cout << "  brand checks OK." << std::endl;
}
