// Mesh.tetrahedra(surface, options), also as bro.mesh.tetrahedra and mesh.tetrahedra(options).

#include "host_mesh_internal.h"

#include <bromesh/volume/tetrahedra.h>

#include <exception>

namespace bromesh::api {

namespace {

constexpr const char* kWhat = "Mesh.tetrahedra";

Value makeFloat64Array(const std::vector<double>& v) {
    Value arr = ev::createTypedArray(ev::elements::Float64, static_cast<uint32_t>(v.size()));
    if (!v.empty()) ev::fillTypedArray(arr, std::span<const uint8_t>(reinterpret_cast<const uint8_t*>(v.data()), v.size() * sizeof(double)));
    return arr;
}

// Numbers as they are given: a Float64Array keeps what a Float32Array has not.
bool readPositions(Value in, std::vector<double>& out) {
    if (const ev::TypedArrayInfo info = ev::typedArrayInfo(in)) {
        if (info.elementKind == ev::elements::Float64) {
            const auto* d = reinterpret_cast<const double*>(info.data);
            out.assign(d, d + info.elementCount);
            return true;
        }
        if (info.elementKind != ev::elements::Float32) return false;
    }
    const std::vector<float> f = toFloatVector(in);
    out.assign(f.begin(), f.end());
    return !out.empty();
}

bool lengthField(Value options, const char* key, double low, double high, double& out) {
    const Value v = ev::getProperty(options, key);
    if (ev::isUndefined(v)) return true;
    if (!ev::isNumber(v)) return ev::throwTypeError(std::string(kWhat) + ": " + key + " must be a number"), false;
    const double d = ev::toDouble(v);
    if (!(d > low) || !(d <= high)) return ev::throwRangeError(std::string(kWhat) + ": " + key + " is out of range, got " + numberText(d)), false;
    out = d;
    return true;
}

Value run(Value source, Value opts) {
    std::vector<double> positions;
    std::vector<uint32_t> indices;
    Rooted from(source), options(opts);
    if (HostMesh* m = unwrapMesh(from)) {
        positions.assign(m->mesh.positions.begin(), m->mesh.positions.end());
        indices = m->mesh.indices;
    } else if (ev::isObject(from.get())) {
        if (!readPositions(ev::getProperty(from, "positions"), positions)) return ev::throwTypeError(std::string(kWhat) + ": positions must be a list of numbers");
        indices = toUint32Vector(ev::getProperty(from, "indices"));
    } else {
        return ev::throwTypeError(std::string(kWhat) + ": a Mesh or { positions, indices } is required");
    }
    if (positions.size() % 3 != 0) return ev::throwTypeError(std::string(kWhat) + ": positions length must be a multiple of 3");
    if (!triangleIndicesOk(indices, positions.size() / 3, kWhat)) return ev::undefined();

    bromesh::TetOptions o;
    if (ev::isObject(options.get())) {
        if (!lengthField(options, "size", 0, 1e300, o.size) || !lengthField(options, "error", 0, 1e300, o.error) || !lengthField(options, "weld", 0, 1e300, o.weld) || !lengthField(options, "crease", 14.999, 180, o.crease)) return ev::undefined();
        if (!countField(options, "most", std::string(kWhat) + ": most", 4, kMaxElements, o.most)) return ev::undefined();
    } else if (!ev::isUndefined(options.get())) {
        return ev::throwTypeError(std::string(kWhat) + ": options must be an object");
    }

    bromesh::TetMesh t;
    std::string failed;
    try {
        t = bromesh::tetrahedralize(positions.data(), positions.size() / 3, indices.data(), indices.size() / 3, o);
    } catch (const std::exception& e) {
        failed = e.what();
    }
    if (!failed.empty()) return ev::throwError(failed);
    ObjectBuilder out;
    out.set("positions", makeFloat64Array(t.positions));
    out.set("tetrahedra", makeUint32Array(t.tetrahedra.data(), t.tetrahedra.size()));
    out.set("triangles", makeUint32Array(t.triangles.data(), t.triangles.size()));
    out.set("source", makeUint32Array(t.source.data(), t.source.size()));
    out.set("volume", t.volume);
    out.set("error", t.error);
    out.set("smallestDihedral", t.smallestDihedral);
    out.set("largestDihedral", t.largestDihedral);
    out.set("poor", static_cast<double>(t.poor));
    return out.build();
}

}  // namespace

void initMeshTetrahedra(ObjectBuilder& proto, HostClass& cls) {
    cls.setStatic("tetrahedra", hostFunction([](Value, std::span<const Value> a) -> Value { return run(argAt(a, 0), argAt(a, 1)); }, 2, "tetrahedra"));
    proto.def("tetrahedra", 1, [](Value self, std::span<const Value> a) -> Value {
        if (!unwrapMesh(self)) return ev::throwTypeError("Mesh.tetrahedra: not a Mesh instance");
        return run(self, argAt(a, 0));
    });
}

}  // namespace bromesh::api
