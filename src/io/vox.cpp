#include "bromesh/io/vox.h"

#include <cstdio>
#include <cstdint>
#include <cstring>

namespace bromesh {

VoxData loadVOX(const std::string& path) {
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return {};

    if (std::fseek(f, 0, SEEK_END) != 0) { std::fclose(f); return {}; }
    const long fileSize = std::ftell(f);
    if (fileSize < 8 || fileSize > 256L * 1024 * 1024) { std::fclose(f); return {}; }
    if (std::fseek(f, 0, SEEK_SET) != 0) { std::fclose(f); return {}; }

    // Read magic "VOX "
    char magic[4];
    if (std::fread(magic, 1, 4, f) != 4) { std::fclose(f); return {}; }
    if (std::memcmp(magic, "VOX ", 4) != 0) { std::fclose(f); return {}; }

    // Read version
    int32_t version = 0;
    if (std::fread(&version, sizeof(int32_t), 1, f) != 1) { std::fclose(f); return {}; }

    VoxData data;
    bool hasPalette = false;

    // Temporary storage for XYZI data (need SIZE first to allocate grid)
    struct VoxelEntry { uint8_t x, y, z, colorIndex; };
    std::vector<VoxelEntry> voxelEntries;

    // Read chunks
    // The first chunk is MAIN, which contains all other chunks as children.
    // We just read linearly through the file.
    auto readChunk = [&](auto& self, int depth) -> bool {
        if (depth > 8) return false;
        char chunkId[4];
        if (std::fread(chunkId, 1, 4, f) != 4) return false;

        int32_t contentSize = 0, childrenSize = 0;
        if (std::fread(&contentSize, sizeof(int32_t), 1, f) != 1) return false;
        if (std::fread(&childrenSize, sizeof(int32_t), 1, f) != 1) return false;
        if (contentSize < 0 || childrenSize < 0) return false;

        const long contentStart = std::ftell(f);
        if (contentStart < 0) return false;
        const int64_t contentEnd64 = int64_t(contentStart) + int64_t(contentSize);
        const int64_t chunkEnd64 = contentEnd64 + int64_t(childrenSize);
        if (contentEnd64 > fileSize || chunkEnd64 > fileSize) return false;

        if (std::memcmp(chunkId, "MAIN", 4) == 0) {
            if (contentSize > 0 && std::fseek(f, contentSize, SEEK_CUR) != 0) return false;
            const long childEnd = static_cast<long>(chunkEnd64);
            while (true) {
                const long pos = std::ftell(f);
                if (pos < 0 || pos >= childEnd) break;
                if (!self(self, depth + 1)) break;
                const long after = std::ftell(f);
                if (after <= pos) break;
            }
        } else if (std::memcmp(chunkId, "SIZE", 4) == 0) {
            if (contentSize < 12) return false;
            int32_t sx = 0, sy = 0, sz = 0;
            if (std::fread(&sx, sizeof(int32_t), 1, f) != 1) return false;
            if (std::fread(&sy, sizeof(int32_t), 1, f) != 1) return false;
            if (std::fread(&sz, sizeof(int32_t), 1, f) != 1) return false;
            if (sx <= 0 || sy <= 0 || sz <= 0 || sx > 2048 || sy > 2048 || sz > 2048) return false;
            data.sizeX = sx;
            data.sizeY = sy;
            data.sizeZ = sz;
            if (std::fseek(f, static_cast<long>(chunkEnd64), SEEK_SET) != 0) return false;
        } else if (std::memcmp(chunkId, "XYZI", 4) == 0) {
            if (contentSize < 4) return false;
            int32_t numVoxels = 0;
            if (std::fread(&numVoxels, sizeof(int32_t), 1, f) != 1) return false;
            constexpr int32_t kMaxVoxels = 16 * 1024 * 1024;
            if (numVoxels < 0 || numVoxels > kMaxVoxels ||
                int64_t(numVoxels) * 4 > int64_t(contentSize) - 4) return false;
            voxelEntries.resize(static_cast<size_t>(numVoxels));
            for (int32_t i = 0; i < numVoxels; ++i) {
                uint8_t xyzi[4];
                if (std::fread(xyzi, 1, 4, f) != 4) return false;
                voxelEntries[static_cast<size_t>(i)] = { xyzi[0], xyzi[1], xyzi[2], xyzi[3] };
            }
            if (std::fseek(f, static_cast<long>(chunkEnd64), SEEK_SET) != 0) return false;
        } else if (std::memcmp(chunkId, "RGBA", 4) == 0) {
            // 256 palette entries (but index 0 is unused in MagicaVoxel;
            // the file stores entries 1-255 then a padding entry)
            uint8_t rgba[256 * 4] = {};
            const size_t toRead = (static_cast<size_t>(contentSize) < sizeof(rgba))
                ? static_cast<size_t>(contentSize) : sizeof(rgba);
            if (toRead > 0 && std::fread(rgba, 1, toRead, f) != toRead) return false;
            // MagicaVoxel palette: indices 1-255 are stored as entries 0-254,
            // entry 255 is unused. Map file entry i -> palette index i+1.
            for (int i = 0; i < 255; ++i) {
                int palIdx = i + 1;
                data.palette[palIdx * 4 + 0] = rgba[i * 4 + 0] / 255.0f;
                data.palette[palIdx * 4 + 1] = rgba[i * 4 + 1] / 255.0f;
                data.palette[palIdx * 4 + 2] = rgba[i * 4 + 2] / 255.0f;
                data.palette[palIdx * 4 + 3] = rgba[i * 4 + 3] / 255.0f;
            }
            hasPalette = true;
            if (std::fseek(f, static_cast<long>(chunkEnd64), SEEK_SET) != 0) return false;
        } else {
            // Unknown chunk, skip content + children
            if (std::fseek(f, static_cast<long>(chunkEnd64), SEEK_SET) != 0) return false;
        }
        return true;
    };

    readChunk(readChunk, 0);

    std::fclose(f);

    // If no palette was found, generate a default one
    if (!hasPalette) {
        for (int i = 1; i < 256; ++i) {
            data.palette[i * 4 + 0] = 1.0f;
            data.palette[i * 4 + 1] = 1.0f;
            data.palette[i * 4 + 2] = 1.0f;
            data.palette[i * 4 + 3] = 1.0f;
        }
    }

    // Allocate and fill voxel grid
    if (data.sizeX > 0 && data.sizeY > 0 && data.sizeZ > 0) {
        const uint64_t gridSize64 = uint64_t(data.sizeX) * uint64_t(data.sizeY) * uint64_t(data.sizeZ);
        constexpr uint64_t kMaxGridVoxels = 64ull * 1024ull * 1024ull;
        if (gridSize64 > kMaxGridVoxels) return {};
        data.voxels.resize(static_cast<size_t>(gridSize64), 0);

        for (auto& ve : voxelEntries) {
            if (ve.x < data.sizeX && ve.y < data.sizeY && ve.z < data.sizeZ) {
                size_t idx = (size_t)ve.z * data.sizeX * data.sizeY + (size_t)ve.y * data.sizeX + ve.x;
                data.voxels[idx] = ve.colorIndex;
            }
        }
    }

    return data;
}

} // namespace bromesh
