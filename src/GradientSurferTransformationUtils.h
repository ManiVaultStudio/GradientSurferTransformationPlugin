#pragma once

#include <cstdint>
#include <string>
#include <vector>

/** Physical memory totals reported by the current operating system, in bytes. */
struct RamInfo {
    std::uint64_t available;
    std::uint64_t total;
};

RamInfo getSystemRamInfo();

/**
 * Applies one of the normalization methods offered by NormalizeRowsDialog.
 * The vector is modified in place; dataset-wide statistics are supplied by the caller.
 */
void normalizeVector(std::vector<float>& data, const std::string& method, float minVal, float maxVal, float norm, float mean, float stddev, float maxAbs, float scale);
