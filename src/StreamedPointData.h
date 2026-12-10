#pragma once

#include <PointData/PointData.h>
#include <PointData/storage/interface/PointDataAccess.h>
#include <biovault_bfloat16/biovault_bfloat16.h>

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace gradient_surfer_transformation::streaming
{
template<typename Value>
float decodeValue(const PointDataAccessView& view, const char* bytes)
{
    if (view.elementSizeBytes != sizeof(Value))
        throw std::runtime_error("Point-data access view has an inconsistent element size");
    Value value;
    std::memcpy(&value, bytes, sizeof(value));
    return static_cast<float>(value);
}

inline float readValue(const PointDataAccessView& view, const std::uint64_t row)
{
    const auto* bytes = view.rowData(row);
    switch (view.elementTypeIndex) {
    case 0: return decodeValue<float>(view, bytes);
    case 1: return decodeValue<biovault::bfloat16_t>(view, bytes);
    case 2: return decodeValue<std::int32_t>(view, bytes);
    case 3: return decodeValue<std::uint32_t>(view, bytes);
    case 4: return decodeValue<std::int16_t>(view, bytes);
    case 5: return decodeValue<std::uint16_t>(view, bytes);
    case 6: return decodeValue<std::int8_t>(view, bytes);
    case 7: return decodeValue<std::uint8_t>(view, bytes);
    default: throw std::invalid_argument("Unsupported point-data element type");
    }
}
/** Copies selected dimensions in point-major order through the column API. */
template<typename PointDataset, typename ResultContainer, typename Dimensions>
void populateDataForDimensions(const PointDataset& points, ResultContainer& output, const Dimensions& dimensions)
{
    if (!points.isValid())
        throw std::invalid_argument("Cannot read an invalid point dataset");

    const auto rowCount = static_cast<std::size_t>(points->getNumPoints());
    const auto columnCount = static_cast<std::size_t>(dimensions.size());
    if (columnCount != 0 && rowCount > output.max_size() / columnCount)
        throw std::length_error("Requested point-data matrix exceeds vector capacity");
    const auto valueCount = rowCount * columnCount;
    if (output.size() < valueCount)
        throw std::invalid_argument("Point-data output buffer is too small");

    std::vector<float> column(rowCount);
    for (std::size_t columnIndex = 0; columnIndex < columnCount; ++columnIndex) {
        const auto dimension = static_cast<int>(dimensions[columnIndex]);
        points->extractDataForDimension(column, dimension);
        if (column.size() != rowCount)
            throw std::runtime_error("Point-data column extraction returned an unexpected row count");
        for (std::size_t row = 0; row < rowCount; ++row)
            output[row * columnCount + columnIndex] = static_cast<typename ResultContainer::value_type>(column[row]);
    }
}

/** Preserves the legacy selected-row overload's raw PointData row semantics. */
template<typename PointDataset, typename ResultContainer, typename Dimensions, typename Rows>
void populateDataForDimensions(const PointDataset& points, ResultContainer& output, const Dimensions& dimensions, const Rows& rows)
{
    if (!points.isValid())
        throw std::invalid_argument("Cannot read an invalid point dataset");
    const auto columnCount = static_cast<std::size_t>(dimensions.size());
    if (columnCount != 0 && rows.size() > output.max_size() / columnCount)
        throw std::length_error("Requested point-data matrix exceeds vector capacity");
    const auto valueCount = rows.size() * columnCount;
    if (output.size() < valueCount)
        throw std::invalid_argument("Point-data output buffer is too small");

    std::vector<std::uint64_t> rawRows;
    rawRows.reserve(rows.size());
    for (const auto row : rows) {
        if constexpr (std::is_signed_v<std::remove_cvref_t<decltype(row)>>) {
            if (row < 0)
                throw std::out_of_range("Selected point ID cannot be negative");
        }
        const auto rawRow = static_cast<std::uint64_t>(row);
        if (rawRow >= points->getNumRawPoints())
            throw std::out_of_range("Selected point ID is outside the raw dataset");
        rawRows.push_back(rawRow);
    }

    const auto fullPoints = points->getFullDataset<Points>();
    for (std::size_t columnIndex = 0; columnIndex < columnCount; ++columnIndex) {
        const auto dimension = static_cast<int>(dimensions[columnIndex]);
        std::size_t outputRow = 0;
        fullPoints->visitColumns(static_cast<std::uint64_t>(dimension), 1, rawRows, [&](const PointDataAccessView& view) {
            for (std::uint64_t row = 0; row < view.rows; ++row) {
                if (outputRow >= rows.size() || view.columns != 1)
                    throw std::runtime_error("Selected point-data access returned an invalid shape");
                output[outputRow * columnCount + columnIndex] = static_cast<typename ResultContainer::value_type>(readValue(view, row));
                ++outputRow;
            }
        });
        if (outputRow != rows.size())
            throw std::runtime_error("Selected point-data access returned an unexpected row count");
    }
}
} // namespace gradient_surfer_transformation::streaming
