#pragma once

#include <ManiVaultStudio/StreamedPointData.h>
#include <PointData/PointData.h>

#include <cstdint>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace gradient_surfer_transformation::streaming
{
using mv::streamed_point_data::decodeValue;
using mv::streamed_point_data::readValue;

template<typename PointDataset, typename ResultContainer>
void copyColumn(const PointDataset& points, ResultContainer& output, const int dimension)
{
    mv::streamed_point_data::copyColumn(points, output, dimension);
}

template<typename PointDataset, typename ResultContainer, typename Dimensions>
void copyDataForDimensions(const PointDataset& points, ResultContainer& output, const Dimensions& dimensions)
{
    mv::streamed_point_data::copyDataForDimensions(points, output, dimensions);
}

/** Copies dimensions for raw PointData row IDs selected by this plugin. */
template<typename PointDataset, typename ResultContainer, typename Dimensions, typename Rows>
void copyDataForDimensions(const PointDataset& points, ResultContainer& output, const Dimensions& dimensions, const Rows& rows)
{
    if (!points.isValid())
        throw std::invalid_argument("Cannot read an invalid point dataset");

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

    const auto fullPoints = points->template getFullDataset<Points>();
    mv::streamed_point_data::copyDataForDimensions(fullPoints, output, dimensions, rawRows);
}
} // namespace gradient_surfer_transformation::streaming
