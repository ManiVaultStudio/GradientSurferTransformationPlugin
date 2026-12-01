#pragma once

#include <TransformationPlugin.h>
#include <PointData/PointData.h>
#include <ClusterData/ClusterData.h>

#include <QString>

#include <random>
#include <unordered_map>
#include <vector>

/**
 * Provides data preparation transformations for point and cluster datasets.
 *
 * The available operations are exposed through the plugin's context menu. Some
 * operations update the selected dataset, while others create derived datasets
 * and carry compatible child datasets forward.
 */
class GradientSurferTransformationPlugin : public mv::plugin::TransformationPlugin
{
    Q_OBJECT

public:
    explicit GradientSurferTransformationPlugin(const mv::plugin::PluginFactory* factory);
    ~GradientSurferTransformationPlugin() override = default;

    /** The plugin has no work to perform during initialization. */
    void init() override {}

    /** Required transformation entry point; actions dispatch to specific operations. */
    void transform() override;

    // Operations invoked by the plugin's context menu actions.
    void transformCluster();
    void transformPoint();
    void transformRowNormalize();
    void transformMultiDatasetRowNormalize();
    void transformMultiDatasetPointMerge();
    void transformDimensionRemove();
    void transformRemoveZeroColumns();
    void transformCopyMultipleDatasets();
    void transformAddDummyClusterDataset();
    void transformSubsampleByCluster();
    void transformSubsampleByPoints();
    void transformCellTypesReplace();

    /** Stores the menu selection used by the split operations. */
    void setType(const QString& type);

    /** Supplies the cluster dataset selected by the hierarchy context menu. */
    void setInputClusterDataset(const mv::Dataset<Clusters>& clusters) { _inputClusterDataset = clusters; }

private:
    // Helpers shared by the public transformation actions.
    void createDatasets();
    void createDatasetsSingleInitCluster(mv::Dataset<Points>& points, mv::DatasetTask& datasetTask);
    void createDatasetsMultInitCluster(mv::Dataset<Points>& points, mv::DatasetTask& datasetTask);
    void createDatasetsPointSplit(mv::Dataset<Points>& points, mv::DatasetTask& datasetTask);
    void normalizeRows(mv::Dataset<Points>& points, mv::DatasetTask& datasetTask);
    void removeDimensions(mv::Dataset<Points>& points, mv::DatasetTask& datasetTask);
    void removeZeroColumns(mv::Dataset<Points>& points, mv::DatasetTask& datasetTask);
    void copyDataset(mv::Dataset<Points>& points, mv::DatasetTask& datasetTask, bool includeChildren, const QString& dtype);
    void createDatasetsSubstring(mv::Dataset<Points>& points, mv::DatasetTask& datasetTask);
    void addDummyClusterDataset(mv::Dataset<Points>& points, mv::DatasetTask& datasetTask);

    QString _datasetNameSelection;
    QString _splitNameSelection;
    int _transformationNumber;

    mv::Dataset<Clusters> _clustersSplitDataset = nullptr;
    std::unordered_map<int, int> _splitIndicesMap;
    std::vector<std::seed_seq::result_type> _splitIndices;
    mv::Dataset<Points> _pointsSplitDataset = nullptr;
    mv::Dataset<Clusters> _inputClusterDataset = nullptr;
};

/** Creates the transformation plugin and advertises its supported datasets. */
class GradientSurferTransformationPluginFactory : public mv::plugin::TransformationPluginFactory
{
    Q_INTERFACES(mv::plugin::TransformationPluginFactory mv::plugin::PluginFactory)
    Q_OBJECT
    Q_PLUGIN_METADATA(IID "studio.manivault.GradientSurferTransformationPlugin" FILE "PluginInfo.json")

public:
    GradientSurferTransformationPluginFactory();

    GradientSurferTransformationPlugin* produce() override;
    mv::DataTypes supportedDataTypes() const override;
    mv::gui::PluginTriggerActions getPluginTriggerActions(const mv::Datasets& datasets) const override;
};
