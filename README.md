# GradientSurferTransformationPlugin

A ManiVault transformation plugin providing data-preparation operations used in GradientSurfer workflows. Operations act on point or cluster datasets and, where applicable, create new datasets while carrying compatible child data forward.

## Available transformations

The implementation includes point subsampling, cluster-balanced subsampling, row normalization (including multi-dataset normalization), merging/copying multiple point datasets, removing dimensions or zero columns, replacing cluster labels, and creating a dummy cluster dataset. The exact trigger actions offered depend on the selected dataset type and its children.

## Follow the implementation

- [`src/GradientSurferTransformationPlugin.cpp`](src/GradientSurferTransformationPlugin.cpp): transformation algorithms, output dataset creation, and action availability.
- [`src/GradientSurferTransformationUtils.cpp`](src/GradientSurferTransformationUtils.cpp): numeric normalization helper.
- [`src/GradientSurferTransformationDialogs.h`](src/GradientSurferTransformationDialogs.h): dialogs used to collect transformation parameters.
- [`CMakeLists.txt`](CMakeLists.txt): target and ManiVault/Qt dependencies.

## Build

Build with CMake 3.22+ in a ManiVault development environment with Qt 6 Widgets, Network, WebEngineWidgets, and Concurrent, plus ManiVault Core, PointData, and ClusterData. ManiVault headers use these Qt modules. The target requests C++20.

```powershell
cmake -S . -B build -DManiVault_INSTALL_DIR="C:/Path/To/ManiVault"
cmake --build build --config Release
```

Review the relevant transform method and its trigger-action predicate before relying on a transformation for a particular input shape; not every operation applies to every dataset.
