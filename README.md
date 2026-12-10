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

## Build and test

This plugin is built from the source workspace with ManiVault Core and its declared Qt and data-plugin dependencies. Enable the workspace test option to build its GoogleTest suite and register it with CTest.

```powershell
cmake -S source -B build -DMV_BUILD_TESTING=ON
cmake --build build --config Release --target GradientSurferTransformationPlugin
ctest --test-dir build -R GradientSurferTransformationPluginStreamingApiGTest --output-on-failure
```

The streaming API contract test checks row-major view layout, row stride, and payload lifetime.

Run `cmake --build build --target lint_streaming_api` to check that requested plugin sources do not use legacy random-access point reads. The workspace `.clang-format` file defines the C++ formatting policy.

## License

This project is distributed under the GNU Lesser General Public License, version 3. See [LICENSE.txt](LICENSE.txt).
