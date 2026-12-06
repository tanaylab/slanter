## Test environments

* Local: AlmaLinux 8.10, R 4.4.2.
* win-builder: Windows Server 2022, R-devel (2026-11-17 r90926) and R-release (4.6.2).
* macOS builder: macOS 26.6 on arm64, R-release (4.6.1).

## R CMD check results

0 errors | 0 warnings | 0 notes in all test environments.

## Reverse dependencies

One package depends on slanter: scGOclust 0.2.1. It calls only `slanter::sheatmap`, with arguments that slanter 0.3-0
still accepts. We ran both of its calls against slanter 0.3-0, with no errors and no warnings. The heatmaps it draws
may have a different order of rows and columns. We did not run the full `R CMD check` of scGOclust.
