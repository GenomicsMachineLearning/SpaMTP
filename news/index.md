# Changelog

## SpaMTP 1.2.0

- [`VisualisePathways()`](https://genomicsmachinelearning.github.io/SpaMTP/reference/VisualisePathways.md)
  now supports assays with RAMP ID features (e.g. from
  [`CreatePathwayAssay()`](https://genomicsmachinelearning.github.io/SpaMTP/reference/CreatePathwayAssay.md))
  as well as m/z features.
- [`VisualisePathways()`](https://genomicsmachinelearning.github.io/SpaMTP/reference/VisualisePathways.md)
  handles subset objects (ROIs, background removed) by placing cells by
  coordinate.
- New `rotate`, `flip_x` and `flip_y` arguments for the spatial
  thumbnails.
- Single-feature pathways are drawn with a colour map instead of failing
  in PCA.

## SpaMTP 1.1.0

***Updated SpaMTP Release (Oct 2025)***

Additional Features:

- Updated
  [`LoadSM()`](https://genomicsmachinelearning.github.io/SpaMTP/reference/LoadSM.md)
  function for compatability with **Cardinal V3.8**
- Implementation of GraphPCA in R.
- Additional functions for handling large datasets - `AnnotateBigData`
  and `SelectROI`.
- Function for refining m/z annotations based on correlated pathway
  activity or MS/MS profiles.
- Package wide update for compatability with **Cardinal V3.8** and
  **Seurat V5.3**.

## SpaMTP 1.0.0

- Initial SpaMTP Release (March 2025)
