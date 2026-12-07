# Visualise Significant Pathways

Displays the pathway analysis results from running the
'FishersPathwayAnalysis()' function. Works with assays whose features
are either m/z values ("mz-...") or RAMP IDs ("RAMP\_...")

## Usage

``` r
VisualisePathways(
  SpaMTP,
  pathway_df,
  assay = "SPM",
  slot = "counts",
  min_n = 3,
  p_val_threshold = 0.1,
  method = "ward.D2",
  verbose = TRUE,
  rotate = 0,
  flip_x = FALSE,
  flip_y = FALSE,
  ...
)
```

## Arguments

- SpaMTP:

  SpaMTP Seurat object used to run FishersPathwayAnalysis function.

- pathway_df:

  Dataframe containing the pathway enrichment results (output from
  SpaMTP::FishersPathwayAnalysis function).

- assay:

  Character string defining the SpaMTP assay that contains m/z values or
  RAMP IDs (default = "SPM").

- slot:

  Character string defining the assay slot contain the intensity values
  (default = "counts").

- min_n:

  Integer value specifying the minimum number of analytes required to be
  present in a pathway (default = 3).

- p_val_threshold:

  The p-val cutoff to keep the pathways generated from fisher exact test
  (default = 0.1).

- method:

  Character string defining the statistical method used to calculate
  hclust (default = "ward.D2").

- verbose:

  Boolean indicating whether to show informative messages. If FALSE
  these messages will be suppressed (default = TRUE).

- rotate:

  Rotation applied to the spatial thumbnails, in degrees clockwise: 0,
  90, 180 or 270 (default = 0).

- flip_x:

  Boolean; mirror the thumbnails left-to-right (default = FALSE).

- flip_y:

  Boolean; mirror the thumbnails top-to-bottom (default = FALSE).

- ...:

  The arguments pass to stats::hclust

## Value

A combined gg, ggplot object with pathway and dendrogram

## Examples

``` r
#VisualisePathways(
#  SpaMTP = seurat,
#  pathway_df = pathway_df,
#  p_val_threshold = 0.1,
#  assay = "Spatial",
#  slot = "counts"
#)
```
