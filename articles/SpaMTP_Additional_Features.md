# SpaMTP: Additional Analysis Features

  

This vignette will highlights some additional features of
[***SpaMTP***](https://github.com/GenomicsMachineLearning/SpaMTP) that
can be useful for analysing and visualising your SM data. This vignette
will again use the public mouse urinary bladder dataset analysed
extensively
[here](https://genomicsmachinelearning.github.io/SpaMTP/articles/Mouse_Urinary_Bladder.html).

*Author: Andrew Causer*

``` r

## Install SpaMTP if not previously installed
if (!require("SpaMTP"))
    devtools::install_github("GenomicsMachineLearning/SpaMTP")

#General Libraries
library(SpaMTP)
library(Cardinal)
library(Seurat)
library(dplyr)

#For plotting + DE plots
library(ggplot2)
library(EnhancedVolcano)
library(viridis)
```

##### Load Processed Data

Here, we will be using already processed, clustered (via spatially-aware
Shrunken Centroid) and annotated data. For more information about how
the data was processed, please visit
[here](https://genomicsmachinelearning.github.io/SpaMTP/articles/Mouse_Urinary_Bladder.html).

``` r

bladder_annotated_file <- resolve_spamtp_vignette_file(
  article = "SpaMTP_Additional_Features",
  filename = "bladder_annotated.RDS",
  url = "https://zenodo.org/api/records/17246684/files/bladder_annotated.RDS/content",
  expected_md5 = "68b4a4fb4fb0aaa81fa138410d14ef0f"
)
bladder_annotated <- readRDS(bladder_annotated_file)

bladder_annotated <- UpdateSeuratObject(bladder_annotated) # Only Required if SeuratObjects => 5.0.2
```

## Querying an ***SpaMTP*** Dataset

***SpaMTP*** stores the relative m/z value annotations in the objects
feature metadata slot. We can see this below:

``` r

head(bladder_annotated@assays$Spatial@meta.data) 
```

|  | raw_mz | mz_names | observed_mz | all_IsomerNames | all_Isomers | all_Adducts | all_Formulas | all_Errors | Lipid.Maps.Category | Lipid.Maps.Main.Class | Species.Name | Species.Name.Simple |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|
| 16 | 426.9289 | mz-426.928863525391 | 426.928863525391 | Laurenenyne A; Laurenenyne B; Katsuurenyne A | LMPK02000053; LMPK02000054; LMPK02000055 | M+K | C15H18O2Br2 | 3.8565 | NA | NA | NA | NA |
| 17 | 431.0381 | mz-431.038116455078 | 431.038116455078 | 5,7,3’,4’,5’-Pentahydroxy-3,6,8-trimethoxyflavone | LMPK12113357 | M+K | C18H16O10 | 1.4116 | NA | NA | NA | NA |
| 37 | 465.0228 | mz-465.022796630859 | 465.022796630859 | Aspergillusether D | LMPK13090053 | M+K | C20H20O6Cl2 | 8.725 | NA | NA | NA | NA |
| 39 | 467.1028 | mz-467.102752685547 | 467.102752685547 | Emeguisin B | LMPK13080006 | M+K | C24H25O5Cl | 1.1597 | NA | NA | NA | NA |
| 40 | 468.1027 | mz-468.102722167969 | 468.102722167969 | 14-carboxy-15,16,17,18,19,20-hexanor-N-acetyl-leukotriene E3 | LMFA03020084 | M+K | C19H27NO8S | 13.1953 | NA | NA | NA | NA |
| 41 | 469.1054 | mz-469.105377197266 | 469.105377197266 | 6-iodo-5-hydroxy-eicosa-8Z,11Z,14Z-trienoic acid gamma lactone | LMFA03000015 | M+K | C20H31O2I | 11.3775 | NA | NA | NA | NA |

However, there is are some useful functions that lets the user search
through their **SpaMTP** dataset to find either exact m/z values or
metabolite names that they are interested in. Lets see how each works:

The first is *FindNearestMZ()*, this function lets users find the m/z
value in their dataset that is closest to the value being queried.

``` r

FindNearestMZ(bladder_annotated, 741.5)
```

    ## [1] "mz-741.530578613281"

This is useful if the metabolite of interest has a known m/z mass, or if
the user wants to use *Seurat’s* feature plotting functions.

  

The second is *SearchAnnotations()*, this function lets users query a
metabolite to find if it is present within their dataset.

``` r

SearchAnnotations(bladder_annotated, metabolite = "Isorhamnetin 3-(6''-malonylglucoside)", search.exact = TRUE)
```

|  | raw_mz | mz_names | observed_mz | all_IsomerNames | all_Isomers | all_Adducts | all_Formulas | all_Errors | Lipid.Maps.Category | Lipid.Maps.Main.Class | Species.Name | Species.Name.Simple |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|
| 130 | 603.0773 | mz-603.077331542969 | 603.077331542969 | Isorhamnetin 3-(6’‘-malonylglucoside); Larycitrin 3-(4’’-malonylrhamnoside) | LMPK12110589; LMPK12112481 | M+K | C25H24O15 | 4.3917 | NA | NA | NA | NA |

The `search.exact` parameter specifies whether there needs to be an
exact match to the metabolite name. If set to `FALSE`, users can find
all metabolites with similar names. For example, we want to see all the
different types of `(3'-sulfo)Galbeta-Cer` lipids in our dataset.

``` r

SearchAnnotations(bladder_annotated, metabolite = "(3'-sulfo)Galbeta-Cer", search.exact = FALSE)
```

|  | raw_mz | mz_names | observed_mz | all_IsomerNames | all_Isomers | all_Adducts | all_Formulas | all_Errors | Lipid.Maps.Category | Lipid.Maps.Main.Class | Species.Name | Species.Name.Simple |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|
| 287 | 918.5832 | mz-918.583190917969 | 918.583190917969 | (3’-sulfo)Galbeta-Cer(d18:1/22:0(2OH)) | LMSP06020011 | M+K | C46H89NO12S | 10.3224 | NA | NA | NA | NA |
| 295 | 946.6147 | mz-946.61474609375 | 946.61474609375 | (3’-sulfo)Galbeta-Cer(d18:1/24:0(2OH)) | LMSP06020014 | M+K | C48H93NO12S | 10.2863 | NA | NA | NA | NA |

This function also lets users select the feature metadata column they
want to query. For example, if *RefineLipis()* has been run, users can
search for all lipids of the Class “GlcCer”.

``` r

SearchAnnotations(bladder_annotated, metabolite = "GlcCer", search.exact = FALSE, column.name = "Lipid.Maps.Main.Class")
```

|  | raw_mz | mz_names | observed_mz | all_IsomerNames | all_Isomers | all_Adducts | all_Formulas | all_Errors | Lipid.Maps.Category | Lipid.Maps.Main.Class | Species.Name | Species.Name.Simple |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|
| 168 | 682.4571 | mz-682.457092285156 | 682.457092285156 | GlcCer(d18:1/12:0); GlcCer(d14:1/16:0) | LMSP0501AA01; LMSP0501AA39 | M+K | C36H69NO8 | 12.2859 | SP | GlcCer | GlcCer 30:1;O2 | GlcCer(30:1) |
| 236 | 808.5806 | mz-808.580627441406 | 808.580627441406 | GlcCer(d18:2(4E,8Z)/20:0(2OH\[R\])); GlcCer(d18:2(4E,8E)/20:0(2OH\[R\])); GlcCer(d14:1(4E)/24:1(15Z)(2OH)); GlcCer(d14:2(4E,6E)/24:0(2OH)); GlcCer(d16:2(4E,6E)/22:0(2OH)) | LMSP05010052; LMSP05010065; LMSP0501AA69; LMSP0501AA73; LMSP0501AA80 | M+K | C44H83NO9 | 13.2152 | SP | GlcCer | GlcCer 38:2;O3 | GlcCer(38:2) |

## Subsetting a ***SpaMTP*** Dataset by Metabolites

In some cases, we may want to reduce the number of features present in
our dataset. Often there are thousands or millions of metabolites in one
dataset, removing unwanted metabolites can often reduce the
computational load. Below, we demonstrate how to subset our bladder
dataset to only include Glycerophospholipids.

``` r

GPs <- SearchAnnotations(bladder_annotated, metabolite = "GP", search.exact = FALSE, column.name = "Lipid.Maps.Category")

bladder_GPs <- SubsetMZFeatures(bladder_annotated, features = GPs$mz_names)
```

``` r

bladder_annotated
```

    ## An object of class Seurat 
    ## 79 features across 34840 samples within 1 assay 
    ## Active assay: Spatial (79 features, 0 variable features)
    ##  1 layer present: counts
    ##  1 spatial field of view present: fov

``` r

bladder_GPs
```

    ## An object of class Seurat 
    ## 33 features across 34840 samples within 1 assay 
    ## Active assay: Spatial (33 features, 0 variable features)
    ##  1 layer present: counts
    ##  1 spatial field of view present: fov

We now only have 33 features, compared to the 79 in the original
dataset.

## Visualising SM data using ***SpaMTP***

An important part of any analysis pipeline is to generate informative
and clear visualisations of the results. ***SpaMTP*** has a range of
visualisation functions and features, which we will step through below.

### Plotting a m/z Value

Plotting in ***SpaMTP*** builds on *ggplot2* allowing for easy
organisation and plot manipulation. Below, we will plot the expression
of the m/z 741.530578613281 using *Seurat’s* plotting function
*ImageFeaturePlot()*. Below we use ggplot helper functions to orientate
the image correctly.

``` r

ImageFeaturePlot(bladder_annotated, features = "mz-741.530578613281", size = 2) & coord_flip() & scale_x_reverse()
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-16-1.png)

Comparatively, the ***SpaMTP*** function *ImageMZPlot()* provides more
SM-based functionality, including:

- Plotting the closest m/z value to the numeric value provided.
- Plotting the combined expression of ± the mz value in ppm
- Plotting the spots as either circles (*ST*) or pixels (*SM*)

``` r

ImageMZPlot(bladder_annotated, mz = 741.53057, plusminus = 1, size = 1, plot.pixel = TRUE) & coord_flip() & scale_x_reverse()
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-17-1.png)

### Plotting a Metabolite Name

In addition, ***SpaMTP*** also has the function
*ImageMZAnnotationPlot()*, which allows users to plot the spatial
expression of named metabolites. In addition to the features above, this
function also lets users:

- Plot from a specific column in the feature metadata containing the m/z
  metabolite annotations
- Combine the expression of all metabolites that match the specified
  name (as described above using plot.exact = `FALSE`).

We will use the “Galbeta-Cer” metabolites as an example:

``` r

mb <- (SearchAnnotations(bladder_annotated, metabolite = "Galbeta-Cer", search.exact = FALSE))$all_IsomerNames

mb
```

    ## [1] "(3'-sulfo)Galbeta-Cer(d18:1/22:0(2OH))"
    ## [2] "(3'-sulfo)Galbeta-Cer(d18:1/24:0(2OH))"

Lets plot them individually:

``` r

ImageMZAnnotationPlot(bladder_annotated, metabolites = c("(3'-sulfo)Galbeta-Cer(d18:1/22:0(2OH))", "(3'-sulfo)Galbeta-Cer(d18:1/24:0(2OH))"), slot = "counts", plot.exact = FALSE, size = 1.5) & coord_flip() & scale_x_reverse()
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-19-1.png)

Lets plot them combined:

``` r

ImageMZAnnotationPlot(bladder_annotated, metabolites = "Galbeta-Cer", slot = "counts", plot.exact = FALSE, size = 1.5) & coord_flip() & 
  scale_x_reverse()
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-20-1.png)

There are equivalent functions for ***SpaMTP*** *Seurat* objects that
contain images these being *SpatialMZPlot()* and
*SpatialMZAnnotationPlot()*. Examples of these are shown below.

### Plotting Mass Intensity Spectra Plots

Often we are interested in different patterns of metabolite expression
between groups such as clusters. Mass intensity plots can be useful at
displaying the overall patters of each tissue region. ***SpaMTP***
provides functionality to generate these plots and also label peaks with
selected metabolites.

``` r

ROI <- subset(bladder_annotated, subset = ssc %in% c("2", "5", "6")) 

MassIntensityPlot(ROI, group.by = "ssc", label.annotations = TRUE, metabolite.labels = c("PC(34:1)"), annotation.column = "Species.Name.Simple",labelAdj = 0,
  labelOffset = 1)
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-21-1.png)

Based on this plot, we can see that our metabolite “PC(34:1)” has been
annotated on the plot. The plot looks quite crowded though. We can
either change the mass range to only show the specific region on the
spectrum, or we could generate individual plots for each cluster. We
will show both approaches below:

Change the mass range:

``` r

MassIntensityPlot(ROI, group.by = "ssc", mass.range = c(750, 850), label.annotations = TRUE, metabolite.labels = c("PC(34:1)"), annotation.column = "Species.Name.Simple",labelAdj = 0, labelOffset = 1)
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-22-1.png)

Generate individual plots per cluster:

``` r

MassIntensityPlot(ROI, split.by  = "ssc", label.annotations = TRUE, metabolite.labels = c("PC(34:1)"), annotation.column = "Species.Name.Simple",labelAdj = 2, labelOffset = 0,labelCex = 3)
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-23-1.png)

Now we can clearly see that this metabolite is highly expressed by
cluster 6!

There are various additional visualisation techniques such as 3D Density
Kernel plotting and various DE and pathway analysis plotting functions.
These can all be seen in either the [SM data
analysis](https://genomicsmachinelearning.github.io/SpaMTP/articles/Mouse_Urinary_Bladder.html)
or [Multi-Omic
data](https://genomicsmachinelearning.github.io/SpaMTP/articles/Multi-Omic_Mouse_Brain.html)
analysis vignettes.

## Binning Metabolites

Expression of specific metabolites on their own can sometime be
difficult to detect, however when combining the expression of similar
metabolites, these patterns can become more observable. ***SpaMTP*** has
the function *BinMetabolites()*, which lets users specify the
metabolites they want to combine the expression of. These values are
then stored in the `@meta.data` slot of the ***SpaMTP*** *Seurat* object
and can be plotted or used for further analysis. Below, we will
demonstrate how to bin the expression of all Glycerophospholipids.

``` r

mzs <- SearchAnnotations(bladder_annotated, metabolite = "GP", search.exact = FALSE, column.name = "Lipid.Maps.Category")$mz_names

bladder_annotated <- BinMetabolites(bladder_annotated, mzs = mzs, assay = "Spatial", slot = "counts", bin_name = "Binned_GPs")

head(bladder_annotated@meta.data)
```

|  | orig.ident | nCount_Spatial | nFeature_Spatial | sample | x_coord | y_coord | ssc | Binned_GPs |
|:---|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--:|
| 1_1 | SeuratProject | 54142.66 | 32 | mouse-bladder-peaks | 1 | 1 | 4 | 0.0000 |
| 2_1 | SeuratProject | 33354.74 | 12 | mouse-bladder-peaks | 2 | 1 | 4 | 0.0000 |
| 3_1 | SeuratProject | 62429.26 | 59 | mouse-bladder-peaks | 3 | 1 | 4 | 415.6588 |
| 4_1 | SeuratProject | 75365.22 | 89 | mouse-bladder-peaks | 4 | 1 | 4 | 0.0000 |
| 5_1 | SeuratProject | 75335.54 | 80 | mouse-bladder-peaks | 5 | 1 | 4 | 0.0000 |
| 6_1 | SeuratProject | 63557.09 | 61 | mouse-bladder-peaks | 6 | 1 | 4 | 425.8180 |

We can see the expression values have been stored in the `@meta.data`
column “Binnde_GPs”. Now lets plot the results:

``` r

ImageFeaturePlot(bladder_annotated, features = "Binned_GPs", size = 2) & coord_flip() & scale_x_reverse() & scale_fill_gradientn(colors = viridis::viridis(100))
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-26-1.png)

We can see that there is high expression of GP’s in the urothelium and
adventitia layers of the bladder. This feature is especially useful to
combine metabolites that are all up expressed in a specific
condition/cluster (following differential expression analysis).

## Adding H&E Image to Spatial Metabolomic Data

One useful feature of ***SpaMPT*** is the ability to add a H&E or tissue
image to the *SpaMTP* object. This can allow the user to visualise key
structural metabolic patterns that match to the tissue morphology.
Below, we will demonstrate how to manually align your image with your SM
dataset.

``` r

bladder_HE <- AddSMImage("./mouse_urinary_bladder_HE.tif", bladder_annotated, msi.pixel.multiplier = 2)
```

This function will activate an interactive window where you can change
the MSI coordinates to align to the image provided. This includes
rotating, adjusting x and y coordinates, flipping around the x or y
axis, and also scaling. The user can also select any column in the
object’s metadata to plot. This can help assist the alignment process,
in particular by using clustering results.

Here is an example of what the alignment GUI looks like, and also the
perimeters we used to align the H&E image:

![](vignette_data_files/Mouse_Urinary_Bladder/H%26E_Alignment.png)

After clicking the return aligned data button a ***SpaMTP*** *Seurat*
object with the H&E image added to the `@image$slice1` slot will be
returned. Here “fov” is the original SM plotting coordinates and
“slice1” has the adjusted coordinates to match the H&E image.

``` r

bladder_HE@images
```

    ## $fov
    ## Spatial coordinates for 34840 cells
    ## Default segmentation boundary: centroids 
    ## Associated assay: Spatial 
    ## Key: Spatial_ 
    ## 
    ## $slice1
    ## Spatial coordinates for 34840 cells
    ## Default segmentation boundary: centroids 
    ## Associated assay: Spatial 
    ## Key: slice_

Lets now visualise this:

``` r

(ImageDimPlot(bladder_HE, group.by = "ssc", fov = "fov", size = 1) & scale_y_reverse() )/ 
  (SpatialDimPlot(bladder_HE, group.by = "ssc", images = "slice1", pt.size.factor = 3) &theme_void())
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-31-1.png)

This also means that we can now visualise our data using the *Plot3D()*
function with a H&E image:

``` r

### Identified the m/z values that are to be plot
mzs <- unlist(lapply(c(798.5411, 741.5306), function(x) FindNearestMZ(data = bladder_annotated, target_mz = x)))
ROI_HE <- subset(bladder_HE, subset = ssc %in% c("2", "5", "6"))
```

``` r

Plot3DFeature(ROI_HE, features = mzs, show.image = "slice1", assays = "Spatial", between.layer.height = 300, names = c("PC(34:1)","SM(34:1)"), plot.height = 400, plot.width = 700, downscale.image = 2)
```

This function is designed for plotting two features simultaneously. If
we only want to visualise one of the features, we can use a work around
to only show a single trace, where trace 1 = feature1, trace 2 =
feature2 and trace 3 = image. Here, we just provide one feature to plot.
To stop this one feature being replicated, we can add an additional line
of code shown below:

``` r

p <- Plot3DFeature(ROI_HE, features = mzs[2], show.image = "slice1", assays = "Spatial", between.layer.height = 300, names = c("SM(34:1)", "SM(34:1)"), plot.height = 400, plot.width = 700, downscale.image = 2)

plotly::style(p, visible = FALSE, traces = 1)
```

## 3D Ploting of features and metadata

Although the Plot3DFeatures function is mainly used for plotting
features from different modalities (i.e. genes and metabolites). It can
also be used to plot metadata with feature or metadata between
modalities. Lets visualise this below:

``` r

# Plot3DFeatures can either take in a colour palette (i.e. "Reds", "Blues", etc.) or a list of RGB values
# In this case we want our feature to be plotted using "Reds" and our clustering results to be coloured in categorical colours 

col.palette <- list(
  "Reds",  # Use built-in Plotly colorscale
  list(     # Define custom colorscale manually
    list(0, "rgb(0,0,255)"),   # Blue at 0
    list(0.5, "rgb(0,255,0)"), # Green at 0.5
    list(1, "rgb(255,0,0)")    # Red at 1
  )
)


Plot3DFeature(ROI_HE, features = c(mzs[2], "ssc"), show.image = "slice1", assays = "Spatial", between.layer.height = 300, names = c("Metabolite", "Clusters"), plot.height = 400, plot.width = 700, downscale.image = 2, col.palette = col.palette)
```

If we want to specify the exact colours for our clusters we can use the
code below to convert colours/hex values to RGB:

``` r

# We will use the same colour palette as used in the "Mouse Urinary Bladder" tutorial
# Make sure that you only include values that are present in your plot
hex_list = list("2" = "#C2B03B",
                   "5" = "#0074B0",  
                   "6" = "#DE4D6C")

# Convert the names to numeric values
values <- as.numeric(names(hex_list))

# Normalize values between 0 and 1
normalized_values <- (values - min(values)) / (max(values) - min(values))

# Convert colors to RGB (supports both hex and named colors)
custom_colorscale <- lapply(seq_along(values), function(i) {
  rgb_values <- col2rgb(hex_list[[as.character(values[i])]])  # Convert to RGB
  list(normalized_values[i], paste0("rgb(", paste(rgb_values, collapse=","), ")"))
})


Plot3DFeature(ROI_HE, features = c(mzs[2], "ssc"), show.image = "slice1", assays = "Spatial", between.layer.height = 300, names = c("Metabolite", "Clusters"), plot.height = 400, plot.width = 700, downscale.image = 2, col.palette = list("Reds", custom_colorscale))
```

## Selecting Data Bin Size

One important element in analysing spatial metabolic data is choosing a
bin size to reduce the dimensionality of the dataset. SpaMTP provides an
interactive plot that lets you change the size of the bin and see which
metabolites are included within that bin for a specific peak, and how
that changes the expression spatially across the tissue. We can observe
this [below](https://agc888.shinyapps.io/InteractiveSpatialPlot/):

``` r

InteractiveSpatialPlot(ROI_HE)
```

### Please Wait

![loading](/__static__/frontend/images/spinner.gif?v=ce6bcde20b2f6c562913c06be83f9e7c8a19b008017407a3094b76fa82bbd6b7f4048e032e07e534d4ab5442b9105294d612863735077ab13a47653a14c5866e)

Based on this plot, users can adjust the bin size of their data (by
running `BinSpaMTP`) or can adjust the `plusminus` attribute when using
`ImageMZPlot`.

  

## Data Export

Exporting data can often be difficult when dealing with large datasets
of different data object types such as *R’s Seurat* compared to
*Python’s scanpy*. ***SpaMTP*** can easily export the data object into
matrix.mtx, barcodes.csv and features.csv files, which can be easily
read into all major spatial analysis packages. In addition, cell/pixel
and feature metadata is also exported as .csv files. Below we
demonstrate how to export the files:

``` r

SaveSpaMTPData(bladder_HE, outdir = "../Documents/SpaMTP_Output/", assay = "Spatial", slot = "counts", annotations = TRUE)
```

Lets visualise the output files directory structure:

``` r

fs::dir_tree("../Documents/SpaMTP_Output/")
```

    ## ../Documents/SpaMTP_Output/
    ## 
    ## ├── barcode_metadata.csv
    ## ├── feature_metadata.csv
    ## ├── filtered_feature_bc_matrix
    ## │   ├── barcodes.tsv
    ## │   ├── genes.tsv
    ## │   └── matrix.mtx
    ## └── spatial
    ##     ├── scalefactors_json.json
    ##     ├── tissue_lowres_image.png
    ##     └── tissue_positions_list.csv

This data can therefor be loaded into other applications such as
*AnnData* in python:

``` python
import anndata
import scanpy as sc
import pandas as pd
import numpy as np

adata = sc.read_10x_mtx(path = "../Documents/SpaMTP_Output/")
```

## Loading Directly from METASPACE

SpaMTP has implemented a similar method to the metaspace.py python
package, where users can directly load their chosen METASPACE dataset by
simply providing the dataset id, fdr threshold and annotation database
(the user may also provide their API key to access private datasets).

Below we will demonstrate how to load the public [moues liver with
spotted chemical standards
dataset](https://metaspace2020.org/annotations?db_id=38&ds=2020-12-07_03h16m14s).

``` r

metaspace <- Load_METASPACE(dataset_id = "2020-12-07_03h16m14s", fdr = 0.05, database= c("HMDB", "v4"), relative = TRUE)
```

    Downloading dataset [2020-12-07_03h16m14s] from METASPACE... 
    Downloading 52 ion images (full matrices) …
      |=====================================================================================| 100%
    Gathering metabolite intensity values per pixel ...
    Combining 52 annotations into a feature matrix...
    Conversion complete. Matrix dimensions: 52 rows x 168750 columns
    Generating Seurat Barcode Labels from Pixel Coordinates .... 
    Constructing Seurat Object ....
    Warning: Data is of class matrix. Coercing to dgCMatrix.
    Adding Pixel Metadata ....
    Creating Centroids for Spatial Seurat Object ....

``` r

metaspace
```

    ## An object of class Seurat 
    ## 52 features across 168750 samples within 1 assay 
    ## Active assay: Spatial (52 features, 0 variable features)
    ##  1 layer present: counts
    ##  1 spatial field of view present: fov

``` r

metaspace@assays$Spatial@meta.data %>%
  arrange(desc(msm)) %>%
  slice_head(n = 4)
```

| raw_mz | mz_names | formula | adduct | mz | msm | fdr | rhoSpatial | rhoSpectral | moc | offSample | intensity | moleculeNames |
|---:|:---|:---|:---|---:|---:|---:|---:|---:|---:|:---|---:|:---|
| 155.0615 | mz-155.06147 | C10H8N2 | -H | 155.0615 | 0.9812486 | 0.05 | 0.9840959 | 0.9979303 | 0.9991746 | TRUE | 103223.88 | 3-Indoleacetonitrile |
| 306.0765 | mz-306.07653 | C10H17N3O6S | -H | 306.0765 | 0.9643888 | 0.05 | 0.9773234 | 0.9868961 | 0.9998675 | FALSE | 87420.93 | Glutathione |
| 134.0472 | mz-134.04722 | C5H5N5 | -H | 134.0472 | 0.9561787 | 0.05 | 0.9622022 | 0.9938640 | 0.9998750 | FALSE | 59714.48 | Adenine |
| 145.0619 | mz-145.06187 | C5H10N2O3 | -H | 145.0619 | 0.9528979 | 0.05 | 0.9582900 | 0.9944670 | 0.9999055 | FALSE | 76438.52 | L-Glutamine; Ureidoisobutyric acid; D-Glutamine; Alanylglycine |

Based on the fdr limit of 5% we can import all relevant peaks. Lets
visualise `Glutathione`:

``` r

ImageMZAnnotationPlot(object = metaspace, metabolites = "Glutathione",column.name = "moleculeNames", dark.background = F) + scale_fill_gradientn(colours = viridis(10), limits = c(0,0.5), na.value = viridis(10)[10]) + coord_flip() + scale_x_reverse()
```

![](SpaMTP_Additional_Features_files/figure-html/unnamed-chunk-46-1.png)

We can compare these results to the actual METASPACE page below

[](/)

![Metaspace](/assets/logo.png "Metaspace")

Upload

Datasets*![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdib3g9IjAgMCAxMDI0IDEwMjQiPjxwYXRoIGZpbGw9ImN1cnJlbnRDb2xvciIgZD0iTTgzMS44NzIgMzQwLjg2NCA1MTIgNjUyLjY3MiAxOTIuMTI4IDM0MC44NjRhMzAuNTkyIDMwLjU5MiAwIDAgMC00Mi43NTIgMCAyOS4xMiAyOS4xMiAwIDAgMCAwIDQxLjZMNDg5LjY2NCA3MTQuMjRhMzIgMzIgMCAwIDAgNDQuNjcyIDBsMzQwLjI4OC0zMzEuNzEyYTI5LjEyIDI5LjEyIDAgMCAwIDAtNDEuNzI4IDMwLjU5MiAzMC41OTIgMCAwIDAtNDIuNzUyIDB6IiAvPjwvc3ZnPg==)*

Add-ons*![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdib3g9IjAgMCAxMDI0IDEwMjQiPjxwYXRoIGZpbGw9ImN1cnJlbnRDb2xvciIgZD0iTTgzMS44NzIgMzQwLjg2NCA1MTIgNjUyLjY3MiAxOTIuMTI4IDM0MC44NjRhMzAuNTkyIDMwLjU5MiAwIDAgMC00Mi43NTIgMCAyOS4xMiAyOS4xMiAwIDAgMCAwIDQxLjZMNDg5LjY2NCA3MTQuMjRhMzIgMzIgMCAwIDAgNDQuNjcyIDBsMzQwLjI4OC0zMzEuNzEyYTI5LjEyIDI5LjEyIDAgMCAwIDAtNDEuNzI4IDMwLjU5MiAzMC41OTIgMCAwIDAtNDIuNzUyIDB6IiAvPjwvc3ZnPg==)*

Support*![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdib3g9IjAgMCAxMDI0IDEwMjQiPjxwYXRoIGZpbGw9ImN1cnJlbnRDb2xvciIgZD0iTTgzMS44NzIgMzQwLjg2NCA1MTIgNjUyLjY3MiAxOTIuMTI4IDM0MC44NjRhMzAuNTkyIDMwLjU5MiAwIDAgMC00Mi43NTIgMCAyOS4xMiAyOS4xMiAwIDAgMCAwIDQxLjZMNDg5LjY2NCA3MTQuMjRhMzIgMzIgMCAwIDAgNDQuNjcyIDBsMzQwLjI4OC0zMzEuNzEyYTI5LjEyIDI5LjEyIDAgMCAwIDAtNDEuNzI4IDMwLjU5MiAzMC41OTIgMCAwIDAtNDIuNzUyIDB6IiAvPjwvc3ZnPg==)*

News

Create account

Sign in

METASPACE Pro

[](/)

![Metaspace](/assets/logo.png "Metaspace")

![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIGNsYXNzPSJpY29uLW1lbnUgaC1mdWxsIHctZnVsbCBzbS1tZW51LWljb24iIHZpZXdib3g9IjAgMCAyNCAyNCI+PHBhdGggZmlsbC1ydWxlPSJldmVub2RkIiBkPSJNNCA1aDE2YTEgMSAwIDAgMSAwIDJINGExIDEgMCAxIDEgMC0ybTAgNmgxNmExIDEgMCAwIDEgMCAySDRhMSAxIDAgMCAxIDAtMm0wIDZoMTZhMSAxIDAgMCAxIDAgMkg0YTEgMSAwIDAgMSAwLTIiIGNsYXNzPSJzZWNvbmRhcnkiIC8+PC9zdmc+)

![METASPACE logo](/assets/METASPACE_logomark.png)

# ![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIGZpbGw9Im5vbmUiIHZpZXdib3g9IjAgMCAyMDYwIDI1NiIgY2xhc3M9InctYXV0byBtZDpoLTE4IGJveC1ib3JkZXIgcHktMSI+PHBhdGggZmlsbD0iI2ZmZiIgZD0iTTE5NTIuMjkgMTU3LjYzM2g4OC43di01NC41MDloLTg4LjdWNjcuNzkzaDEwNC4yN1Y5LjQ1OWgtMTY1Ljk0djI0MS42OTVoMTY5LjI3di01OC4zNGgtMTA3LjZ6bS00MjcuMDIgMTcuMTMzLTIzLjc5LTQ4LjgwNC0yMi44MSA0OC44MDR6TTE1MDIuNjkuNTQ4bDEzMC45NCAyNTAuNjA2aC03MS4xMWwtMTUuMzQtMzEuNDU0aC04OS41bC0xNC43IDMxLjQ1NGgtNjguNDF6TTEwOTIuMDcgMTA2LjE0Yy0yMS4xNy05Ljc2LTM0LjE1LTE2LjM5LTM0LjE1LTI5LjE3MyAwLTguMjQ1IDcuMTctMTMuMTY3IDE5LjE3LTEzLjE2NyAyMC4wMSAwIDM0Ljk5IDIwLjgzNyAzNC45OSAyMC44MzdsMzMuNTMtNDcuMTRzLTI0LjI5LTMyLjA0LTczLjE5LTMyLjA0Yy01Mi4xOSAwLTc5LjUwNyAzNS45NzMtNzkuNTA3IDcxLjUxIDAgNDcuNDE2IDM1Ljg2NyA2NC43NDEgNjQuNjg3IDc4LjY2MiAxOC4yNSA4LjgxNiAzMi42NiAxNS43NzcgMzIuNjYgMjcuMzUxIDAgOC43OTItNi41IDEzLjgzNS0xNy44NCAxMy44MzUtMjguNyAwLTQ5LjE2LTMwLjQwOC00OS4xNi0zMC40MDhsLTM5LjAzNiA0Ny42MzVzMjYuMDQ2IDQxLjExMyA4Ni44NjYgNDEuMTEzYzQ4Ljc4IDAgODQuMTgtMzAuNjM1IDg0LjE4LTcyLjg0MiAwLTQ3LjAzMy0zNS4wNC02My4xOTItNjMuMi03Ni4xNzNtMjMxLjE1LTE1LjUwNGMwLTEyLjM2NS0xMC4wNi0yMi40MjYtMjIuNDMtMjIuNDI2aC0yNi44djQ0Ljg1MmgyNi44YzEyLjM3IDAgMjIuNDMtMTAuMDYxIDIyLjQzLTIyLjQyNm02My4xMy42NTRjMCA0NC4zMzMtMzYuMjEgODEuNzg1LTc5LjA2IDgxLjc4NWgtMzMuM3Y3OC4zMzVoLTYxLjY3VjkuNjFoOTQuOTdjNDIuODUgMCA3OS4wNiAzNy40MDUgNzkuMDYgODEuNjhtLTUyNC44MzIgODMuNDc2LTIzLjc5OC00OC44MDQtMjIuODAyIDQ4LjgwNHpNODM4LjkzNi41NDhsMTMwLjkzNiAyNTAuNjA2aC03MS4xMDRMODgzLjQzIDIxOS43aC04OS41MDZsLTE0LjY5NiAzMS40NTRoLTY4LjQxN3ptOTI4LjkyNCAxOTYuMjY3Yy0zOS4xNiAwLTY2LjUxLTI3LjM0OC02Ni41MS02Ni41MDUgMC00MC40MDMgMjQuMDEtNjYuNTEgNjEuMTgtNjYuNTEgMzYuMzMgMCA0Ni40IDE4LjgzNSA0Ni40IDE4LjgzNWwzMi4yOS00NS45ODRzLTI1Ljc4LTMxLjE5My03OC42OS0zMS4xOTNjLTc2LjY2IDAtMTI2LjE5IDQ5LjAwOC0xMjYuMTkgMTI0Ljg1MiAwIDc0LjY3NSA1MC44NSAxMjQuODQ1IDEyNi41MiAxMjQuODQ1IDQ5LjIgMCA4NC42MS0zMi4wNyA4NC42MS0zMi4wN2wtMjkuMTYtNDguODIzcy0yMC4xNCAyMi41NTMtNTAuNDUgMjIuNTUzTTcyNy44MzEgOS40NTloLTIwMS43djU4LjMzNGg3MC4wMXYxODMuMzYxaDYxLjY3NlY2Ny43OTNoNzAuMDE0ek0zNzQuNTQ0IDE1Ny42MzNoODguNjk4di01NC41MDloLTg4LjY5OFY2Ny43OTNoMTA0LjI2NVY5LjQ1OWgtMTY1Ljk0djI0MS42OTVoMTY5LjI3NXYtNTguMzRoLTEwNy42em0tMjUzLjI2MS02Mi42M0wyMzkuMTc0Ljk3MnYyNTAuMTgzaC02MS42NzNWMTI5Ljk0M2wtNTYuMTIgNDQuNjQtNTkuNTcxLTQ1LjIxN3YxMjEuNzg4SC4xMzVWMS4xMjR6IiAvPjx0ZXh0Pk1FVEFTUEFDRTwvdGV4dD48L3N2Zz4=)

The platform for metabolite annotation  
of imaging mass spectrometry data

## Features

![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHdpZHRoPSI1NCIgaGVpZ2h0PSI0OCI+PHBhdGggZD0iTTM3LjM4OSAzMi4yMTNINTkuNjFsMTEuMDY1IDE4Ljc4OEw1OS42MSA2OS43ODhIMzcuMzlMMjYuMzI0IDUxLjAwMVpNNzEuMzg5IDUyLjIxNUg5My42MWwxMS4wNjUgMTguNzg3TDkzLjYxIDg5Ljc4SDcxLjM5TDYwLjMyNCA3MS4wMDJabTAgMCIgc3R5bGU9ImZpbGw6bm9uZTtzdHJva2Utd2lkdGg6NDtzdHJva2UtbGluZWNhcDpidXR0O3N0cm9rZS1saW5lam9pbjptaXRlcjtzdHJva2U6I2ZmZjtzdHJva2Utb3BhY2l0eToxO3N0cm9rZS1taXRlcmxpbWl0OjQ7IiB0cmFuc2Zvcm09InNjYWxlKC40MjE4OCAuNDI0NzgpIiAvPjxwYXRoIGQ9Im02MC43OTYgMzEuOTY1IDExLjc5Ny0yMC40MzNNNjIuMzk4IDEwMi43MWw3LjUtMTIuOTk0TTEwMi4yNzggMTAxLjU5N2wtOS40NDUtMTEuNjUxTTM2LjI3OCAzMi42bC05LjQ0NS0xMS42NTJNMTIgNTAuNTA0aDE1TTEwNCA3MS40OTloMTVNMjkuMzk4IDgyLjc4Mmw3LjUtMTIuOTg1IiBzdHlsZT0iZmlsbDpub25lO3N0cm9rZS13aWR0aDozO3N0cm9rZS1saW5lY2FwOmJ1dHQ7c3Ryb2tlLWxpbmVqb2luOm1pdGVyO3N0cm9rZTojZmZmO3N0cm9rZS1vcGFjaXR5OjE7c3Ryb2tlLW1pdGVybGltaXQ6NDsiIHRyYW5zZm9ybT0ic2NhbGUoLjQyMTg4IC40MjQ3OCkiIC8+PHBhdGggZD0iTTgxIDYuOTk4YTYgNiAwIDEgMS0xMiAwIDYgNiAwIDAgMSA2LTUuOTk2YzMuMzE1IDAgNiAyLjY4NiA2IDUuOTk2Wk0xMyA0OS45OThhNiA2IDAgMSAxLTEyIDAgNiA2IDAgMCAxIDYtNS45OTVjMy4zMTUgMCA2IDIuNjg1IDYgNS45OTVabTAgMCIgc3R5bGU9ImZpbGw6bm9uZTtzdHJva2Utd2lkdGg6MjtzdHJva2UtbGluZWNhcDpidXR0O3N0cm9rZS1saW5lam9pbjptaXRlcjtzdHJva2U6I2ZmZjtzdHJva2Utb3BhY2l0eToxO3N0cm9rZS1taXRlcmxpbWl0OjQ7IiB0cmFuc2Zvcm09InNjYWxlKC40MjE4OCAuNDI0NzgpIiAvPjxwYXRoIGQ9Im05Mi41MzcgNTQuNzk5IDktMTUuNTg3IiBzdHlsZT0iZmlsbDpub25lO3N0cm9rZS13aWR0aDozO3N0cm9rZS1saW5lY2FwOmJ1dHQ7c3Ryb2tlLWxpbmVqb2luOm1pdGVyO3N0cm9rZTojZmZmO3N0cm9rZS1vcGFjaXR5OjE7c3Ryb2tlLW1pdGVybGltaXQ6NDsiIHRyYW5zZm9ybT0ic2NhbGUoLjQyMTg4IC40MjQ3OCkiIC8+PHBhdGggZD0iTTEwOSAzMy45OTdhNSA1IDAgMSAxLTEwIDAgNC45OTcgNC45OTcgMCAwIDEgNS00Ljk5M2MyLjc2IDAgNSAyLjIzNSA1IDQuOTkzWk02NSAxMDcuMDA0YTQuOTk3IDQuOTk3IDAgMCAxLTUgNC45OTQgNC45OTcgNC45OTcgMCAxIDEgMC05Ljk5NiA1IDUgMCAwIDEgNSA1LjAwMlpNMzEgODZhNCA0IDAgMSAxLTggMCA0IDQgMCAxIDEgOCAwWk0xMjcgNzIuMDA0YTMuOTkgMy45OSAwIDAgMS00IDMuOTkxYy0yLjIxMyAwLTQtMS43ODQtNC0zLjk5IDAtMi4yMTcgMS43ODctNCA0LTRzNCAxLjc4MyA0IDRaTTEwOSAxMDVhNCA0IDAgMSAxLTggMCA0IDQgMCAxIDEgOCAwWk0yOSAxNy45OTdjMCAyLjIxNi0xLjc4NyA0LTQgNHMtNC0xLjc4NC00LTRhNCA0IDAgMSAxIDggMFptMCAwIiBzdHlsZT0iZmlsbDpub25lO3N0cm9rZS13aWR0aDoyO3N0cm9rZS1saW5lY2FwOmJ1dHQ7c3Ryb2tlLWxpbmVqb2luOm1pdGVyO3N0cm9rZTojZmZmO3N0cm9rZS1vcGFjaXR5OjE7c3Ryb2tlLW1pdGVybGltaXQ6NDsiIHRyYW5zZm9ybT0ic2NhbGUoLjQyMTg4IC40MjQ3OCkiIC8+PHBhdGggZD0iTTcyIDUyLjVoNy4wNzRNNDcgNjkuNTAzaDEyLjA3NCIgY2xhc3M9Im1vbC1oaWdobGlnaHQiIHN0eWxlPSJmaWxsOm5vbmU7c3Ryb2tlLXdpZHRoOjU7c3Ryb2tlLWxpbmVjYXA6YnV0dDtzdHJva2UtbGluZWpvaW46bWl0ZXI7c3Ryb2tlOnZhcigtLW1vbC1oaWdobGlnaHQtY29sb3IsIHJnYig1Ljg4MjM1MyUsNTIuOTQxMTc5JSw5My43MjU0OTElKSk7c3Ryb2tlLW9wYWNpdHk6dmFyKC0tbW9sLWhpZ2hsaWdodC1vcGFjaXR5LCAxKTtzdHJva2UtbWl0ZXJsaW1pdDo0OyIgdHJhbnNmb3JtPSJzY2FsZSguNDIxODggLjQyNDc4KSIgLz48cGF0aCBkPSJtMjQuMDQ3IDI5LjUyMyAxLjI2NS0yLjAyM3Y0LjA0N1pNMzEuMjE5IDIyLjNsLTEuMjY2IDIuMDI0di00LjA0N1ptMCAwIiBzdHlsZT0ic3Ryb2tlOm5vbmU7ZmlsbC1ydWxlOm5vbnplcm87ZmlsbDojZmZmO2ZpbGwtb3BhY2l0eToxOyIgLz48L3N2Zz4=)

Metabolite annotation

Submityour high-resolution imaging mass spectrometry data to our
high-throughput metabolite annotation engine.

*![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdib3g9IjAgMCAxMDI0IDEwMjQiPjxwYXRoIGZpbGw9ImN1cnJlbnRDb2xvciIgZD0iTTE5MiA3MzZoNjQwVjEyOEgyNTZhNjQgNjQgMCAwIDAtNjQgNjR2NTQ0em02NC02NzJoNjA4YTMyIDMyIDAgMCAxIDMyIDMydjY3MmEzMiAzMiAwIDAgMS0zMiAzMkgxNjBsLTMyIDU3LjUzNlYxOTJBMTI4IDEyOCAwIDAgMSAyNTYgNjR6IiAvPjxwYXRoIGZpbGw9ImN1cnJlbnRDb2xvciIgZD0iTTI0MCA4MDBhNDggNDggMCAxIDAgMCA5Nmg1OTJ2LTk2SDI0MHptMC02NGg2NTZ2MTYwYTY0IDY0IDAgMCAxLTY0IDY0SDI0MGExMTIgMTEyIDAgMCAxIDAtMjI0em0xNDQtNjA4djI1MC44OGw5Ni03Ni44IDk2IDc2LjhWMTI4SDM4NHptLTY0LTY0aDMyMHYzODEuNDRhMzIgMzIgMCAwIDEtNTEuOTY4IDI0Ljk2TDQ4MCAzODRsLTEwOC4wMzIgODYuNEEzMiAzMiAwIDAgMSAzMjAgNDQ1LjQ0VjY0eiIgLz48L3N2Zz4=)*

Explore the knowledgebase

Browseannotations from all datasets using our interactive interface.
Search and compare your annotations with those from the community.

*![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdib3g9IjAgMCAxMDI0IDEwMjQiPjxwYXRoIGZpbGw9ImN1cnJlbnRDb2xvciIgZD0iTTUxMiA2NGg2NHYxOTJoLTY0VjY0em0wIDU3Nmg2NHYxOTJoLTY0VjY0MHpNMTYwIDQ4MHYtNjRoMTkydjY0SDE2MHptNTc2IDB2LTY0aDE5MnY2NEg3MzZ6TTI0OS44NTYgMTk5LjA0bDQ1LjI0OC00NS4xODRMNDMwLjg0OCAyODkuNiAzODUuNiAzMzQuODQ4IDI0OS44NTYgMTk5LjEwNHpNNjU3LjE1MiA2MDYuNGw0NS4yNDgtNDUuMjQ4IDEzNS43NDQgMTM1Ljc0NC00NS4yNDggNDUuMjQ4TDY1Ny4xNTIgNjA2LjR6TTExNC4wNDggOTIzLjIgNjguOCA4NzcuOTUybDMxNi44LTMxNi44IDQ1LjI0OCA0NS4yNDgtMzE2LjggMzE2Ljh6TTcwMi40IDMzNC44NDggNjU3LjE1MiAyODkuNmwxMzUuNzQ0LTEzNS43NDQgNDUuMjQ4IDQ1LjI0OEw3MDIuNCAzMzQuODQ4eiIgLz48L3N2Zz4=)*

Get going fast

Head to the uploadpage to submit a dataset, or try our interactive
tutorialsif it is your first visit and you would like to get up to
speed.

*![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdib3g9IjAgMCAxMDI0IDEwMjQiPjxwYXRoIGZpbGw9ImN1cnJlbnRDb2xvciIgZD0ibTUxMiA3NDcuODQgMjI4LjE2IDExOS45MzZhNi40IDYuNCAwIDAgMCA5LjI4LTYuNzJsLTQzLjUyLTI1NC4wOCAxODQuNTEyLTE3OS45MDRhNi40IDYuNCAwIDAgMC0zLjUyLTEwLjg4bC0yNTUuMTA0LTM3LjEyTDUxNy43NiAxNDcuOTA0YTYuNCA2LjQgMCAwIDAtMTEuNTIgMEwzOTIuMTkyIDM3OS4wNzJsLTI1NS4xMDQgMzcuMTJhNi40IDYuNCAwIDAgMC0zLjUyIDEwLjg4TDMxOC4wOCA2MDYuOTc2bC00My41ODQgMjU0LjA4YTYuNCA2LjQgMCAwIDAgOS4yOCA2LjcyTDUxMiA3NDcuODR6TTMxMy42IDkyNC40OGE3MC40IDcwLjQgMCAwIDEtMTAyLjE0NC03NC4yNGwzNy44ODgtMjIwLjkyOEw4OC45NiA0NzIuOTZBNzAuNCA3MC40IDAgMCAxIDEyOCAzNTIuODk2bDIyMS43Ni0zMi4yNTYgOTkuMi0yMDAuOTZhNzAuNCA3MC40IDAgMCAxIDEyNi4yMDggMGw5OS4yIDIwMC45NiAyMjEuODI0IDMyLjI1NmE3MC40IDcwLjQgMCAwIDEgMzkuMDQgMTIwLjA2NEw3NzQuNzIgNjI5LjM3NmwzNy44ODggMjIwLjkyOGE3MC40IDcwLjQgMCAwIDEtMTAyLjE0NCA3NC4yNEw1MTIgODIwLjA5NmwtMTk4LjQgMTA0LjMyeiIgLz48L3N2Zz4=)*

Go Pro

Unlock private uploads and dedicated support by upgrading toMETASPACE
Pro.

## Stats

#### Join the community

### 283

### 6,277

#### Groups

#### Users

#### Pushing the science

### 426

#### Publications

#### Explore

### 20,495

#### Datasets

## METASPACE platforms

As of November 3rd 2025, the METASPACE platform splitted into two
different platforms, **METASPACE Academic and METASPACE Pro**. METASPACE
Academic supports public dataset submissions, while METASPACE Pro
handles private dataset submissions. Both platforms host the same engine
for metabolite annotation of imaging mass spectrometry data.

METASPACE Academic is ideal for open-science projects where the data can
be shared publicly with the community, while METASPACE Pro is ideal for
users who need to keep their datasets private and need additional
dedicated support.

The METASPACE Academic platform is developed by software engineers, data
scientists and mass spectrometrists from the [Alexandrov team at
UCSD](https://ateam.bio/), while METASPACE Pro is offered as a
subscription-based service from Metacloud Inc.

To learn more about the reasoning behind splitting METASPACE into
separate platforms, and to understand their similarities and
differences, check out more information [here](/split).

If you still have questions about both platforms, check out our [FAQ
page](/faq) to understand more about how it works.

## Getting started

1. Sign up to create your account if you haven't already.2. [Take our
interactive introductory tours](/learn) to get familiar with browsing
datasets and annotations.3. [Explore public datasets](/datasets) in our
public knowledgebase.4. When you are ready to [upload your own
dataset](/upload), [create a project](/projects) first (recommended) to
keep your work organized.5. [Upload your dataset](/upload) and link it
to your project.6. Working in a team? [Create a group](/groups) to
manage and share your projects and datasets.7. If you plan to submit
multiple datasets that need to remain private, explore our [METASPACE
Pro plans](/plans).

## Community engagement

Join METASPACE [community
discussions](https://github.com/metaspace2020/metaspace/discussions/categories/q-a)
, where you can ask questions, [suggest features](/feature-requests),
share ideas, and get help from the METASPACE team and other users.

If you’re finding METASPACE platforms useful, help us grow the community
by sharing it with your colleagues and collaborators.

### How should I cite METASPACE?

Please cite our publication ([Palmer et al., 2017, Nature
Methods](http://www.nature.com/nmeth/journal/v14/n1/full/nmeth.4072.html))
and refer to <https://metaspace2020.org>. For more information, check
out [our methods and related publications](/publications#ours).

If you are preparing a scientific publication based on METASPACE
annotations, create a[project](/projects) and follow the ‘Scientific
Publishing’ workflow.

## Learn more and get in touch

Whether you're continuing with METASPACE Academic or exploring METASPACE
Pro service, you can find more information below.

Continue using [METASPACE Academic](/)

Explore [METASPACE Pro plans](/plans)

Check out our [FAQ page](/faq) for more information

If you still have questions or would like to share feedback, please
start by visiting our [Learn section](/learn) and [Discussions
forum](https://github.com/metaspace2020/metaspace/discussions) where you
might find the answers you need. If you'd like to provide feedback or
reach out directly, visit our [contact page](/contact) for more options.

## Funding

We acknowledge funding from the following sources:

- ![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHdpZHRoPSIxMDciIGhlaWdodD0iNjciIGZpbGw9Im5vbmUiIHZpZXdib3g9IjAgMCAxMDcgNjciIGFsdD0iTklIIj48cGF0aCBmaWxsPSIjQzMxRTNFIiBkPSJNMTA2LjggMzMuMyA5MS4yIDUuNGMtMi0zLjYtNC40LTUuNS04LTUuNGgtNC4zbDE2IDI4LjkgMi40IDQuMy0yLjQgNC4zLTE2LjIgMjkuMmg0LjRjMy41LjEgNi0xLjggOC01LjR6IiAvPjxwYXRoIGZpbGw9IiM1ODVCNUUiIGQ9Ik03NC4yIDBINS40QzIuNCAwIDAgMi40IDAgNS40djU1LjljMCAzIDIuNCA1LjQgNS40IDUuNGg2OC43bDE4LjUtMzMuNHpNMzQuNCA0OC4zaC01LjVMMTUuMiAyNi40djIxLjlIMTBWMTguNWg1LjdsMTMuNyAyMnYtMjJoNXptMTAuNC4xaC01LjJWMTguNWg1LjJ6bTI0LjMgMFYzNUg1NS40djEzLjRoLTUuMlYxOC41aDUuMnYxMS45SDY5VjE4LjVoNS4ydjI5LjhoLTUuMXoiIC8+PC9zdmc+)

  **National Cancer InstituteNCI and National Institute of Diabetes and
  Digestive and KidneyNIDDK**  
  under grant
  agreements[U24CA299590](https://reporter.nih.gov/project-details/11113690)/[U01DK114920](https://reporter.nih.gov/search/autOmWkuI0SYLQaPpCTUzg/project-details/11174318)

- ![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHhtbG5zOnhsaW5rPSJodHRwOi8vd3d3LnczLm9yZy8xOTk5L3hsaW5rIiB3aWR0aD0iODEwIiBoZWlnaHQ9IjU0MCIgdmlld2JveD0iMCAwIDgxMCA1NDAiIGFsdD0iRVUiPjxkZXNjPkV1cm9wZWFuIGZsYWc8L2Rlc2M+PGRlZnM+PGcgaWQ9ImUiPjxnIGlkPSJiIj48cGF0aCBpZD0iYSIgZD0iTTAgMHYxaC41eiIgdHJhbnNmb3JtPSJyb3RhdGUoMTggMy4xNTcgLS41KSIgLz48dXNlIHhsaW5rOmhyZWY9IiNhIiB0cmFuc2Zvcm09InNjYWxlKC0xIDEpIiAvPjwvZz48ZyBpZD0iZCI+PHVzZSB4bGluazpocmVmPSIjYiIgdHJhbnNmb3JtPSJyb3RhdGUoNzIpIiAvPjx1c2UgeGxpbms6aHJlZj0iI2IiIHRyYW5zZm9ybT0icm90YXRlKDE0NCkiIC8+PC9nPjx1c2UgeGxpbms6aHJlZj0iI2QiIHRyYW5zZm9ybT0ic2NhbGUoLTEgMSkiIC8+PC9nPjwvZGVmcz48cGF0aCBmaWxsPSIjMDM5IiBkPSJNMCAwaDgxMHY1NDBIMHoiIC8+PGcgZmlsbD0iI2ZjMCIgdHJhbnNmb3JtPSJtYXRyaXgoMzAgMCAwIDMwIDQwNSAyNzApIj48dXNlIHhsaW5rOmhyZWY9IiNlIiB5PSItNiIgLz48dXNlIHhsaW5rOmhyZWY9IiNlIiB5PSI2IiAvPjxnIGlkPSJmIj48dXNlIHhsaW5rOmhyZWY9IiNlIiB4PSItNiIgLz48dXNlIHhsaW5rOmhyZWY9IiNlIiB0cmFuc2Zvcm09InJvdGF0ZSgtMTQ0IC0yLjM0NCAtMi4xMSkiIC8+PHVzZSB4bGluazpocmVmPSIjZSIgdHJhbnNmb3JtPSJyb3RhdGUoMTQ0IC0yLjExIC0yLjM0NCkiIC8+PHVzZSB4bGluazpocmVmPSIjZSIgdHJhbnNmb3JtPSJyb3RhdGUoNzIgLTQuNjYzIC0yLjA3NikiIC8+PHVzZSB4bGluazpocmVmPSIjZSIgdHJhbnNmb3JtPSJyb3RhdGUoNzIgLTUuMDc2IC41MzQpIiAvPjwvZz48dXNlIHhsaW5rOmhyZWY9IiNmIiB0cmFuc2Zvcm09InNjYWxlKC0xIDEpIiAvPjwvZz48L3N2Zz4=)

  **European Union Horizon2020 and Horizon Europe Programs**  
  under grant
  agreements[634402](https://cordis.europa.eu/project/id/634402)/[773089](https://cordis.europa.eu/project/id/773089)/[825184](https://cordis.europa.eu/project/id/773089)/[101092644](https://cordis.europa.eu/project/id/101092644)/[101092646](https://cordis.europa.eu/project/id/101092646)

![](data:image/svg+xml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIGNsYXNzPSJpY29uLWNsb3NlIGgtNiB3LTYgZmlsbC1jdXJyZW50IHRleHQtYmx1ZS0xMDAiIHZpZXdib3g9IjAgMCAyNCAyNCI+PHBhdGggZmlsbC1ydWxlPSJldmVub2RkIiBkPSJNMTUuNzggMTQuMzZhMSAxIDAgMCAxLTEuNDIgMS40MmwtMi44Mi0yLjgzLTIuODMgMi44M2ExIDEgMCAxIDEtMS40Mi0xLjQybDIuODMtMi44Mkw3LjMgOC43YTEgMSAwIDAgMSAxLjQyLTEuNDJsMi44MyAyLjgzIDIuODItMi44M2ExIDEgMCAwIDEgMS40MiAxLjQybC0yLjgzIDIuODMgMi44MyAyLjgyeiIgY2xhc3M9InNlY29uZGFyeSIgLz48L3N2Zz4=)

We use cookies to enhance your experience. By continuing to visit this
site you agree to our use of cookies. Learn more

## Session Info

``` r

sessionInfo()
```

    ## R version 4.6.2 (2026-10-29)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] kableExtra_1.4.1       knitr_1.52             viridis_0.6.5         
    ##  [4] viridisLite_0.4.3      EnhancedVolcano_1.30.0 ggrepel_0.9.8         
    ##  [7] ggplot2_4.0.5          dplyr_1.2.1            Seurat_6.0.1          
    ## [10] SeuratObject_5.4.0     sp_2.2-4               Cardinal_3.14.0       
    ## [13] S4Vectors_0.50.3       ProtGenerics_1.44.0    BiocGenerics_0.58.1   
    ## [16] generics_0.1.4         BiocParallel_1.46.0    SpaMTP_1.2.0          
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] RColorBrewer_1.1-3  rstudioapi_0.19.0   jsonlite_2.0.0     
    ##   [4] magrittr_2.0.5      farver_2.1.2        rmarkdown_2.32     
    ##   [7] fs_2.1.0            ragg_1.5.2          vctrs_0.7.3        
    ##  [10] memoise_2.0.1       htmltools_0.5.9     curl_8.2.0         
    ##  [13] sass_0.5.0          sctransform_0.4.3   parallelly_1.50.0  
    ##  [16] KernSmooth_2.23-27  bslib_0.12.0        htmlwidgets_1.6.4  
    ##  [19] desc_1.4.3          ica_1.0-3           plyr_1.8.9         
    ##  [22] plotly_4.12.1       cachem_1.1.0        whisker_0.4.1      
    ##  [25] igraph_2.3.4        mime_0.13           lifecycle_1.0.5    
    ##  [28] pkgconfig_2.0.3     Matrix_1.7-6        R6_2.6.1           
    ##  [31] fastmap_1.2.0       future_1.83.0       shiny_1.15.0       
    ##  [34] digest_0.6.39       patchwork_1.3.2     RSpectra_0.16-2    
    ##  [37] irlba_2.4.1         textshaping_1.1.0   labeling_0.4.3     
    ##  [40] progressr_1.1.0     httr_1.4.9          compiler_4.6.2     
    ##  [43] proxy_0.4-29        withr_3.0.3         S7_1.0.1           
    ##  [46] DBI_1.4.0           fastDummies_1.7.6   MASS_7.3-66        
    ##  [49] classInt_0.4-11     tools_4.6.2         units_1.0-1        
    ##  [52] otel_0.3.0          httpuv_1.6.17       future.apply_1.21.0
    ##  [55] glue_1.8.1          nlme_3.1-171        promises_1.5.0     
    ##  [58] grid_4.6.2          sf_1.1-4            Rtsne_0.17         
    ##  [61] cluster_2.1.8.3     reshape2_1.4.5      gtable_0.3.6       
    ##  [64] class_7.3-24        tidyr_1.3.2         data.table_1.18.6.1
    ##  [67] xml2_1.6.0          RcppAnnoy_0.0.23    RANN_2.6.3         
    ##  [70] pillar_1.11.1       stringr_1.6.0       spam_2.11-4        
    ##  [73] RcppHNSW_0.7.0      limma_3.68.5        later_1.4.8        
    ##  [76] lattice_0.23-1      tidyselect_1.2.1    CardinalIO_1.10.0  
    ##  [79] pbapply_1.7-5       downlit_0.4.5       gridExtra_2.3.1    
    ##  [82] matter_2.14.0       svglite_2.2.2       scattermore_1.2    
    ##  [85] xfun_0.63           pls_2.9-0           Biobase_2.72.0     
    ##  [88] statmod_1.5.2       matrixStats_1.5.0   stringi_1.8.9      
    ##  [91] yaml_2.3.12         evaluate_1.0.5      codetools_0.2-20   
    ##  [94] tibble_3.3.1        cli_3.6.6           uwot_0.2.5         
    ##  [97] ontologyIndex_2.12  reticulate_1.47.0   xtable_1.8-8       
    ## [100] systemfonts_1.3.5   jquerylib_0.1.4     Rcpp_1.1.2         
    ## [103] globals_0.20.0      zeallot_0.2.0       png_0.1-9          
    ## [106] parallel_4.6.2      pkgdown_2.2.1       dotCall64_1.2      
    ## [109] listenv_1.1.0       scales_1.4.0        ggridges_0.5.7     
    ## [112] e1071_1.7-17        purrr_1.2.2         rlang_1.3.0        
    ## [115] cowplot_1.2.0       shinyjs_2.1.1
