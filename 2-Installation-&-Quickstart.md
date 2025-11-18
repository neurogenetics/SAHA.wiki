</div>

## Installation

Before you proceed with SAHA's pipeline, please make sure you have downloaded and installed SAHA to your pc.

This package requires the following R packages:
ape, circlize, ComplexHeatmap, corrplot, dendextend, dplyr, eulerr, forcats, ggh4x, ggplot2, ggpubr, ggrepel, reshape2, rmarkdown, Seurat, stringr, tibble, tidyr, and vegan.

All dependencies will be installed automatically with SAHA, but if any fail, you may need to install them manually.

**Install development version from github using devtools**

```{r, eval=FALSE}
library(devtools)
devtools::install_github("neurogenetics/SAHA")
#Recommended optional download if you are going to use default databases:
devtools::install_github("neurogenetics/SAHAdata")
```

## Test Data

This dataset was processed with Seurat and prepared for SAHA, for more information please refer to our [Preparing a Seurat Object for SAHA](https://github.com/neurogenetics/SAHA/wiki/1-Preparing-Seurat-Object-for-SAHA).

For users who prefer a more hands-on approach, please refer to our our [SAHA Main Workflow](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow).

For those wanting a one-click annotation, quickstart options will output the summary level results of either Marker-based, Marker-free analysis, or both.

## Quickstart

_Note_: The SAHA team only recommends using this option for quick data exploration, as users generally yield better results through a more manual annotation approach.

```{r}
library(SAHA)
library(SAHAdata) #required if using Allen Brain Cell (ABC) Atlas 
data("ABC_meta")
data("CB_Markers") #Allen Brain Cell (ABC) Atlas markers from cerebellum
data("CB_AvgExp") #Allen Brain Cell (ABC) Atlas avgExp from cerebellum
meta = ABC_meta
query_Markers = read.csv("/PATH/to/test_markers.csv")
query_AvgExp = read.csv("/PATH/to/test_avgexp.csv") 
```

We can run Quickstart() on our data, first viewing our marker-based analysis. 
This type of SAHA analysis uses a marker-based annotation approach which outputs significantly enriched clusters with their corresponding cell type. In this example, we can see cluster 0 is strongly representing Oligodendrocytes within the Allen Brain Atlas database. Additionally, SAHA is also capable of performing a marker-free analysis, as shown below. 
```{r, fig.width=7.5, fig.height=7}
## Quickstart to Marker-based dotplot
SAHA(query = query_Markers, db = CB_Markers,meta = meta, data_type = "Markers")
```

The marker-free annotation approach identifies significantly enriched clusters and assigns their corresponding cell types. Unlike the marker-based method, which relies on Fisher’s exact test, the marker-free analysis uses Pearson’s correlation. Both approaches provide fast, intuitive ways to annotate clusters and highlight which cell types they are most likely to represent.

```{r, fig.width=7, fig.height=7}
#Quickstart to Marker-free heatmap
SAHA(query = query_AvgExp, db = CB_AvgExp,meta = meta, data_type = "AvgExp")
```

For those wanting to run both analyses at the same time, the quickstart feature will no longer be useful and we encourage the users to use our guide found [here](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow)


