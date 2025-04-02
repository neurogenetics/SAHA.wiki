
## Table of Contents
- [Installation](#installation)
- [Test Data](#test-data)
- [Quickstart](#quickstart)

</div>

## Installation

This package requires the following R packages:

ape, circlize, ComplexHeatmap, corrplot, dendextend, dplyr, eulerr, ggh4x, ggpubr, ggrepel, methods, reshape2, Seurat, testthat, and vegan.

All dependencies will be installed automatically with SAHA, but if any fail, you may need to install them manually.

**Install development version from github using devtools**

You can install the development version of SAHA like so:

```{r, eval=FALSE}
library(devtools)
devtools::install_github("neurogenetics/SAHA")
#Optional download if you are going to use default databases
devtools::install_github("neurogenetics/SAHAdata")
```

*Upon stable release, instructions for CRAN installation will be posted here.*

## Test Data

For the purpose of this vignette, we will be using a demo dataset from 10x Genomics: [5k Adult Mouse Brain Nuclei Dataset](https://www.10xgenomics.com/datasets/5k-adult-mouse-brain-nuclei-isolated-with-chromium-nuclei-isolation-kit-3-1-standard). This dataset was processed with Seurat and prepared for SAHA, for more information please refer to our [Preparing a Seurat Object for SAHA](https://github.com/neurogenetics/SAHA/wiki/1-Preparing-Seurat-Object-for-SAHA).


## Quickstart

For those wanting a one-click annotation, quickstart options will output the summary level results of either Marker-based or Marker-free analysis.

_Note_: The SAHA team only recommends using this option for quick data exploration, as users generally yield better results through a more manual annotation approach.

```{r}
library(SAHA)
library(SAHAdata) #required if using ABC data
data("ABC_meta")
data("CB_Markers") #allen brain atlas markers from cerebellum
data("CB_AvgExp") #allen brain atlas avgExp from cerebellum
meta = ABC_meta
query_Markers = read.csv("/PATH/to/test_markers.csv")
query_AvgExp = read.csv("/PATH/to/test_avgexp.csv") 
```

Now that we have loaded our databases and query datasets, we can run a quick version of SAHA. Below is a marker-based analysis. 

```{r, fig.width=7.5, fig.height=7}
## Quickstart to Marker-based dotplot
SAHA(query = query_Markers, db = CB_Markers,meta = meta, data_type = "Markers")
```

This first type of SAHA analysis uses a marker-based annotation approach which outputs significantly enriched clusters with their corresponding cell type. In this example, we can see cluster 0 is strongly representing Oligodendrocytes within the Allen Brain Atlas database. Additionally, SAHA is also capable of performing a marker-free analysis, as shown below. 

```{r, fig.width=7, fig.height=7}
#Quickstart to Marker-free heatmap
SAHA(query = query_AvgExp, db = CB_AvgExp,meta = meta, data_type = "AvgExp")
```

The second type of analysis is a marker-free approach. (insert info here)

