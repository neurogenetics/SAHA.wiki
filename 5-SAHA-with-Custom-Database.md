# SAHA: Custom Database Workflow

**Authors:** Dom Acri, Richard Mustaklem, Liam Horan-Portelance  
**Date:** 2024-11-14


## Table of Contents

- [Setup](#setup)
- [Creating SAHA Object](#creating-saha-object)
- [Marked-Based Analysis](#analysis)
- [Study to Study: Combining Markers and AvgExp in Custom](#study-to-study) #coming soon!


## Overview

This vignette demonstrates how to use the SAHA package to analyze single-cell data by integrating **custom** cell-type markers from external **marker-based databases**, such as [PanglaoDB](https://panglaodb.se/). We will guide you through setting up a custom database, creating a SAHA object, initializing markers, investigating cluster similarity, tuning markers, and performing marker-based analysis.

If you haven't already installed SAHA and its dependencies, please refer to the [main SAHA Vignette](https://github.com/neurogenetics/SAHA/wiki/SAHA-Main-Workflow). 

## Loading Libraries and Data

First, load the necessary libraries and the datasets required for analysis.

```{r, message=FALSE}
library(SAHA)
```

Next, read in a Seurat object and a marker dataset. The script to recreate this Seurat object and corresponding markers can be found [here](https://github.com/username/repository/blob/main/SAHA/SAHA_seurat_obj.R).

```{r}
seurat_obj <- readRDS("saha_vignette_seurat_object.rds")
cluster_markers <- read.csv("saha_vignette_cluster_markers_res0.5.csv")
```

## Setup

For this tutorial, we will use [PanglaoDB](https://panglaodb.se/markers.html?cell_type=%27choose%27) as a TSV file. Once you locate your database, read it in. We will then format the database to ensure compatability with SAHA.

```{r}
panglaodb <- read.delim("PanglaoDB_markers_27_Mar_2020.tsv",sep = "\t",header = T)
```

Since we are interested in Brain data, we subset the database.

```{r}
# Subset by your organ of interest
panglaodb_subset <- subset(panglaodb, organ == "Brain")
```

Next, we need to format the database. Ensure there is a column named "SYMBOL" that contains the gene names or symbols, and a column named "cluster" with different cell labels. Some databases may include both "gene" and "SYMBOL" columns, which can contain either similar or different information. 

In either case, all three columns—**gene**, **SYMBOL**, and **cluster**—are **required**.

```{r, results='hide'}
colnames(panglaodb_subset)[2]
colnames(panglaodb_subset)[2] <- "SYMBOL"

colnames(panglaodb_subset)[3]
colnames(panglaodb_subset)[3] <- "cluster"

panglaodb_subset$gene <- panglaodb_subset$SYMBOL
```

## Creating SAHA object

After formatting the database of interest, we can compare our markers to the database.

```{r,results='hide'}
ann=Create_SAHA_object(query = cluster_markers,
                       db = panglaodb_subset,
                       data_type = "Markers")
```

To view the information stored in `ann`, simply call it. At this point, no analyses should have been performed, and the data type should be "Markers" only.

```{r}
ann 
```

## Initializing Markers

The next step in any marker-based SAHA analysis is initialize your markers. Initialize_markers() filters markers from query and database datasets based on specified thresholds. The default vales are:

- **p_thresh** = 0.05 (p-value)
- **FC_thresh** = 1.5 (Log base 2 Fold Change)
- **sens_thresh** = 0.25 (Sensitivity)
- **spec_thresh** = 0.75 (Specificity)

These values are the defaulted cutoff and you should alter them carefully.

```{r}
ann=Initialize_Markers(ann)
```

For any values you choose, you can view them under `ann@params`. Since we are working with **marker-based** data, they will be stored under `ann@params$markers`.

```{r, results='hide'}
ann@params$markers
```

## Analysis

Now that we have formatted our database and applied the proper thresholds the next step is to generate significant annotations.

This step may take the user some time to determine the best annotations for your specific experiment, so be sure to spend time examining the markers of each cluster in addition to analyzing these plots.

```{r, fig.width=6, fig.height=7}
ann=Run_Marker_Based(ann)
ann=Create_MarkerBased_Custom(ann) 
ann@results$marker_based
```

## Cluster Analysis

Finally, we can investigate specific clusters that interest us. We can view the cluster in two methods, "stacked" and "venn", as well as choosing a cell type to view which markers are representing that cell type (within "venn" option).

```{r, fig.width=6, fig.height=6}
Investigate_Marker_Based(ann,query_cluster = 6,plot = "stacked")
Investigate_Marker_Based(ann,query_cluster = 6,plot = "venn",db_cell_type = "Neurons")
```

## Study to Study

The same workflow can be followed if you would like to consider the exact annotation of another study to be your "database." The advantage with this approach is that in addition to running "marker-based" you may also run "marker-free." There are elements of this analysis that will be covered in [Multi-SAHA](https://github.com/neurogenetics/SAHA/wiki/6-Multi%E2%80%90SAHA), however a quick demo of how that could work is shown below:

```{r, fig.width=6, fig.height=6}
```



Thank you for using SAHA and if you have any questions, please feel free to open an issue on neurogenetics/SAHA.