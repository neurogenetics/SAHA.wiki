# SAHA: Custom Database Workflow

**Authors:** Dom Acri, Richard Mustaklem, Liam Horan-Portelance  
**Date:** 2024-11-14


## Table of Contents

- [Setup](#setup)
- [Creating SAHA Object](#creating-saha-object)
- [Marked-Based Analysis](#analysis)
- [Study to Study: Combining Markers and AvgExp in Custom](#study-to-study) #coming soon!


## Overview

If you haven't already installed SAHA and its dependencies, please refer to the [main SAHA Vignette](https://github.com/neurogenetics/SAHA/wiki/SAHA-Main-Workflow). 

This vignette demonstrates how to use the SAHA package to analyze single-cell data by integrating **custom** cell-type markers from external **marker-based databases**, such as [PanglaoDB](https://panglaodb.se/). We will guide you through setting up a custom database, creating a SAHA object, initializing markers, investigating cluster similarity, tuning markers, and performing marker-based analysis.

For this tutorial, we will use [PanglaoDB](https://panglaodb.se/markers.html?cell_type=%27choose%27) as a TSV file. Grab the TSV file off the webstie and download it. Once you locate your downloaded database, read it in. Below shows how to read in PanglaoDB and then how to properly change the column names for SAHA. 


First, load the necessary libraries and the datasets required for analysis. The script to recreate this Seurat object and corresponding markers can be found [here](https://github.com/neurogenetics/SAHA/wiki/1-Preparing-Seurat-Object-for-SAHA).

## Loading Libraries and Data

```{r, message=FALSE}
library(SAHA)
seurat_obj <- readRDS("saha_vignette_seurat_object.rds")
cluster_markers <- read.csv("saha_vignette_cluster_markers_res0.5.csv")
panglaodb <- read.delim("PanglaoDB_markers_27_Mar_2020.tsv",sep = "\t",header = T)
```
Let's see what inside our custom database. 

```{r}
colnames(panglaodb)
```
`"species" "official.gene.symbol" "cell.type" "nicknames" "ubiquitousness.index" "product.description" "gene.type" "canonical.marker" "germ.layer" "organ" "sensitivity_human" "sensitivity_mouse" "specificity_human" "specificity_mouse"`

Notice that this database has a variety of data to sort from, specifically the 'organ' column. Since we are interested in Brain data, we subset the database. Be sure you filter your databses to match your dataset!  Otherwise you will not get meaningful annotations, if any at all. 

```{r}
# Subset by your organ of interest
panglaodb_subset <- subset(panglaodb, organ == "Brain")
```

Next, we need to format the database to make sure SAHA can grab the correct data. 

- Ensure there is a column named "SYMBOL" that contains the gene names or symbols. We will rename 'official.gene.symbol' to SYMBOL.
- Ensure there is a column named "cluster" with different cell labels. Some databases may include both "gene" and "SYMBOL" columns, which can contain either similar or different information. In this case, they are the case. 

In any case, all three columns—**gene**, **SYMBOL**, and **cluster**—are **required**. It is completely fine if SYMBOL and gene are the same or different information (needs double checking at some point).

```{r, results='hide'}
colnames(panglaodb_subset)[2] <- "SYMBOL"

colnames(panglaodb_subset)[3] <- "cluster"

# Creating gene column
panglaodb_subset$gene <- panglaodb_subset$SYMBOL
```

## Creating SAHA object

After formatting the database of interest, we can compare our markers to the database.

```{r,results='hide'}
ann=Create_SAHA_object(query = cluster_markers,
                       db = panglaodb_subset,
                       data_type = "Markers")
```

Sometimes you may run into warning that says:
  
`In Create_SAHA_object(query = cluster_markers, db = panglaodb_subset,  : 
SAHA did not detect any matching genes between your query and your database of interest.
Your data has still been processed.
Please refer to the troubleshooting vignette.`


We can view this error below:
```{r}
head(ann@query$Markers$gene)
```

`[1] "St18"  "Prr5l" "Neat1" "Mog"   "Mag"   "Aspa" `

```{r}
head(panglaodb_subset$gene)
```

`[1] "TH"      "DDC"     "DBH"     "PNMT"    "SLC18A2" "NPFF" `


You should be able to see the error now. The reason this occurs for us in this example is that our gene names in PanglaoDB are fully capitalized whereas our dataset has proper capitalization. To fix this, simply change your dataset or your database to match the other. 

```{r}
library(stringr)
panglaodb_subset$gene <- str_to_title(tolower(panglaodb_subset$gene))
head(panglaodb_subset$gene)
```

`[1] "Th"      "Ddc"     "Dbh"     "Pnmt"    "Slc18a2" "Npff" `

Now we need to recreate out `ann` object with correct overlapping. To view the information stored in `ann`, simply call it. At this point, no analyses should have been performed, and the data type should be "Markers" only.

```{r}
ann=Create_SAHA_object(query = cluster_markers,
                       db = panglaodb_subset,
                       data_type = "Markers") 
```

`You have selected to load Query and DB marker data.
Loaded database contains 34 unique cell types.
Loaded query dataset contains 24 unique clusters.`



```{r}
ann
```

`SAHA 
  Data Type: Markers 
  Description: 7226 query markers (24 clusters)
               1190 database markers (34 possible annotations)
  Analysis: none`

## SAHA main workflow

If you have any questions over the next steps, please check the mainworkflow or troubleshooting pages. We will now run through a standard SAHA Markers analysis.

```{r, fig.width=10, fig.height=8}
ann=Initialize_Markers(ann)
ann=Tune_Markers(ann = ann,method = "relative",method_value = 0.75,method_var = "avg_log2FC",set = "query")
ann=Run_Marker_Based(ann)
ann=Create_MarkerBased_Viz(ann) 
ann@results$marker_based$dotplot_all
```
Thank you for using SAHA and if you have any questions, please feel free to open an issue on neurogenetics/SAHA.
