<a id="top"></a>

# SAHA: Custom Database Workflow

**Authors:** Dom Acri, Richard Mustaklem, Liam Horan-Portelance  
**Date:** 2024-11-14


## Table of Contents # include a top up

- [Custom Marked-Based Analysis](#Marker-Based-Analysis)
  - [Formatting our Database](Formatting-our-Database)
  - [Creating SAHA Object](#creating-saha-object)
  - [SAHA Main Workflow](#SAHA-main-workflow)
  - 
- [Custom Marker-Free Analysis](#Marker-Free-Analysis)
- [Study to Study: Combining Markers and AvgExp in Custom](#Study-To-Study) 

If you haven't already installed SAHA and its dependencies, please refer to the [main SAHA Vignette](https://github.com/neurogenetics/SAHA/wiki/SAHA-Main-Workflow). 

This vignette demonstrates how to use the SAHA package to analyze single-cell data by integrating **custom** cell-type markers from external **marker-based databases**, such as [PanglaoDB](https://panglaodb.se/). We will guide you through setting up a custom database, creating a SAHA object, initializing markers, investigating cluster similarity, tuning markers, and performing marker-based analysis. Marker-Free analysis has not yet been integrated for custom database comparison. 

# Marker-Based Analysis
[🔝 Return to Top](#top)

For this tutorial, we will use [PanglaoDB](https://panglaodb.se/markers.html?cell_type=%27choose%27) as a TSV file. Grab the TSV file off the webstie and download it. Once you locate your downloaded database, read it in. Below shows how to read in PanglaoDB and then how to properly change the column names for SAHA. 

### Loading Libraries and Data

First, load the necessary libraries and the datasets required for analysis. The script to recreate this Seurat object and corresponding markers can be found [here](https://github.com/neurogenetics/SAHA/wiki/1-Preparing-Seurat-Object-for-SAHA).

```{r, message=FALSE}
library(SAHA)
seurat_obj <- readRDS("saha_vignette_seurat_object.rds")
cluster_markers <- read.csv("saha_vignette_cluster_markers_res0.5.csv")
panglaodb <- read.delim("PanglaoDB_markers_27_Mar_2020.tsv",sep = "\t",header = T)
```

### Formatting our Database
[🔝 Return to Top](#top)

Let's see what inside our custom database. 

```{r}
colnames(panglaodb)
```
`"species" "official.gene.symbol" "cell.type" "nicknames" "ubiquitousness.index" "product.description" "gene.type" "canonical.marker" "germ.layer" "organ" "sensitivity_human" "sensitivity_mouse" "specificity_human" "specificity_mouse"`

Notice that this database has a variety of data to sort from, specifically the 'organ' column. Since we are using 10X brain data, we need to subset our database. If you do not match your queried markers to a proper database you will not get meaningful annotations, if any at all. 

```{r}
# Subset by your organ of interest
panglaodb_subset <- subset(panglaodb, organ == "Brain")
```
Next, we need to format the database to make sure SAHA can grab the correct data. 

- Ensure there is a column named "SYMBOL" that contains the gene names or symbols. We will rename 'official.gene.symbol' to SYMBOL.
- Ensure there is a column named "cluster" with different cell labels. We will rename 'cell.type' to cluster. The cell.type column contains cell types such as 'Acinar cell'.
- Ensure there is a column named 'gene' that contains the gene names or symbols. Since this database only had official gene symbols, we will simply make a new gene column. 

Some custom databases may include both "gene" and "SYMBOL" columns, which can contain either similar or different information. In this example, they are going to be the same.

In any case, all three columns—**gene**, **SYMBOL**, and **cluster**—are **required**. It is completely fine if SYMBOL and gene are the same or different information (needs double checking at some point).

```{r, results='hide'}
colnames(panglaodb_subset)[2] <- "SYMBOL"

colnames(panglaodb_subset)[3] <- "cluster"

# Creating gene column
panglaodb_subset$gene <- panglaodb_subset$SYMBOL
```

## Creating SAHA object
[🔝 Return to Top](#top)

After formatting the database of interest, we can compare our markers to the database.

- query = the markers of your dataset you want to annotate

- db = your customized (and properly formatted) database

- data_type = "Markers" (we do not yet have AvgExp or Both formatted for custom databases)

```{r,results='hide'}
ann=Create_SAHA_object(query = cluster_markers,
                       db = panglaodb_subset,
                       data_type = "Markers")
```

Sometimes you may run into warning that says:
  
<img width="722" height="94" alt="image" src="https://github.com/user-attachments/assets/fc332aca-30de-42d4-947c-f4d5a1be0d24" />

We can view why this error occurs by running the code below:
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

Now we need to recreate our `ann` object with correct capitalization. To view the information stored in `ann`, simply call it. At this point, no analyses should have been performed, and the data type should be "Markers" only.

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
[🔝 Return to Top](#top)

If you have any questions over the next steps, please check the [main workflow](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow) or [troubleshooting](https://github.com/neurogenetics/SAHA/wiki/5-Troubleshooting) pages. We will now run through a standard SAHA Markers analysis.

```{r}
ann=Initialize_Markers(ann)
ann=Tune_Markers(ann = ann,method = "relative",method_value = 0.75,method_var = "avg_log2FC",set = "query")
ann=Run_Marker_Based(ann)
ann=Create_MarkerBased_Viz(ann) 
ann@results$marker_based$dotplot_all
```

<img width="800" height="600" alt="image" src="https://github.com/user-attachments/assets/f0278fd1-9f0b-4a7c-8de8-86ebcc5a271a" />


Thank you for using SAHA and if you have any questions, please feel free to open an issue on neurogenetics/SAHA.


# Study to Study
[🔝 Return to Top](#top)
</div>