# SAHA Pipeline Input Guide

This vignette uses a publicly available single-cell RNA sequencing dataset from 10x Genomics. To access the data, navigate [here](https://www.10xgenomics.com/datasets/5k-adult-mouse-brain-nuclei-isolated-with-chromium-nuclei-isolation-kit-3-1-standard) and search for 5k Adult Mouse Brain Nuclei Isolated with Chromium Nuclei Isolation Kit. You may need to create a free account to access the data. 

- Search for "5k Adult Mouse Brain Nuclei Isolated with Chromium Nuclei Isolation Kit"
- Select "Output and supplemental files"
- Select "Feature / cell matrix (filtered)"

Once you've downloaded this data, you should have a folder inside your zipped file called "filtered_feature_bc_matrix". This folder will be used in the following vignette to create our Seurat Object. 

## Creating our Seurat Object:
For users who prefer a hands-on approach, we have provided a full pipeline below. The following code was used to format our data for the SAHA Main Workflow.

### 1. Load necessary libraries
```{r, results ="hide", message=FALSE}
library(dplyr)
library(Seurat)
library(patchwork)
```

### 2. Read in the data
```{r, results ="hide", message=FALSE}
counts_data <- Read10X("path/to/filtered_feature_bc_matrix")
seurat_obj <- CreateSeuratObject(counts = counts_data, min.cells = 3, min.features = 200)
```

### 3. QC and Normalization
```{r, results ="hide", message=FALSE}
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA < 6000 & nCount_RNA < 30000 & percent.mt < 15)
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
```

### 4. Find Variable Features
```{r, results ="hide", message=FALSE}
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
```

### 5. Scaling and Linear Reduction
```{r, results ="hide", message=FALSE}
seurat_obj <- ScaleData(seurat_obj, features = rownames(seurat_obj))
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))
ElbowPlot(seurat_obj, ndims = 50)
```

### 6. Select # of Dimensions for Clustering
```{r, results ="hide", message=FALSE}
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:25)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
```

### 7. Find cluster markers
```{r, results ="hide", message=FALSE}
cluster_markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
```

### 8. Calculate average expression for each cluster
```{r, results ="hide", message=FALSE}
avg_exp <- AverageExpression(seurat_obj, assays = "RNA", slot = "data")
avg_exp_df <- data.frame(avg_exp)
```

### 9. Save the processed data
```{r, results ="hide", message=FALSE}
write.csv(avg_exp_df, file = "test_avgexp.csv", row.names = TRUE)
write.csv(cluster_markers, file = "test_markers.csv", row.names = FALSE)
saveRDS(seurat_obj, file = "test_seurat_object.rds")
```

You are done with data prep! Feel free to move onto [Step 2](https://github.com/neurogenetics/SAHA/wiki/2-Installation-&-Quickstart).

*This next step is not necessary, just used to automate part of the pipeline.*

For users already familiar with processing Seurat objects, and with the object preprocessed (including QC, normalization, and linear reduction), simply run Seurat2SAHA to extract both AverageExpression and FindAllMarkers data. SAHA provides an option to do this automatically, converting all necessary information from your Seurat object into SAHA inputs.

## Seurat2SAHA()
```{r, results ="hide", message=FALSE}
library(devtools)
devtools::install_github("neurogenetics/SAHA")
library(SAHA)
SAHA_input <- Seurat2SAHA(seurat_object, output = "Markers")
SAHA_input <- Seurat2SAHA(seurat_object, output = "AvgExp")
SAHA_input <- Seurat2SAHA(seurat_object, output = "Both")
```

Within the newly created SAHA_input, you will have data such as `SAHA_input$marker` and `SAHA_input$avgexp`. These inputs can be used in the [SAHA Main Workflow](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow/#1-create-object).

You will also have `SAHA_input$varfeat` as an input found [here](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow#2-initialize-object). 

The csv files will be used in the SAHA Main Workflow found [here](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow/#1-create-object) and the RDS file will be used [here](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow#2-initialize-object).
