# SAHA Pipeline Input Guide



### Downloading data:
This vignette uses a publicly available single-cell RNA sequencing data from 10x Genomics. This data set is a 5k adult mouse brain nuclei dataset. The dataset can be downloaded [here](https://www.10xgenomics.com/datasets/5k-adult-mouse-brain-nuclei-isolated-with-chromium-nuclei-isolation-kit-3-1-standard).

- Select "Filtered feature barcode matrix (filtered)"

For users already familiar with processing Seurat objects, and with the object preprocessed (including QC, normalization, and linear reduction), simply run Seurat2SAHA to extract both AverageExpression and FindAllMarkers data. SAHA provides an option to do this automatically, converting all necessary information from your Seurat object into SAHA inputs.

## Seurat2SAHA()
```{r, results ="hide", message=FALSE}
SAHA_input <- Seurat2SAHA(seurat_object, output = "Markers")
SAHA_input <- Seurat2SAHA(seurat_object, output = "AvgExp")
SAHA_input <- Seurat2SAHA(seurat_object, output = "Both")
```

*This step is not necessary, just used to automate part of the pipeline.*

Within the newly created SAHA_input, you will have data such as `SAHA_input$marker` and `SAHA_input$avgexp`. These inputs can be used in the [SAHA Main Workflow](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow/#1-create-object).

You will also have `SAHA_input$varfeat` as an input found [here](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow#2-initialize-object). 

For users who want a more hands-on approach, we have provided a full pipeline below. The following code was used to create the SAHA objects in the SAHA Main Workflow.

## 1. Load necessary libraries
```{r, results ="hide", message=FALSE}
library(dplyr)
library(Seurat)
library(patchwork)
```

## 2. Format the data
```{r, results ="hide", message=FALSE}
counts_data <- Read10X("path/to/filtered_feature_bc_matrix")
seurat_obj <- CreateSeuratObject(counts = counts_data, min.cells = 3, min.features = 200)
```

## 3. QC and Normalization
```{r, results ="hide", message=FALSE}
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA < 6000 & nCount_RNA < 30000 & percent.mt < 15)
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
```

## 4. Find Variable Features
```{r, results ="hide", message=FALSE}
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
```

## 5. Scaling and Linear Reduction
```{r, results ="hide", message=FALSE}
seurat_obj <- ScaleData(seurat_obj, features = rownames(seurat_obj))
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))
ElbowPlot(seurat_obj, ndims = 50)
```

## 6. Select # of Dimensions for Clustering
```{r, results ="hide", message=FALSE}
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:25)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
```

## 7. Find cluster markers
```{r, results ="hide", message=FALSE}
cluster_markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
```

## 8. Calculate average expression for each cluster
```{r, results ="hide", message=FALSE}
avg_exp <- AverageExpression(seurat_obj, assays = "RNA", slot = "data")
avg_exp_df <- data.frame(avg_exp)
```

## 9. Save the processed data
```{r, results ="hide", message=FALSE}
write.csv(avg_exp_df, file = "test_avgexp.csv", row.names = TRUE)
write.csv(cluster_markers, file = "test_markers.csv", row.names = FALSE)
saveRDS(seurat_obj, file = "test_seurat_object.rds")
```

The csv files will be used in the SAHA Main Workflow found [here](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow/#1-create-object) and the RDS file will be used [here](https://github.com/neurogenetics/SAHA/wiki/3-SAHA-Main-Workflow#2-initialize-object).
