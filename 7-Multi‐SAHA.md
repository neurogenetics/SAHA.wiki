<a id="top"></a>
# SAHA: Combining SAHA Runs

<details open>
  <summary><strong>Table of Contents</strong></summary>

- [Resolution Refinement](#resolution-refinement)
- [Comparing Databases](#comparing-databases)


</details>

If you haven't already installed SAHA and its dependencies, please refer to the [main SAHA Vignette](https://github.com/neurogenetics/SAHA/wiki/SAHA-Main-Workflow). 


## Resolution Refinement

Different clustering resolutions allow us to examine cellular structure at multiple levels of granularity, helping determine whether broad cell types or finer sub populations are most appropriate for downstream annotation.

To run the resolution refinement step, the input must be a Seurat object saved as an RDS file that has undergone standard preprocessing. At minimum, this includes normalization, dimensionality reduction, and construction of the shared nearest neighbor graph via FindNeighbors(), as clustering at multiple resolutions relies on an existing neighbor graph.

This pipeline is configured by default to evaluate annotations using both average expression profiles and marker gene information (data_type = "Both"). This combined approach provides complementary signals for more robust annotation; however, users can easily modify the code to run only one data source (either "AvgExp" or "Markers") depending on their analysis goals or computational constraints. Please check the full workflow if you want a more-hands on approach.

If you didn't read any of the above, just make sure your Seurat object has ran the following:

- QC
- NormalizeData()
- FindVariableFeatures() 
- ScaleData() 
- RunPCA()
- FindNeighbors()

### 1. Loading your libraries
[🔝 Return to Top](#top)
```{r,results="hide", message=FALSE}
library(Seurat)
library(SAHA)
library(SAHAdata)
library(presto)
library(tidyverse)
library(stringr)
library(purrr)
library(ComplexHeatmap)
library(clustree)
```

### 2. Defining your parameters
[🔝 Return to Top](#top)
```{r,results="hide", message=FALSE}
data_path <- "data/path" 
results_path  <- "results/path" 
data("ISOCTX_Markers") # Load DBs (customize if using a different SAHA database)
data("ISOCTX_AvgExp") # Load DBs (customize if using a different SAHA database)
db_markers <- ISOCTX_Markers
db_avgexp  <- ISOCTX_AvgExp
resolutions <- seq(0.1, 1, 0.1) # Resolutions of interest (min, max, sequence)
```

### 3. Generating Multi-Resolution Seurat Clusters
[🔝 Return to Top](#top)

Section 3 takes a preprocessed Seurat object, reclusters it at multiple resolutions, and prepares inputs for SAHA. It first runs FindClusters() over a user-defined range of resolutions, saving both the updated metadata and full Seurat object. It then automatically detects the clustering column name pattern (e.g., RNA_snn_res.0.4), loops over each resolution, sets the corresponding clustering as the active identity, converts that state into SAHA input format (markers and average expression), and saves a separate .rds file per resolution for downstream SAHA annotation. Depending on the size of your data and how many resolutions you want to investigate, this step could take awhile. 

Please note that if you have different clustering column prefixes that do not start with 'snn_res', you will need to change the 
`res_col_example <- grep("snn_res", meta_cols, value = TRUE)[1]` line accordingly. 

You can also change the output of SAHA. Your options are "Markers", "AvgExp", or "Both".

Note: You do not need to re-run FindMarkers() for these datasets! Once completed, simply read in your SAHA object using readRDS() and call the markers using ann@query$Markers (Need to double check if this structure is correct or close-to correct).

```{r,results="hide", message=FALSE}
# ==== 1. Read in your original Seurat object ====
data <- readRDS(paste0(data_path, "IDOL_Annotated.rds")) # clustered rds (findnearestneighbors() + general pre-processing)
data <- FindClusters(data, resolution = resolutions) # input resolutions from parameters
# Save metadata + clustered object
saveRDS(data@meta.data, file = paste0(results_path, "seurat_resolutions_taxonomy.rds"))
saveRDS(data,file = paste0(results_path, "seurat_resolutions_obj.rds"))

# ==== 2. Detect clustering column prefix dynamically ====
meta_cols <- colnames(data@meta.data)
res_col_example <- grep("snn_res", meta_cols, value = TRUE)[1]
if (is.na(res_col_example)) {
  stop("No clustering columns found in metadata. Did you run FindClusters()? Ensure that your prefix to 'res.' is input properly")
}
# Keep everything *before* the numeric resolution as prefix (includes "res.")
res_prefix <- sub("([0-9.]+)$", "", res_col_example)
message("Detected resolution prefix: ", res_prefix)

# ==== 3. Loop through all resolutions + Create SAHA Input files ====
for (res in resolutions) {
  # Format resolution string to match metadata column
  res_str <- if (res %% 1 == 0) as.character(as.integer(res)) else as.character(res)
  res_col <- paste0(res_prefix, ".", res_str)
  
  if (res_col %in% colnames(data@meta.data)) {
    # Set the active identity to this resolution
    Idents(data) <- data@meta.data[[res_col]]
    message("Changed Idents to ", res_col)
    
    # Convert Seurat object to SAHA input format
    SAHA_input <- Seurat2SAHA(data, output = "Both") # this can be changed by the user
    message("Seurat2SAHA completed for resolution ", res_str)
    
    # Save output in results_path
    output_filename <- paste0(data_path, "Step1_", res_str, "_SAHA.rds")
    saveRDS(SAHA_input, file = output_filename)
    message("Saved: ", output_filename)
  } else {
    warning(res_col, " not found in metadata. Skipping.")
  }
}
```
### 4. Running SAHA Across Resolutions
[🔝 Return to Top](#top)

This section loops through each resolution's SAHA input files from Step 3 and performs complete SAHA annotation analysis. For each resolution, it loads the preprocessed data, creates SAHA objects for both marker-based (using marker gene specificity and logFC thresholds) and marker-free (correlation-based) analyses, runs automatic annotation combining both approaches, generates interactive HTML reports, and saves RDS objects with full results plus CSV files with auto-annotations. Adaptive marker tuning ensures robust performance across varying cluster granularities.

Assuming you kept output = "Both", this code has been adapted for that specific output. If you want to change the output of Section 3, you will need to alter the for-loop below to suit your needs.
```{r,results="hide", message=FALSE}
for (res in resolutions) {
  
  # ==== 1. Read in SAHA Data ====
  input_filename <- paste0(data_path,"Step1_", res, "_SAHA.rds")
    
  if (!file.exists(input_filename)) {
    warning("File not found: ", input_filename, " — skipping.")
    next
  }
    
  SAHA_input <- readRDS(file = input_filename)
  message("Loaded: ", input_filename)
    
  # ==== 2. Create SAHA object ====
  ann <- Create_SAHA_object(query = SAHA_input$markers, db = db_markers, data_type = "Markers")
  ann <- Create_SAHA_object(query = SAHA_input$avgexp,  db = db_avgexp,  data_type = "AvgExp", existing = ann)
  varfeat <- SAHA_input$varfeat
    
  # ==== 3. Marker-based Analysis ====
  ann <- Initialize_Markers(ann, spec_thresh = 1.1)
  ann <- Tune_Markers(ann, method = "absolute", method_value = 100,
                        method_var = "avg_log2FC", set = "db")

  x <- capture.output(Marker_Richness(ann))
  x <- read.table(text = x, header = TRUE)

  if (median(x$gene) > 500) {
    ann <- Tune_Markers(ann, method = "absolute", method_value = 500,
                        method_var = "avg_log2FC", set = "query")
  }

  ann <- Run_Marker_Based(ann)
  ann <- Create_MarkerBased_Viz(ann)

  # ==== 4. Marker-free Analysis ====
  ann <- Initialize_MarkerFree(ann)
  ann <- Downsample(ann, custom_ds = varfeat)
  ann <- NormalizeDS(ann, assay_query = "RNA")
  ann <- CorrelateDS(ann)
  ann <- Create_MarkerFree_Viz(ann)

  # ==== 5. Auto-annotation ====
  auto <- AutoAnnotate(ann, data_type = "Both")
  
  # ==== 6. Save Results ====
  output_html <- file.path(results_path, paste0("Step2_", res, "_SAHA.html"))
  output_rds  <- file.path(results_path, paste0("Step2_", res, "_SAHA.rds"))
  output_csv  <- file.path(results_path, paste0("Step2_", res, "_SAHA_auto.csv"))

  Generate_SAHA_Report(ann, auto = auto, output_file = output_html)
  saveRDS(ann,  file = output_rds)
  write.csv(auto, file = output_csv)
 
  message("Completed processing for resolution: ", res)
}  
```
### 5. Exporting SAHA Visualizations
[🔝 Return to Top](#top)

Extracts marker-based dotplots and marker-free heatmaps from each resolution's SAHA RDS output and exports them to your `results_path`. Loops through all Step2_*_SAHA.rds files, pulls the ggplot dotplot (dotplot_all) and ComplexHeatmap object (heatmap). It will then save your resolution-specific filenames (Step2_0.4_markers_dotplot.png, Step2_0.4_markerfree_heatmap.png). 

If interested, you can change the dimensions and the type of your results (pdf, png, etc) within the code block.

This code assumes you have not moved the previous files or changed the results_path. If no files are being detected, please be sure the last step completed succesfully or you have not moved the files.


```{r,results="hide", message=FALSE}
# Find all Step2 files
rds_files <- list.files(results_path, pattern = "Step2_.*_SAHA\\.rds$", full.names = TRUE)
  
# Loop through each Step2 RDS, save the marker-based and marker-free results
for (file in rds_files) {
  ann <- readRDS(file)
  res <- sub(".*Step2_(.*)_SAHA\\.rds$", "\\1", basename(file))  # extract resolution

  # --- Marker-based dotplot (ggplot) ---
  dotplot_obj <- ann@results$marker_based$dotplot_all
  dotplot_file <- file.path(results_path, paste0("Step2_", res, "_markers_dotplot.png"))
  ggsave(dotplot_file, dotplot_obj, width = 8, height = 6, dpi = 300)
 
  # --- Marker-free heatmap (ComplexHeatmap object) ---
  heatmap_obj <- ann@results$marker_free$heatmap
  heatmap_file <- file.path(results_path, paste0("Step2_", res, "_markerfree_heatmap.png"))
  png(heatmap_file, width = 2000, height = 1600, res = 300)
  draw(heatmap_obj)
  dev.off()

  message("Saved PNGs for resolution: ", res)
}
```

### 6. Comparing Resolution Assignments With Clustree
[🔝 Return to Top](#top)

Generates Clustree visualizations comparing SAHA auto-annotations across resolutions to reveal cluster stability and hierarchy. Extracts all *_subtype (SAHA) and *_marker columns from cell metadata, creates separate dataframes, and renders high-resolution PNGs (_clustree_subtype.png, _clustree_marker.png) showing how cell assignments evolve from coarse to fine resolutions using the detected res_prefix. Visualizes resolution-dependent cluster splitting/merging patterns.

This section may be buggy, specifically with `grep` line. Our advice is to be careful about changing column names from upstream as this pipeline is not generalized and is pretty exact when pulling column names. 

```{r,results="hide", message=FALSE}
# Select all subtype columns in cell_metadata
subtype_columns <- grep("_subtype$", colnames(cell_metadata), value = TRUE)
# Create a dataframe with only these columns (and optionally cell IDs if needed)
subtype_df <- cell_metadata %>%
  select(all_of(subtype_columns))
  
# Run clustree on the subtype columns
png(filename = paste0(results_path, "_clustree_subtype.png"),width = 15,height = 10,units = "in",res = 300)
clustree(subtype_df, prefix = res_prefix, suffix = "_subtype")
dev.off()
  
# Select all marker columns in cell_metadata
marker_columns <- grep("_marker$", colnames(cell_metadata), value = TRUE)
# Create a dataframe with only these columns (and optionally cell IDs if needed)
marker_df <- cell_metadata %>%
  select(all_of(marker_columns))

png(filename = paste0(results_path, "_clustree_marker.png"),width = 20,height = 10,units = "in",res = 300)
# Run clustree on the marker columns
clustree(marker_df, prefix = res_prefix, suffix = "_subtype")
dev.off

message("=== SAHA Clustree completed successfully ===")
```

## Comparing Databases

```{r,results="hide", message=FALSE}
```

```{r,results="hide", message=FALSE}
```

```{r,results="hide", message=FALSE}
```