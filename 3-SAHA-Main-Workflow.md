<a id="top"></a>
</div>

<details open>
  <summary><strong>Table of Contents</strong></summary>

- [Required Files](#required-files)
- [Vignette](#vignette)
  - [1. Create Object](#1-create-object)
  - [2. Initialize Object](#2-initialize-object)
  - [3. Tune Markers](#3-tune-markers)
  - [4. Self Similarity](#4-self-similarity)
  - [5. Marker-based](#5-marker-based)
  - [6. Marker-free](#6-marker-free)
  - [7. Auto and Semi-Auto Annotations](#7-auto-and-semi-auto-annotations)
  - [8. Parameters](#8-parameters)
  - [9. Html Report](#9-html-report)
  - [10. Exporting Annotations](#10-exporting-annotations)

</details>


SAHA is a user-friendly package that accepts simple meta-data level input, allowing for easy exploration of cell annotation in single-cell and spatial RNA sequencing datasets. Using either marker gene or average expression data frames, users can compare the similarity of their unannotated clusters to **any** annotations found in the literature.

**Importantly:** This approach differs from label-transfer and integration-based approaches in that it does not requre a large Seurat, SCE, Anndata, or any common data type in which the computational burden of the pipeline scales with the size of an object. Most (if not all) data processed by SAHA can run on a standard laptop without the need for high-RAM devices or supercomputers. 

Whether you're capable of running every single-cell package ever released or have just completed your first single-cell vignette, SAHA offers options to **Create**, **Investigate**, or **Refine** cell annotations based on:

- Self-similarity: likeness of clusters within your query data
- Marker-based: presence of markers in a known database
- Marker-free: expression of **non-marker genes** in your data

## Required Files

In order to run SAHA, you may load in the following:

- Query_markers: a dataframe output of Seurat::FinadAllMarkers() from your unannotated data
- Query_AvgExp: a dataframe output of Seurat::AverageExpression() from your unannotated data
- Database_Markers: a dataframe output of Seurat::FindAllMarkers() from a database of interest
- Database_AvgExp: a dataframe output of Seurat::AverageExpression() from a database of interest

At least one pair must be present:

- Markers (Marker-based SAHA)
- AvgExp (Marker-free SAHA). 

However you may also load **both** in the same SAHA object.

**The "Database"**

To aid with your annotation journey, we have added pre-prepared Markers and AvgExp dataframes from each of the regions in the Allen Brain Cell Atlas (mouse only; [Yao et al., 2023 Nature](https://doi.org/10.1038/s41586-023-06812-z)). The prepared datasets were found on the Allen Brain's [database](https://portal.brain-map.org/atlases-and-data/rnaseq) version current as of *August 12th, 2024*.

This data is stored in package `SAHAdata` and may be loaded in with data({ROI}_Markers) or data({ROI}_AvgExp). Available regions of interest (ROIs) include:
* CB: Cerebellum
* CTXsp:Cortical Subplate
* HPF:Hippocampal Formation
* HY: Hypothalamus
* ISOCTX: Isocortex
* MB: Midbrain
* MY: Medulla
* OLF:Olfactory Areas
* P: Pons
* PAL:Pallidum
* STR: Striatum
* TH: Thalamus

However, we (the creators of SAHA) recognize that this may not match your data. You have the freedom to input any similarly-structured dataframes if you'd like to run against a database of your choice. In this way, you may select annotations from a previous study, another online database, or your own DIY database. For more information on how to run custom databases please visit our [SAHA With Custom Database vignette](https://github.com/neurogenetics/SAHA/wiki/SAHA-with-Custom-Database).


## Vignette

### **1. Create Object**

[🔝 Return to Top](#top)

Start by loading your data. It is advised to have a marker dataset produced from Seurat's FindMarkers() and an Average Expression dataset produced from Seurat's AverageExpression(). A quick guide can be found [here](https://github.com/neurogenetics/SAHA/wiki/1-Preparing-Seurat-Object-for-SAHA).

```{r, results ="hide", message=FALSE}
library(SAHA)
library(SAHAdata)
library(Seurat)
data("ABC_meta")
data("ISOCTX_Markers")
data("ISOCTX_AvgExp")
meta = ABC_meta
seurat_obj <- readRDS("/{Path To}/test_seurat_object.rds")
query_Markers = read.csv("/{Path To}/test_markers.csv") 
query_AvgExp = read.csv("/{Path To}/test_avgexp.csv") 
```

Once we have loaded in our marker and/or average expression data, we need to create the SAHA object. 

The SAHA object can load this data in any order, just make sure you set `existing = ann` as shown below when adding in new information. 

```{r, results="hide", message=FALSE}
ann=Create_SAHA_object(query = query_Markers,db = ISOCTX_Markers,data_type = "Markers")
ann=Create_SAHA_object(query = query_AvgExp,db = ISOCTX_AvgExp,data_type = "AvgExp",existing = ann)
ann
```
Upon calling `ann` the output should summarize what is currently in the object:

![image](https://github.com/user-attachments/assets/5fb64592-ab8f-478b-a668-9c0e63c27d47)
  
Your Markers or AvgExp will be stored in ann@query and ann@db without any alteration. If you subset or initialize your markers in a way that doesn't give you desired results, restart from this point without creating a new object.

### **2. Initialize Object**

[🔝 Return to Top](#top)

Initialize_markers() filters markers from query and database datasets based on specified thresholds. The default values are:
 - p_thresh <= 0.05 (p value)
 - FC_thresh >= 1.5 (Log base 2 Fold Change), 
 - sens_thresh <= 0.25 (Sensitivity; stored as pct.2)
 - spec_thresh >= 0.75 (Specificity; stored as pct.1) 

These values are the suggested cutoff and you should alter them carefully.

```{r}
ann=Initialize_Markers(ann)
```
![image](https://github.com/user-attachments/assets/c742894d-1387-4c26-bafd-1e0a4beb77a9)

Marker_Richness is used for visualization purposes. (add more here from Dom's version)

```{r, fig.width=7, fig.height=7}
Marker_Diversity(ann)
```

<img src="https://github.com/neurogenetics/SAHAdata/blob/main/files/SAHAObject_output3.png" 
     alt="Example summary upon calling SAHA object" 
     width="700" height="500"> 

```{r, fig.width=7, fig.height=7}
Marker_Richness(ann)
```
<img src="https://github.com/neurogenetics/SAHAdata/blob/main/files/SAHAObject_output4.png" 
     alt="Example summary upon calling SAHA object" 
     width="600" height="500"> 

We can also filter our SAHA object with a seurat object's most variable features, demonstrated below. 

Varfeat cannot be calculated from the dataframes input into SAHA alone. These must be saved separately from your single cell data object and input as a string of gene names. For demonstration here, we used [10X genomics 5k Adult mouse dataset](https://www.10xgenomics.com/datasets/5k-adult-mouse-brain-nuclei-isolated-with-chromium-nuclei-isolation-kit-3-1-standard). Your varfeat object will likely be either 2000 or 5000 genes.

The RDS file used in this vignette can be found [here](https://github.com/neurogenetics/SAHA/wiki/1-Preparing-Seurat-Object-for-SAHA).

```{r}
varfeat=VariableFeatures(seurat_obj)
```

Need description here from Dom's function talking about the graph showing a subset of the original set of genes based on only the variable features.

```{r, results='hide'}
Marker_Richness(ann,varfeat = varfeat)
```

<img src="https://github.com/neurogenetics/SAHAdata/blob/main/files/SAHAObject_output5.png" 
     alt="Example summary upon calling SAHA object" 
     width="600" height="500"> 

### **3. Tune Markers**

[🔝  Return to Top](#top)

Every single-cell or spatial dataset is unique. You've already made many decisions that affect the quality of your data (e.g., isolation preparation, library creation, normalization/integration across samples). Now, you need to make one more decision: what defines a marker gene. While we can't make this choice for you, we recommend keeping your search space broad (database information) and your query space focused (your data).
If you do not know where to start, we recommend the following:

- Use absolute cutoffs to limit how many features define an annotation in the database (e.g., top 100 markers by log2FC in your database of interest).

- Use relative cutoffs to limit what you consider a marker in your dataset (e.g., top 25th percentile by log2FC in your dataset to be annotated).

For more information on tuning your markers a separate vignette is being developed and will be released **soon**

```{r}
#Tune Markers to top 100 by FC (db top 100, query top 25%-ile for demonstration)
ann=Tune_Markers(ann = ann,method = "absolute",method_value = 100,method_var = "avg_log2FC",set = "db")
ann=Tune_Markers(ann = ann,method = "relative",method_value = 0.75,method_var = "avg_log2FC",set = "query")
```

By running Tune_Markers() you have lowered the median markers per cluster from 5043 to 100.
By running Tune_Markers() you have lowered the median markers per cluster from 1174 to 134.

![image](https://github.com/user-attachments/assets/49689ec9-bdb4-42e8-8800-f52e5b13ac12)

One way to investigate whether or not you made a decision is to investigate what we call "diversity" and "richness":

- Diversity: Shannon Diversity Index (CITE) to identify high- or low- diversity clusters
   - High Diversity: Clusters with diverse markers may contain many markers to various cell types
   - Low Diversity: Clusters with low-diversity markers may be hard to annotate based on lack of unique identity
   
- Richness: Number of markers
   - Many markers: Indicates your "Cluster-of-interest VS. ALL" calculation yielded many differences
   - Few markers: Indicates your "Cluster-of-interest VS. ALL" calculation yieled not much different from every other cell
   - Low markers in varfeat: Most clustering algorithms require the input of variable features (LINK) so if a cluster's markers do not contain many varfeats your dimensionality reduction and cluster identification it could indicate overclustering & debris- or ambient signals.
 
### **4. Self Similarity**

[🔝 Return to Top](#top)

To some extent, self-similarity has already been determined in your dataset. However, over-interpreting distance in two dimensions (PCA,tSNE, UMAP) is heavily frowned upon for annotation (CITE CITE CITE). Remember that reduced dimensions are just that... reductions. They are randomly signed (+/-) and scaled to your data (-1 and 1 might be just as "far" as -100 and 100 given prior decisions concerning data processing). "Is cluster 1 and cluster 10 similar?", don't take a reduction... look at the **data**.

```{r, fig.width=8, fig.height=6}
ann=Initialize_Self_Similiarity(ann,slot = "Markers")
ann=Create_SelfSimilarity_Viz(ann,slot = "Markers")
call_SAHA_plots(ann, plot_type = "self-similarity",data_type = "Markers")
```

![SAHAObject_output7](https://github.com/user-attachments/assets/2ace5768-92f5-45e4-bbe0-039813c8c8c7)

```{r, fig.width=8, fig.height=6}
ann=Initialize_Self_Similiarity(ann,slot = "AvgExp")
ann=Create_SelfSimilarity_Viz(ann,slot = "AvgExp")
call_SAHA_plots(ann, plot_type = "self-similarity",data_type = "AvgExp")
```

![SAHAObject_output8](https://github.com/user-attachments/assets/2ab183ee-093f-441f-86e5-125b0a257768)

```{r, fig.width=8, fig.height=6}
shared_marker_df=Investigate_Self_Similarity(ann,cluster1 = 1, cluster2 = 10,shared_df = TRUE)
```

![SAHAObject_output9](https://github.com/user-attachments/assets/e7ebb2a7-8026-454c-a33e-c50b3055ec09)

```{r, fig.width=8, fig.height=6}
head(shared_marker_df)
```

![SAHAObject_output10](https://github.com/user-attachments/assets/bf2c9f3e-a60a-4b47-b461-94f578dbe49b)

For markers this similarity can be quantified as "shared markers" (if cluster 1 and cluster 10 both contain 200 of the same markers, "shared markers" = 200). For AvgExp a correlation between min-max scaled expression indicate high similarity (cluster1-GeneX = 99th percentile + cluster10-GeneX = 99th percentile == correlated).

You will notice significant disparity in AvgExp correlation in targeted or downsampled datasets. However if whole-transcriptome data is analyzed, it is likely the only correlation for all 20k some genes will only reveal correlation between self (cluster1-cluster1).

### **5. Marker-based**

[🔝 Return to Top](#top)

**For whole-transcriptome data, Marker-based annotation is recommended.** Over-representation analysis (or enrichment) of markers in each cluster (y-axis) to annotations (x-axis) will reveal which known cell type identities are likely to describe your data.

```{r, fig.width=8, fig.height=6}
ann=Run_Marker_Based(ann)
ann=Create_MarkerBased_Viz(ann,meta = meta)
ann@results$marker_based$dotplot_all
```
![image](https://github.com/user-attachments/assets/983dffd7-36f0-4a09-a553-9e4e2f41e0a4)

- All enrichments (significant, p < 0.05) and non-significant are plotted by default using the `call_SAHA_plots()` function shown above.

```{r, fig.width=8, fig.height=6}
ann@results$marker_based$dotplot_sig
```

![image](https://github.com/user-attachments/assets/63f22db0-3471-413b-8bec-f9c45b56e4e7)

- Only significant enrichments are available in `ann@results$marker_based$dotplot_sig`

```{r, fig.width=8, fig.height=6}
ann@results$marker_based$dotplot_best
```

![image](https://github.com/user-attachments/assets/723d232c-17fb-4cab-8c7c-1c1bbb96d7f1)

Most significant enrichments are available in `ann@results$marker_based$dotplot_best`

If a cluster has no significant enrichmnents please consult the [troubleshooting page](https://github.com/neurogenetics/SAHA/wiki/4-Troubleshooting).

Once annotations have been completed you may investigate the enrichment one of two ways:

```{r, fig.width=8, fig.height=6}
Investigate_Marker_Based(ann,query_cluster = 0,plot = "stacked")
```
![image](https://github.com/user-attachments/assets/8c5fa15b-8265-4064-8fb7-a78146a9669d)

Stacked Barplot: for a query cluster, dotplot will show how many markers (could) be in each group colored by how many markers are in each
group.

```{r, fig.width=8, fig.height=6}
Investigate_Marker_Based(ann,query_cluster = 0,plot = "venn", db_cell_type = "327 Oligo NN")
```

![image](https://github.com/user-attachments/assets/ca6cfd4d-eaa7-4043-afe5-0e117b499687)

Venn: for a query cluster & a selected annotation, a venn diagram will show how many markers overlap and print their names in the
console.

![image](https://github.com/user-attachments/assets/220bdc26-09d7-4e28-bd97-1d8004af88eb)

### **6. Marker-free**

[🔝 Return to Top](#top)

**For targeted or panel-based data, Marker-based annotation is recommended.** 

Many targeted approaches do not contain enough marker genes to make a clear decision. Given that these assays are sparse (read more HERE), even the inclusion of 1 marker for your cell-type of
interest may not be covered at a depth where they will show up with marker calculations. Instead use all of the expression in your data object to search annotations.

It is critical that both your query and db dataframe are calculated the same way. This will allow different gene expression assays to be
compared to each other (i.e. Image Based Hybridization assays vs. Sequencing-based assays). To ensure they are scaled properly please
see the Data Preparation page (LINK).

```{r, fig.width=8, fig.height=6}
ann=Initialize_MarkerFree(ann = ann)
ann=Downsample(ann)
ann=NormalizeDS(ann,assay_query = "RNA")
ann=CorrelateDS(ann)
ann=Create_MarkerFree_Viz(ann,meta = meta)
call_SAHA_plots(ann, plot_type = "Marker-free",data_type = "AvgExp")
```
![image](https://github.com/user-attachments/assets/95cb2fce-bdf8-4273-bcd8-f0d99771f2da)


```{r}
Investigate_MarkerFree(ann = ann,query_cluster = 0,db_cell_type = "327.Oligo.NN")
```
![image](https://github.com/user-attachments/assets/a44c1c1c-eae9-492e-836b-635f6fbde31d)

Additioanlly we have included options for any object to be downsampled to a set gene list. If one assay is whole-transcriptome, but the other is panel based the Downsampling will happen automatically. However, if you wish to annotated based on a specific set of genes you may include a custom_ds argument.

```{r}
downsample_list = VariableFeatures(seurat_obj)
ann=Downsample(ann,custom_ds=downsample_list)
ann=NormalizeDS(ann,assay_query = "RNA")
ann=CorrelateDS(ann)
ann@results$marker_free$corr
call_SAHA_plots(ann, plot_type = "Marker-free",data_type = "AvgExp")
Investigate_MarkerFree(ann = ann,query_cluster = 0,db_cell_type = "327.Oligo.NN")
```

![image](https://github.com/user-attachments/assets/95cb2fce-bdf8-4273-bcd8-f0d99771f2da)


Your data may look similar visually but you can always check the datasets before and after downsampling. Below are some before and after values within the heatmap. 

![image](https://github.com/user-attachments/assets/2080d4a2-74ad-4ac3-90f3-e9e7f65a5472)


![image](https://github.com/user-attachments/assets/40e34a84-febb-4a22-84a7-03e6845dad8f)

This option will alter your results, but can be particularly powerful if there are genes in a panel that you do not expect to contribute to cell identity (e.g. a 1000 gene panel with 500 genes expressed normally and 500 genes only expressed in a disease condition). In this example we would recommend removing the genes you want to test and only keep genes you expect to be in both your dataset and a normal wildtype condition.

You have the option to visualize a scatterplot of all downsampled genes in a cluster of interest vs an annotated cell type in the database.

The top 10 correlated genes (high in query and db) as well as top 10 outliers (only in query OR db) will be automatically labeled on the plot.

**Getting Annotations & SAHA to Seurat**
Annotation is often described as an "iterative process" involving literature search, reading through dozens of spreadsheets, and re-doing several times until the data makes biological sense. While the later point is specific to your study the former two points can be aided by quick visualizations and semi-automated annotation.

First, if you desire a one-click auto annotation... this option is available but we recommend extreme caution.

### **7. Auto and Semi-Auto Annotations**

[🔝 Return to Top](#top)

If you chose to run both Marker-based and Marker-free automatic annotation on your data, you will note that there are several possibilities:
   
- INCONCLUSIVE - auto annotation yielded no results (see [TROUBLESHOOTING](https://github.com/neurogenetics/SAHA/wiki/4-Troubleshooting) for more info)
- DISAGREEMENT - Marker-based and Marker-free yielded two separate annotations
- MATCH - Marker-based and Marker-free yielded one best match!

SAHA gets it's name from the idea that a user's own eye (or hand) is needed to make some biological decisions. In this promptable function, you will see the results of SAHA on a per-cluster basis and be asked to write in your preferred annotation.

Please note - you do not have to choose the name on the screen. If a neuron cluster gets two GABA-ergic annotations, you may write

"GABA", "Inhibitory Neuron", "Unknown", or any name you'd like.

```{r}
auto=AutoAnnotate(ann,data_type = "Markers")
auto
```

![image](https://github.com/user-attachments/assets/3da0c11d-b8e9-4824-a945-417906bab6a3)

The example shown above is using markers as the annotation method. This is particularly useful if you have a marker-based query and dataset to compare with one another. 
 
- Prop = Proportion of Marker overlap 
- Pvalue = Fisher's exact FDR corrected 

```{r}
auto=AutoAnnotate(ann,data_type = "AvgExp")
auto
```

![image](https://github.com/user-attachments/assets/548cdddb-2ac6-4f46-99ab-a8f4aa89f1b8)

The example shown above is using Average Expression as the annotation method. This is particularly useful if you don't have statistical marker-based queries or datasets to draw your comparisons. 

- best_match.1 = Pearson's correlation coefficient (in this example its pearson's, however there are other options available!)

```{r}
auto=AutoAnnotate(ann,data_type = "Both")
auto
```

![image](https://github.com/user-attachments/assets/999c620b-7a16-4f9e-bebd-770d7ebc7df8)

```{r, eval=FALSE}
auto=AutoAnnotate(ann,data_type = "Both") 
semi_auto=SemiAutoAnnotate(ann,data_type = "Both") # data_type must match with AutoAnnotate
semi_auto=SemiAutoAnnotate(ann,data_type = "Both", existing = semi_auto)
semi_auto
```
Please view the videos for an example on how to use SemiAutoAnnotate()

https://github.com/user-attachments/assets/c8f4abe0-80a4-4610-ace3-a6ab19581c85

![image](https://github.com/user-attachments/assets/d357eca0-88ed-4a6c-94ae-e13fedf4a29b)

For users who want an even quicker way to annotate their dataset, please use refine = auto. Make sure you have your auto variable and semi_auto are using the same data_type! As a reminder, your options are `Markers`, `AvgExp`, and `Both`. 

```{r, eval=FALSE}
auto=AutoAnnotate(ann,data_type = "Both") # data_type must match with AutoAnnotate
auto
semi_auto=SemiAutoAnnotate(ann,data_type = "Both", refine = auto)
semi_auto
```


### **8. Parameters**
[🔝 Return to Top](#top)

If you are interested in obtaining the parameters used during your SAHA analysis, run the following code at any point to obtain the used parameters. 

```{r, eval=FALSE}
ann <- Summarize_Params(ann)  # Run the function
ann@params$summary
```

![image](https://github.com/user-attachments/assets/76e8bdd2-2728-420a-b0cb-b0be10b42fad)


### **9. Html Report**
[🔝 Return to Top](#top)

### **10. Exporting Annotations**
[🔝 Return to Top](#top)
</div>


