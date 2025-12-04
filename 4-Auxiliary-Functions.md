<a id="top"></a>
</div>

<details open>
  <summary><strong>Table of Contents</strong></summary>

  - [1. Marker Richness and Diversity](#1-marker-richness-and-Diversity)
  - [2. Self Similarity](#2-self-similarity)
  - [3. Marker-based](#3-marker-based)
  - [4. Investigate](#4-investigate)

</details>

The RDS file used in this vignette can be found [here](https://github.com/neurogenetics/SAHA/wiki/1-Preparing-Seurat-Object-for-SAHA).

### **1. Marker Richness and Diversity**

One way to investigate whether or not you made a decision is to investigate what we call "diversity" and "richness":

- Diversity: Shannon Diversity Index (CITE) to identify high- or low- diversity clusters
   - High Diversity: Clusters with diverse markers may contain many markers to various cell types
   - Low Diversity: Clusters with low-diversity markers may be hard to annotate based on lack of unique identity
   
- Richness: Number of markers
   - Many markers: Indicates your "Cluster-of-interest VS. ALL" calculation yielded many differences
   - Few markers: Indicates your "Cluster-of-interest VS. ALL" calculation yieled not much different from every other cell
   - Low markers in varfeat: Most clustering algorithms require the input of variable features (LINK) so if a cluster's markers do not contain many varfeats your dimensionality reduction and cluster identification it could indicate overclustering & debris- or ambient signals.

```{r, fig.width=7, fig.height=7}
ann=Initialize_Markers(ann)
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

Varfeat cannot be calculated from the dataframes input into SAHA alone. These must be saved separately from your single cell data object and input as a string of gene names.  Your varfeat object will likely be either 2000 or 5000 genes.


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

### **2. Self Similarity**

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

### **3. Marker-based**

[🔝  Return to Top](#top)

**For whole-transcriptome data, Marker-based annotation is recommended.** Over-representation analysis (or enrichment) of markers in each cluster (y-axis) to annotations (x-axis) will reveal which known cell type identities are likely to describe your data.

```{r, fig.width=8, fig.height=6}
ann=Run_Marker_Based(ann)
ann=Create_MarkerBased_Viz(ann,meta = meta)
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

Finally, we provide a barplot to examine the amount of total markers that your database contains. 
```{r, fig.width=8, fig.height=6}
ann@results$marker_based$markers_barplot
```
<img width="785" height="818" alt="image" src="https://github.com/user-attachments/assets/53c934b6-514d-401b-8629-a898bb8cbebf" />



### **4. Investigate**

[🔝  Return to Top](#top)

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

</div>


