<a id="top"></a>

# Trouble Shooting Vignette
Several decisions prior to SAHA or hyperparameters can result in no significant SAHA annotations. One common example is during sub-clustering, if markers are determined from subclusters of one cell type (i.e. macrophages) and the database contains markers across an entire organ (i.e. heart) the markers that differentiate subtypes from each other will not be informative in a whole-organ database. Below are some common ways to troubleshoot annotation, if your problem is not listed please consider submitting a Issue on github and we may address by adding it to the list.

## **Table of Contents** 
- **Common Errors**
  - [1. No Significant Marker-based Results](#1-No-Significant-Marker-based-Results)
  - [2. Low R-sq Marker-Free](#2-Low-R-sq-Marker-Free)
  - [3. Missing Data for Auto-annotate](#3-Missing-Data-for-Auto-annotate)

- **Use Cases**
  - [1. Determing database from a Separate Study](#4-Determing-Database-from-a-Separate-Study)
  - [2. Creating database without Quantification](#5-Creating-Database-without-Quantification)
  - [3. Query homogeneous cell type against a Diverse Database](#6-Query-homogeneous-cell-type-against-a-Diverse-Database)
</div>




### **1. No significant Marker-based results**
[🔝 Return to Top](#top)

Marker-based significance is determined by the number of marker genes present in each cluster and their overlap with a chosen reference database. Significance is calculated using Fisher’s Exact Test, which produces a p-value. This p-value is then compared against a threshold of 0.05 to determine whether an annotation for a given cluster is considered significant.

There are several reasons why marker-based annotations may appear insignificant. One possibility is that the reference database selected at the start of the analysis does not match the brain region represented in the data. For example, if the snRNA-seq dataset primarily originates from the isocortex, using a hippocampal SAHA reference database may lead to weak or insignificant results.

Another factor is the composition of the Allen Brain Cell Atlas, which is heavily enriched for neuronal cell types. This extensive neuronal coverage can make it more challenging to detect and confidently annotate non-neuronal populations, such as glial cells, due to their comparatively lower representation and marker depth.

For projects focused on glial or other non-neuronal cell types where marker-based annotation is less informative, alternative approaches may be more effective. These include supplying a custom reference database or using external enrichment tools such as Enrichr to support clearer cell-type identification.

### **2. Low R-sq Marker-Free**
[🔝 Return to Top](#top)

The marker-free annotation approach relies on correlation-based similarity between expression profiles of query clusters and reference cell types. Specifically, it computes pairwise correlations (by default, Pearson correlation) between normalized expression vectors from the query dataset and those from the reference database.

A correlation value ranges from –1 to 1:

- A correlation of 1 indicates a perfect positive relationship, meaning the query cluster’s expression profile closely matches that of a reference cell type.

- A correlation of –1 indicates a perfect negative relationship, where expression patterns are inversely related.

- A correlation near 0 indicates little to no linear relationship between the query cluster and the reference profile.

Low correlation (and consequently low R² values) in marker-free results can arise for several reasons. One common cause is biological mismatch between the query data and the reference database, such as differences in brain region, species, sequencing depth, or experimental conditions. If the reference does not adequately represent the cell populations present in the dataset, correlations will naturally be weak.

Additionally, marker-free approaches consider global expression patterns rather than curated marker genes. As a result, clusters with heterogeneous expression, transitional cell states, or low transcriptomic specificity may not strongly correlate with any single reference cell type. This is especially common for glial populations, immature cells, or rare cell types that are underrepresented in large reference atlases.

Importantly, marker-free annotation does not apply a statistical significance threshold, meaning low correlation values are not explicitly filtered out. Instead, correlation scores should be interpreted comparatively, in conjunction with marker-based results, known marker gene expression, and clustering structure. Low R² values do not necessarily indicate an error in the analysis, but rather suggest that additional context or alternative annotation strategies may be required for confident cell-type assignment.


### **3. Missing data for auto annotate**
[🔝 Return to Top](#top)

The auto-annotation function compares the highest-scoring results from both the marker-free and marker-based analyses for each cluster. If the annotations from these two approaches agree, the shared label is assigned to the cluster and recorded in the best_match column.

If the annotations do not agree, the cluster is labeled as INCONCLUSIVE. This outcome most commonly arises from the marker-based analysis, as it applies a statistical significance threshold, whereas the marker-free analysis does not impose such a cutoff.

When auto$best_match is labeled as INCONCLUSIVE, the annotation for that cluster must be determined manually using additional context, such as known marker genes, clustering structure, or external reference datasets.

### **4. Determing Database from a Separate Study**
[🔝 Return to Top](#top)


### **5. Creating Database without Quantification**
[🔝 Return to Top](#top)


### **6. Query homogeneous cell type against a Diverse Database**
[🔝 Return to Top](#top)


</div>


