## Tutorial - Using CONCISmat to infer CNVs from a genes X cells matrix. 

CONICSmat (**CO**py-**N**umber analysis **I**n single-**C**ell RNA-**S**equencing from an expression **mat**rix ) is a tool to 
 infer large-scale copy number variations (CNVs) from single-cell RNA-seq data. To achieve this, CONICSmat infers a two component gaussian mixture model across all single cells based on the average gene expression of genes in a certain region, for example all genes from chromosome 10. Cells with a deletion of the region will show an on average lower expression from the region than cells without the deletion. The posterior probabilities for each cell belonging to one of the components can then be used to construct a heatmap that visualizes the copy number status of each cell. It is important to note that CONICSmat can be run without a definitive normal control, so _single cell RNA-seq of paired non-malignant tissue is not needed_.

### Loading the necessary libraries
First, we load the packages used by CONICSmat. How to install them is described [here](https://github.com/diazlab/CONICS/blob/master/README.md)
 ```
library(biomaRt)
library(beanplot)
library(mixtools)
library(pheatmap)

  ```
### Sample dataset: Download & format

CONICSmat can be run with at least one and up to three different input files: 
1) Mandatory: A genes X cells matrix of log2(CPM/10+1) normalized expression counts. 
2) Optional: A list of regions that have evidence for genomic copy number alterations, for example derived from exome-seq
3) Optional: A table with a predicted cell type for each cell. Typically, these predictions are made based on marker gene expression subsequent to clustering in a dimensionality-reduced space. The [Seurat](http://satijalab.org/seurat/) R package provides a multitude of elegant functions for this initial, marker-based cell type prediction. We highly recommend to first predict the celltypes based on transcriptomics. Tumor biopsies will in general contain some normal "contamination". These normal cells can be useful in CNV detection. 

As example, we will use a dataset containing 4,347 cells from 6 adult oligodendroglioma patients.

> Tirosh, I., et al. (2016). Single-cell RNA-seq supports a developmental hierarchy in human oligodendroglioma
> . Nature 539, 309–313 (10 November 2016). doi: doi:10.1038/nature20123

The expression matrix can be downloaded from the broad single cell portal [here](https://portals.broadinstitute.org/single_cell/study/oligodendroglioma-intra-tumor-heterogeneity).

The expression is provided as log2(CPM/10+1) in the file "OG_processed_data_portal.txt". Furthermore, the cell-type classification of he authors is available  in the file "cell_type_assignment_portal.txt". 

In a first step we load the two matrices:
  ```
> suva_expr = as.matrix(read.table("OG_processed_data_portal.txt",sep="\t",header=T,row.names=1,check.names=F))
> suva_expr [which(is.na(suva_expr ))]=0
> suva_meta = as.matrix(read.table("cell_type_assignment_portal.txt",sep="\t",header=T,row.names=1,check.names=F))

  ```
The expression matrix holds the expression of 23,686 genes in 4,347 cells. 
  ```
> dim(suva_expr)
[1] 23686  4347
  ```
Each row of the matrix is identified by a gene name in HUGO format, each column has a unique cell identifier (here shown for the first 5 genes and cells):

  ```
> suva_expr[1:5,1:5]
         MGH36_P6_A12 MGH36_P6_H09 MGH53_P4_G04 MGH36_P10_G12 MGH53_P2_H12
A1BG           0.0000        0.000       0.0000        0.0000      0.00000
A1BG-AS1       0.0000        0.000       0.0000        0.0000      0.00000
A1CF           0.0000        0.000       0.0000        0.0000      0.02148
A2M            5.7056        4.437       8.0276        5.6288      0.00000
A2M-AS1        0.0000        0.000       4.5347        0.0000      0.00000
```
The metadata matrix has a cell type assignment for each cell in its rows and one additional identification row:
 ```
> dim(suva_meta)
[1] 4348    2

> suva_meta [1:5,]
                   CLUSTER                SUB-CLUSTER           
TYPE          "group"                "group"               
MGH36_P6_A12  "Microglia/Macrophage" "Microglia/Macrophage"
MGH36_P6_H09  "Microglia/Macrophage" "Microglia/Macrophage"
MGH53_P4_G04  "Microglia/Macrophage" "Microglia/Macrophage"
MGH36_P10_G12 "Microglia/Macrophage" "Microglia/Macrophage"

> suva_meta [1000:1005,]
CLUSTER     SUB-CLUSTER
MGH53_P5_C06 "malignant" "malignant"
MGH53_P5_C07 "malignant" "malignant"
MGH53_P5_C08 "malignant" "malignant"
MGH53_P5_C09 "malignant" "malignant"
MGH53_P5_C10 "malignant" "malignant"
MGH53_P5_C11 "malignant" "malignant"
 ```
We can now remove the first row of the meta table and check that all cells in the expression matrix have a cell type assignment by calculating the intersection of the row names of the metadata matrix and the column names of the expression matrix:

 ```
> suva_meta = suva_meta[2:nrow(suva_meta),]
> length(intersect(rownames(suva_meta),colnames(suva_expr)))
[1] 4347
```
All 4,347 cells have a predicted cell type. In addition, we would like to infer a vector that holds the information from which patient the cells were derived from:
 ```
> patients=unlist(strsplit(rownames(suva_meta),"_",fixed=TRUE))[seq(1,(3*nrow(suva_meta))-1,3)]
> unique(patients)
[1] "MGH36" "MGH53" "MGH54" "MGH60" "97"    "MGH97" "93"    "MGH93"

```
To correct the assignment of cells starting with 97 and 93 to the right patients, we modify their patient label
 ```
patients[which(patients=="93")]="MGH93"
patients[which(patients=="97")]="MGH97"
``` 
Last, we load a matrix containing the coordinates of the human chromosome arms, which can be found [here](https://github.com/diazlab/CONICS/):
 ```
> regions=read.table("chromosome_arm_positions_grch38.txt",sep="\t",row.names = 1,header = T)
> head(regions,n=5)
   Chrom     Start       End    Length
1p     1         0 122026459 122026459
1q     1 124932724 248956422 124023698
2p     2         0  92188145  92188145
2q     2  94090557 242193529 148102972
3p     3         0  90772458  90772458
```
This matrix contains the chromosomal coordinates of all chromosome arms on autosomes. If no information on chromosomal alterations based on DNA sequencing (e.g. exome-seq) is available, this file can be used to test for chromosome arm-scale copy number alterations. If exome-seq is available, this file should be replaced with a file holding large-scale CNVs. 

### Sample dataset: Processing

The first step of data processing is to obtain the chromosomal positions of genes in the expression matrix.
 ```
> gene_pos=getGenePositions(rownames(suva_expr))
```
Subsequently, we can filter uniformative genes. These are genes which are expressed in only very few cells (default >5 cells). 
 ```
> suva_expr=filterMatrix(suva_expr,gene_pos[,"hgnc_symbol"],minCells=5)
```
Now, we calculate a normalization factor for each cell. Because the average gene expression in each cell depends on the number of expressed genes (the more genes expressed in one cell, the less reads are "available" per gene), the normalization factor centers the gene expression in each cell around the mean. 
 ```
> normFactor=calcNormFactors(suva_expr)
```
The next step is to determine if the average gene expression any of the regions show a bimodal distribution across cells. First, the average expression in each cell is centered using the previously calculated normalization factor. Then, the z-score of the centered gene expression across all cells is calculated. Based on these z-scores, a Gaussian mixture model is calculated with the mixtools [mixtools](stat.psu.edu/~dsy109/mixtools-manual.pdf) package.
 ```
> normal=c(which(suva_meta [,"CLUSTER"]=="Microglia/Macrophage" | suva_meta [,"CLUSTER"]=="Oligodendrocytes (non-malignant)"))
> tumor=c(which(suva_meta [,"CLUSTER"]=="malignant"))
> colo=rep("black",ncol(suva_expr));colo[tumor]="red"
> l=plotAll(suva_expr,normFactor,regions,normal,tumor,gene_pos,colo,"SUVA_CNVs.pdf")
```
The result is saved as a pdf file as given by the last argument of the function. For each region four plots are being displayed, here as an example for chromosome 1p (deletion of 1p/19q is a hallmark of oligodendrogioma). 

![](https://github.com/diazlab/CONICS/blob/master/images/1p_res.jpg)
_Output of the gaussian mixture model (GMM) fitting step. On the **top left**: Individual Gaussian density components in the mixture distribution, each scaled by the estimated probability of a cell being drawn from that component distribution. **Top right**: The percentage of cells that have been classified as malignant or non-malignant by Suva et al. assigned to each of the components. Unique assignments are cells with a posterior probability <0.95 for one of the components. Ambiguous cells are cells that can not be assigned to any of the components. **Bottom left**: Violin plot of the expression z-scores of cells. **Bottom right**: Cells (dots) and their average expression z-score. Color indicates cell-type classification by Suva et al._

#Insert here: What if the user has no celltype prediction. Show figures. Also: Show a chromosome where there is no bimodal distribution. 

Based on the obtained posteriors for each region in each cell, we can generate a heatmap summarizing all regions.



