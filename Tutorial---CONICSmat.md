## Tutorial - Using CONCISmat to infer CNVs from a genes X cells matrix. 

CONICSmat (**CO**py-**N**umber analysis **I**n single-**C**ell RNA-**S**equencing from an expression **mat**rix ) is a tool to 
 infer large-scale copy number variations (CNVs) from single-cell RNA-seq data. To achieve this, CONICSmat infers a two component gaussian mixture model across all single cells based on the average gene expression of genes in a certain region, for example all genes from chromosome 10. Cells with a deletion of the region will show an on average lower expression from the region than cells without the deletion. The posterior probabilities for each cell belonging to one of the components can then be used to construct a heatmap that visualizes the copy number status of each cell. It is important to note that CONICSmat can be run without a definitive normal control, so single cell RNA-seq of paired non-malignant tissue is not needed.

### Sample dataset: Download & format
This tutorial is run on a real dataset to illustrate the results obtained at each step. Feel free to use your own dataset instead.

As example, we will use a dataset containing 4,347 cells from adult oligodendrogliomas.

> Tirosh, I., et al. (2016). Single-cell RNA-seq supports a developmental hierarchy in human oligodendroglioma
> . Nature 539, 309–313 (10 November 2016). doi: doi:10.1038/nature20123

The expression matrix can be downloaded from the broad single cell portal (https://portals.broadinstitute.org/single_cell/study/oligodendroglioma-intra-tumor-heterogeneity). The expression is provided as log2(CPM/10+1) in the file "OG_processed_data_portal.txt". Furthermore, the cell-type classification of he authors is available  in the file "cell_type_assignment_portal.txt". 

In a first step we load the two matrices:
  ```
  suva_oligo = as.matrix(read.table("OG_processed_data_portal.txt",sep="\t",header=T,row.names=1,check.names=F))
suva_meta = as.matrix(read.table("cell_type_assignment_portal.txt",sep="\t",header=T,row.names=1,check.names=F))

  ```
The expression matrix holds the expression of 23,686 genes in 4,347 cells. 
  ```
> dim(suva_oligo)
[1] 23686  4347
  ```
Each row of the matrix is identified by a gene name in HUGO format, each column has a unique cell identifier (here shown for the first 5 genes and cells):

  ```
> suva_oligo[1:5,1:5]
         MGH36_P6_A12 MGH36_P6_H09 MGH53_P4_G04 MGH36_P10_G12 MGH53_P2_H12
A1BG           0.0000        0.000       0.0000        0.0000      0.00000
A1BG-AS1       0.0000        0.000       0.0000        0.0000      0.00000
A1CF           0.0000        0.000       0.0000        0.0000      0.02148
A2M            5.7056        4.437       8.0276        5.6288      0.00000
A2M-AS1        0.0000        0.000       4.5347        0.0000      0.00000
```
The metadata matrix has a cell type assignment for each cell in its rows and one additional identification row:
 ```
> dim(suva_oligo)
[1] 4348    2

>suva_meta [1:5,]
                   CLUSTER                SUB-CLUSTER           
TYPE          "group"                "group"               
MGH36_P6_A12  "Microglia/Macrophage" "Microglia/Macrophage"
MGH36_P6_H09  "Microglia/Macrophage" "Microglia/Macrophage"
MGH53_P4_G04  "Microglia/Macrophage" "Microglia/Macrophage"
MGH36_P10_G12 "Microglia/Macrophage" "Microglia/Macrophage"

>suva_meta [1000:1005,]
CLUSTER     SUB-CLUSTER
MGH53_P5_C06 "malignant" "malignant"
MGH53_P5_C07 "malignant" "malignant"
MGH53_P5_C08 "malignant" "malignant"
MGH53_P5_C09 "malignant" "malignant"
MGH53_P5_C10 "malignant" "malignant"
MGH53_P5_C11 "malignant" "malignant"
 ```


