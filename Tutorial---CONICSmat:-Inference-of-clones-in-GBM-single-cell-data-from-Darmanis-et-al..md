In this tutorial we will analyze the single cell RNA-seq data of 4 primary glioblastoma (GBM) patients presented in [this ](https://www.cell.com/cell-reports/abstract/S2211-1247(17)31462-6) paper. We will go beyond the analysis of the authors in the paper and show that it is actually specific genetic clones that are found in the migration front of certain tumors.

The count data is available from [here](http://storage.googleapis.com/gbmseqrawdata/rawData.zip). Once the data is unzipped it contains multiple files, of which we will used the normalized counts file, the tsne coordinates and the metadata file. 

Please make sure you set your R working directory to the file pathe where the unzipped tables are located. Next, we can read the data and transform it to log2(CPM/10+1). 

  ```
`library(CONICSmat)
library(Matrix)

a=Matrix(as.matrix(read.table("GBM_normalized_gene_counts.csv",sep=" ",header=T,row.names=1,check.names=F)),sparse=T)
a=((2^a)-1)
a=log2(a/10+1)
b=read.table("GBM_metadata.csv",header=T, row.names=1,sep=" ",check.names=F)
b=b[colnames(a),]
tsne=read.table("GBM_TSNE.csv",header=T,row.names = 1,check.names = F)
  ```
