Due to the publication of a very exciting paper 
[Developmental and oncogenic programs in H3K27M gliomas dissected by single-cell RNA-seq](http://science.sciencemag.org/content/sci/360/6386/331.full.pdf)
I am adding a very short tutorial/code on how to access this dataset with CONICSmat. 

The data is available online on the Broad single cell portal. 
[Download page](https://portals.broadinstitute.org/single_cell/study/single-cell-analysis-in-pediatric-midline-gliomas-with-histone-h3k27m-mutation#study-download)
There is an expression table and a metadata file, indicating the cell type for each cell. 
In addition, you need the genomic position file available [here](https://github.com/diazlab/CONICS/blob/master/chromosome_full_positions_grch38.txt)

This code (below the figure) allows to run CONICsmat on each patient's cells. A more detailed tutorial will come soon. What's interesting: CONICSmat even picks up the subclone with chr13/1p deletion that's represented by less than 1% of cells in BCH869.

![](https://github.com/diazlab/CONICS/blob/master/images/BCH869.jpg)

![](https://github.com/diazlab/CONICS/blob/master/images/BCH869.png)

  ```
a=as.matrix(read.table("K27Mproject.RSEM.vh20170621.txt",sep="\t",header=T,row.names=1,check.names = F))
a=log2(a/10+1)
meta=read.table("PortalK27M_Metadata.vh20180223.txt",header=T,row.names=1,check.names = F)
meta=meta[colnames(a),]
unique(meta[,"Type"])

patient="BCH869"
patients=unlist(strsplit(colnames(a),"-",fixed=TRUE))[seq(1,(3*ncol(a))-1,3)]
mat=a[,which(meta[,"Type"]=="Malignant" & patients==patient)]
n=a[,which(meta[,"Type"]=="Immune_cell" | meta[,"Type"]=="Oligodendrocyte")]
mat=cbind(n,mat)

normal=1:ncol(n)
tumor=(ncol(n)+1):ncol(mat)

regions=read.table("chromosome_full_positions_grch38.txt",sep="\t",row.names = 1,header = T)
gene_pos=getGenePositions(rownames(mat))
mat=filterMatrix(mat,gene_pos[,"hgnc_symbol"],minCells=10)
normFactor=calcNormFactors(mat)
l=plotAll(mat,normFactor,regions,gene_pos,paste(patient,"_CNVs",sep=""),normal=normal,tumor=tumor)

png(paste(patient,".png",sep=""),width = 1000,height = 600)
plotChromosomeHeatmap(mat[,colnames(mat)[c(normal,tumor)]],normal = normal,plotcells = 1:ncol(mat), gene_pos = gene_pos,windowsize = 101,thresh = 0.8,expThresh = 0.2,chr=T,colo=c(rep("blue",length(normal)),rep("red",length(tumor))))
dev.off()
  ```


