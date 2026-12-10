## load libraries


library(DESeq2)
library(limma)
library(ggplot2)


## load in the raw counts from sequencing and ensure correct file format

dsq2 <- read.delim("~/raw_counts.tsv")
dsq <- dsq2
rownames(dsq)<-dsq2$gene_id
dsq <- dsq[,-c(1,2)]

## load in metadata. Ln=Litter number
metad <- read.delim("~/metadata.tsv")
colnames(metad) <- c("sample", "genotype", "ln", "sex")
metad$ln <- as.factor(metad$ln) #as ln is numerical, transform to factor

## run differential expression analysis
dsq <- DESeqDataSetFromMatrix(countData = dsq,
                              colData = cdt,
                              design=~genotype+ln+sex)
dsq <- DESeq(dsq)
resultsNames(dsq) 
res <- results(dsq, contrast = c("genotype", "HOZ", "WT"))

## create PCA plot - Fig. 2 D
vsd <- vst(dsq, blind = FALSE) 
vsd_mat <- assay(vsd)
vsd_mat_corrected <- removeBatchEffect(vsd_mat, batch = vsd$ln)
vsd_mat_corrected <- removeBatchEffect(vsd_mat, batch = vsd$ln, batch2=vsd$sex)
assay(vsd) <- vsd_mat_corrected

plotPCA(vsd, intgroup = c("genotype"), ntop=1000)+
  theme_bw()+
  scale_color_manual(values=c("#f88ba4ff", '#c8def9ff'))+
  theme(text=element_text(size=14), 
        aspect.ratio = 1.2)

## create volcano plot - Fig. 2 E

res$gene <- dsq2$gene 
head(res)
res <- as.data.frame(res)
res <- na.omit(res)
res$FC<-res[,2]
res$diffexpressed <- " "
res[res[,2]>1 & res$padj<0.05,]$diffexpressed <- "UP"
res[res[,2]<(-1) & res$padj<0.05,]$diffexpressed <- "DOWN"
head(res)
table(res$diffexpressed)

p<-ggplot(res, aes(FC, -log10(padj), label=gene, color=diffexpressed)) + #volcanoplot with log2Foldchange versus pvalue
  geom_point(alpha=0.7, size=2) +
  scale_color_manual(values=c("#999999", "#377eb8", "#e41a1c"))+
  theme_classic()+  geom_hline(yintercept = 1, linetype="dashed", colour="grey")+
  geom_vline(xintercept = c(-1,1), linetype="dashed", colour="grey")+
  theme(text=element_text(size=15), legend.position="bottom")+
  ggtitle(label="")+
  xlab(label="")+
  ylab(label="-log10(padj)")

## extract the results table

write.csv(res, file="Deseq_res.csv")
