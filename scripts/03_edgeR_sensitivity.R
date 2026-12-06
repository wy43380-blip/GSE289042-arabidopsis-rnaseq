options(stringsAsFactors=FALSE)
.libPaths(c("library", .libPaths()))
suppressPackageStartupMessages({library(edgeR);library(ggplot2)})
x<-readRDS(".cache/prepared.rds")
group<-factor(x$samples$condition,levels=c("Control","Stress"))
design<-model.matrix(~group)
fit_edge<-function(ct){
 y<-DGEList(ct,group=group);y<-calcNormFactors(y,method="TMM")
 y<-estimateDisp(y,design,robust=TRUE)
 fit<-glmQLFit(y,design,robust=TRUE)
 tt<-topTags(glmQLFTest(fit,coef=2),n=Inf,sort.by="none")$table
 tt$gene_id<-rownames(tt);rownames(tt)<-NULL
 tt$direction<-ifelse(tt$FDR<.05 & tt$logFC>1,"Up",ifelse(tt$FDR<.05 & tt$logFC< -1,"Down","Not significant"))
 list(table=tt,normalization=y$samples)
}
rawfit<-fit_edge(x$raw[x$keep,]);roundedfit<-fit_edge(x$rounded[x$keep,])
e<-rawfit$table;er<-roundedfit$table
write.csv(e,"results/edgeR_original_fractional_results.csv",row.names=FALSE)
write.csv(er,"results/edgeR_rounded_results.csv",row.names=FALSE)
write.csv(data.frame(sample_id=rownames(rawfit$normalization),rawfit$normalization),"results/edgeR_TMM_factors.csv",row.names=FALSE)
d<-read.csv("results/DESeq2_all_results.csv")
metrics<-function(a,b,id="gene_id",fcA="log2FoldChange",fcB="logFC"){
 aa<-a[[id]][a$direction!="Not significant"];bb<-b[[id]][b$direction!="Not significant"]
 z<-merge(a[,c(id,fcA)],b[,c(id,fcB)],by=id)
 u<-length(union(aa,bb));it<-intersect(aa,bb)
 c(DEG_A=length(aa),DEG_B=length(bb),intersection=length(it),union=u,Jaccard=length(it)/u,logFC_Pearson=cor(z[[2]],z[[3]],use="complete.obs"),shared_direction_agreement=mean(sign(z[[2]][z[[id]]%in%it])==sign(z[[3]][z[[id]]%in%it])))
}
m1<-metrics(d,e)
m2<-metrics(er,e,fcA="logFC",fcB="logFC")
sm<-rbind(data.frame(comparison="DESeq2_rounded_vs_edgeR_fractional",metric=names(m1),value=unname(m1)),data.frame(comparison="edgeR_rounded_vs_edgeR_fractional",metric=names(m2),value=unname(m2)))
write.csv(sm,"results/sensitivity_method_summary.csv",row.names=FALSE)
cmp<-merge(d[,c("gene_id","log2FoldChange","padj","direction")],e[,c("gene_id","logFC","FDR","direction")],by="gene_id",suffixes=c("_DESeq2","_edgeR"))
write.csv(cmp,"results/sensitivity_method_comparison.csv",row.names=FALSE)
p<-ggplot(cmp,aes(log2FoldChange,logFC))+geom_point(size=.6,alpha=.3,color="#3978A8")+geom_abline(slope=1,intercept=0,color="#C35B42")+coord_equal()+theme_bw(base_size=12)+labs(x="DESeq2 log2FC (rounded counts)",y="edgeR log2FC (original fractional counts)",title="Agreement between two analysis methods")
ggsave("figures/10_method_sensitivity.png",p,width=6.5,height=6,dpi=300,bg="white")
ggsave("figures/10_method_sensitivity.pdf",p,width=6.5,height=6,device=cairo_pdf)
capture.output(sessionInfo(),file="results/sessionInfo_edgeR.txt")
print(sm)
