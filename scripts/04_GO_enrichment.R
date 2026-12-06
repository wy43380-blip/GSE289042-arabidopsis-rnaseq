options(stringsAsFactors=FALSE)
.libPaths(c("library", .libPaths()))
suppressPackageStartupMessages({library(AnnotationDbi);library(org.At.tair.db);library(GO.db);library(ggplot2)})
r<-read.csv("results/DESeq2_all_results.csv")
# A gene can enter the foreground only if it has a finite adjusted P value.
eligible<-r$gene_id[!is.na(r$padj)&is.finite(r$padj)]
dbkeys<-intersect(eligible,keys(org.At.tair.db,keytype="TAIR"))
ann<-AnnotationDbi::select(org.At.tair.db,keys=dbkeys,keytype="TAIR",columns=c("GOALL","ONTOLOGYALL"))
ann<-unique(ann[!is.na(ann$GOALL)&ann$ONTOLOGYALL=="BP",c("TAIR","GOALL")])
names(ann)<-c("gene_id","GO_ID")
write.csv(ann,"results/GO_BP_gene_mapping.csv",row.names=FALSE)
sym<-AnnotationDbi::select(org.At.tair.db,keys=intersect(r$gene_id,keys(org.At.tair.db,keytype="TAIR")),keytype="TAIR",columns=c("SYMBOL","GENENAME"))
write.csv(sym,"results/TAIR_symbol_mapping.csv",row.names=FALSE)
capture.output(AnnotationDbi::metadata(org.At.tair.db),file="results/GO_annotation_metadata.txt")
termsets<-split(ann$gene_id,ann$GO_ID)
termsets<-lapply(termsets,unique)
terms<-AnnotationDbi::select(GO.db,keys=names(termsets),keytype="GOID",columns="TERM")
termname<-setNames(terms$TERM,terms$GOID)
ora<-function(query,universe,direction,background){
 query<-intersect(unique(query),universe);N<-length(universe);n<-length(query)
 z<-lapply(names(termsets),function(id){
   set<-intersect(termsets[[id]],universe);K<-length(set)
   if(K<10||K>500)return(NULL)
   overlap<-intersect(query,set);k<-length(overlap)
   data.frame(direction=direction,background=background,GO_ID=id,description=unname(termname[id]),N=N,n=n,K=K,k=k,GeneRatio=if(n>0)k/n else NA_real_,FoldEnrichment=if(n>0)(k/n)/(K/N) else NA_real_,pvalue=if(k==0)1 else phyper(k-1,K,N-K,n,lower.tail=FALSE),overlap_genes=paste(sort(overlap),collapse=";"))
 })
 z<-do.call(rbind,z);z$padj<-p.adjust(z$pvalue,"BH");z[order(z$padj,z$pvalue),]
}
annotated<-intersect(eligible,unique(ann$gene_id))
out<-list();coverage<-list()
for(d in c("Up","Down")){
 query<-r$gene_id[r$direction==d]
 out[[paste0(d,"_annotated")]]<-ora(query,annotated,d,"Eligible_GO_BP_annotated")
 out[[paste0(d,"_full")]]<-ora(query,eligible,d,"All_eligible_genes")
 coverage[[d]]<-data.frame(direction=d,eligible_total=length(eligible),annotated_background=length(annotated),DEG_total=length(query),DEG_GO_BP_mapped=length(intersect(query,annotated)),mapping_fraction=length(intersect(query,annotated))/length(query))
}
out<-do.call(rbind,out)
write.csv(out,"results/GO_BP_all_backgrounds.csv",row.names=FALSE)
main<-out[out$background=="Eligible_GO_BP_annotated",]
write.csv(main,"results/GO_BP_primary_all_terms.csv",row.names=FALSE)
write.csv(main[main$padj<.05,],"results/GO_BP_primary_significant.csv",row.names=FALSE)
write.csv(do.call(rbind,coverage),"results/GO_mapping_coverage.csv",row.names=FALSE)
write.csv(data.frame(gene_id=eligible,GO_BP_annotated=eligible%in%annotated),"results/GO_background_gene_membership.csv",row.names=FALSE)
for(d in c("Up","Down")){
 z<-head(main[main$direction==d&main$padj<.05,],12)
 if(!nrow(z))next
 z$label<-vapply(z$description,function(s)paste(strwrap(s,width=48),collapse="\n"),character(1))
 z$label<-factor(z$label,levels=rev(unique(z$label)))
 p<-ggplot(z,aes(FoldEnrichment,label,size=k,color=-log10(pmax(padj,1e-100))))+geom_point()+scale_color_gradient(low="#E8A56A",high="#9B263B")+scale_size_continuous(range=c(2.5,8))+theme_bw(base_size=11)+theme(panel.grid.minor=element_blank())+labs(x="Fold enrichment",y=NULL,size="Overlap",color="-log10 adjusted P",title=paste(d,"regulated genes: GO Biological Process"),subtitle="Top 12 significant terms; annotated eligible-gene background")
 ggsave(paste0("figures/11_GO_",d,".png"),p,width=10,height=8,dpi=300,bg="white")
 ggsave(paste0("figures/11_GO_",d,".pdf"),p,width=10,height=8,device=cairo_pdf)
}
counts<-aggregate(padj~direction+background,out,function(z)sum(z<.05))
names(counts)[3]<-"significant_terms"
write.csv(counts,"results/GO_summary.csv",row.names=FALSE)
# Biological interpretation of main conclusions under exclusion of Col_W_1.
rd<-read.csv("results/sensitivity_without_Col_W_1.csv")
elig2<-rd$gene_id[!is.na(rd$padj)&is.finite(rd$padj)]
univ2<-intersect(elig2,unique(ann$gene_id))
sens<-do.call(rbind,lapply(c("Up","Down"),function(d)ora(rd$gene_id[rd$direction==d],univ2,d,"Without_Col_W_1")))
write.csv(sens,"results/GO_without_Col_W_1_all_terms.csv",row.names=FALSE)
capture.output(sessionInfo(),file="results/sessionInfo_GO.txt")
print(counts)
