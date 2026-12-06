# Run from the project root using Rscript scripts/01_prepare.R
options(stringsAsFactors=FALSE)
.libPaths(c("library", .libPaths()))
dir.create(".cache",showWarnings=FALSE)
source("data/download_data.R", encoding="UTF-8")
source_file <- download_geo_counts()
tab <- read.delim(gzfile(source_file),check.names=FALSE,quote="",comment.char="")
meta <- read.csv("data/source_sample_metadata.csv",check.names=FALSE,fileEncoding="UTF-8-BOM")
raw <- as.matrix(tab[,9:ncol(tab)])
storage.mode(raw) <- "double"
short <- sub("^.*40do_(.*) \\(.*$","\\1",colnames(raw))
stopifnot(!anyDuplicated(short),setequal(short,meta$short_id_in_counts_file),
          all(is.finite(raw)),all(raw>=0))
colnames(raw) <- short
genes <- sub("\\.[0-9]+$","",tab$Transcript)
stopifnot(!anyDuplicated(genes))
rownames(raw) <- genes
samples <- meta[meta$used_in_main_contrast=="yes",]
samples <- samples[order(!grepl("_W_",samples$short_id_in_counts_file),samples$short_id_in_counts_file),]
samples$sample_id <- samples$short_id_in_counts_file
samples$condition <- ifelse(grepl("_W_",samples$sample_id),"Control","Stress")
rownames(samples) <- samples$sample_id
raw8 <- raw[,samples$sample_id,drop=FALSE]
# R round() uses ties to even. This is an explicit approximation, not raw integer counts.
rounded <- round(raw8)
keep <- rowSums(raw8>=10)>=4
annotation <- data.frame(gene_id=genes,original_feature=tab$Transcript,
                        chromosome=tab$chr,feature_length=tab$Length,
                        homer_annotation=tab[["Annotation/Divergence"]])
write.csv(samples,"results/samples_main.csv",row.names=FALSE,fileEncoding="UTF-8")
write.csv(annotation,"results/feature_annotation.csv",row.names=FALSE)
write.csv(raw8,"data/counts_original_fractional.csv")
write.csv(rounded,"data/counts_rounded_for_DESeq2.csv")
write.csv(data.frame(gene_id=genes,retained=keep),"results/prefilter_status.csv",row.names=FALSE)
qc <- data.frame(sample_id=colnames(raw8),condition=samples$condition,
                 sum_feature_counts=colSums(raw8),detected_positive=colSums(raw8>0),
                 detected_ge10=colSums(raw8>=10),fractional_cells=colSums(raw8!=rounded),
                 rounding_signed_total=colSums(rounded-raw8),
                 rounding_absolute_total=colSums(abs(rounded-raw8)))
write.csv(qc,"results/QC_sample_metrics.csv",row.names=FALSE)
saveRDS(list(raw=raw8,rounded=rounded,samples=samples,keep=keep,annotation=annotation),".cache/prepared.rds")
cat("Prepared",nrow(raw8),"features; retained",sum(keep),"; samples",ncol(raw8),"\n")
