if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  Sys.setlocale("LC_CTYPE", "English_United States.utf8")
}
# From the project directory: Rscript --encoding=UTF-8 run_all.R
args<-commandArgs(trailingOnly=FALSE)
filearg<-grep("^--file=",args,value=TRUE)
if(length(filearg))setwd(dirname(normalizePath(sub("^--file=","",filearg[1]))))
for(d in c("data","results","figures","library"))dir.create(d,showWarnings=FALSE)
.libPaths(c("library",.libPaths()))
required<-c("DESeq2","edgeR","org.At.tair.db","GO.db","AnnotationDbi","ggplot2","pheatmap","ggrepel","patchwork","ragg")
missing<-required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))stop("Missing packages: ",paste(missing,collapse=", "),". Run scripts/00_install.R first.")
for(s in c("01_prepare.R","02_DESeq2_QC.R","03_edgeR_sensitivity.R","04_GO_enrichment.R","05_paper_figures.R")){
 cat("\nRunning",s,"\n")
 source(file.path("scripts",s),encoding="UTF-8",chdir=FALSE)
}
capture.output(sessionInfo(), file="results/sessionInfo_run.txt")
cat("Analysis complete; outputs are in results/ and figures/.
")
