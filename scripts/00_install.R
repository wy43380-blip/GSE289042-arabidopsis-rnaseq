if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  Sys.setlocale("LC_CTYPE", "English_United States.utf8")
}
# Install only missing dependencies into this project's library; leave existing user packages intact.
options(repos=c(CRAN="https://cloud.r-project.org"),timeout=600)
dir.create("library",showWarnings=FALSE)
dir.create("results",showWarnings=FALSE)
.libPaths(c("library",.libPaths()))
if(!requireNamespace("BiocManager",quietly=TRUE))install.packages("BiocManager",lib=.libPaths()[1])
pkgs<-c("DESeq2","edgeR","org.At.tair.db","GO.db","AnnotationDbi","ggplot2","pheatmap","ggrepel","patchwork","ragg")
missing<-pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))BiocManager::install(missing,lib=.libPaths()[1],ask=FALSE,update=FALSE)
capture.output(sessionInfo(),file="results/sessionInfo_install.txt")

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Failed to load dependencies: ", paste(missing, collapse=", "))
