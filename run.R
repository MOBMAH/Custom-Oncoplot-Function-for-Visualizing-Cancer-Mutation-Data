library(maftools)
maf = system.file('extdata', 'tcga_laml.maf.gz', package = 'maftools')
maf = read.maf(maf = maf)
oncoplot(maf, top = 40, showTumorSampleBarcodes = TRUE, draw_titv = TRUE)





source("main.R")
my_oncoplot(maf_file = "tcga_laml.maf", top = 40, show_sample_names = TRUE)
















