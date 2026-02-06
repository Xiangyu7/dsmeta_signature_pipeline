#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(data.table)
  library(fgsea)
})

opt_list <- list(
  make_option(c("--config"), type="character", help="config yaml"),
  make_option(c("--workdir"), type="character", default="work", help="work dir")
)
opt <- parse_args(OptionParser(option_list=opt_list))
cfg <- yaml::read_yaml(opt$config)

workdir <- opt$workdir
gse_list <- cfg$geo$gse_list

minSize <- as.integer(cfg$gsea$min_size)
maxSize <- as.integer(cfg$gsea$max_size)
nperm <- as.integer(cfg$gsea$nperm)

gs_dir <- file.path(workdir, "genesets")
genesets <- list()
if (isTRUE(cfg$genesets$enable_reactome) && file.exists(file.path(gs_dir, "reactome.gmt"))){
  genesets[["reactome"]] <- fgsea::gmtPathways(file.path(gs_dir, "reactome.gmt"))
}
if (isTRUE(cfg$genesets$enable_wikipathways) && file.exists(file.path(gs_dir, "wikipathways.gmt"))){
  genesets[["wikipathways"]] <- fgsea::gmtPathways(file.path(gs_dir, "wikipathways.gmt"))
}
if (isTRUE(cfg$genesets$enable_kegg) && file.exists(file.path(gs_dir, "kegg.gmt"))){
  genesets[["kegg"]] <- fgsea::gmtPathways(file.path(gs_dir, "kegg.gmt"))
}
if (length(genesets) == 0) stop("No gene sets available (GMT). Run 05_fetch_genesets.py first.")

dir.create(file.path(workdir, "gsea"), recursive=TRUE, showWarnings=FALSE)

for (gse in gse_list){
  message("GSEA for ", gse)
  de_path <- file.path(workdir, "de", gse, "de.tsv")
  de <- fread(de_path)
  de <- de[!is.na(t)]
  stats <- de$t
  names(stats) <- de$feature_id
  stats <- sort(stats, decreasing=TRUE)

  for (lib in names(genesets)){
    pathways <- genesets[[lib]]
    fg <- fgsea(pathways=pathways, stats=stats, minSize=minSize, maxSize=maxSize, nperm=nperm)
    fg_dt <- as.data.table(fg)
    fg_dt[, gse := gse]
    fg_dt[, lib := lib]
    fwrite(fg_dt, file=file.path(workdir, "gsea", paste0(gse, "__", lib, ".tsv")), sep="\t")
  }
}

message("Done GSEA.")
