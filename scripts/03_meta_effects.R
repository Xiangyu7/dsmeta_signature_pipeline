#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(data.table)
  library(metafor)
})

opt_list <- list(
  make_option(c("--config"), type="character", help="config yaml"),
  make_option(c("--workdir"), type="character", default="work", help="work dir")
)
opt <- parse_args(OptionParser(option_list=opt_list))
cfg <- yaml::read_yaml(opt$config)

workdir <- opt$workdir
outdir <- cfg$project$outdir
gse_list <- cfg$geo$gse_list

meta_model <- cfg$meta$model
min_sign <- as.numeric(cfg$meta$min_sign_concordance)

all_list <- list()
for (gse in gse_list){
  f <- file.path(workdir, "de", gse, "de.tsv")
  dt <- fread(f)
  all_list[[gse]] <- dt[, .(feature_id, gse, logFC, se, sign, t, P.Value, adj.P.Val)]
}
all <- rbindlist(all_list, use.names=TRUE, fill=TRUE)

sign_stats <- all[!is.na(sign), .(
  n = .N,
  pos = sum(sign > 0),
  neg = sum(sign < 0)
), by=feature_id]
sign_stats[, sign_concordance := pmax(pos, neg) / n]
keep_genes <- sign_stats[sign_concordance >= min_sign, feature_id]

meta_one <- function(d){
  d <- d[!is.na(se) & se > 0]
  if (nrow(d) < 2){
    return(list(beta=NA, se=NA, z=NA, p=NA, tau2=NA, I2=NA, k=nrow(d)))
  }
  yi <- d$logFC
  sei <- d$se
  if (meta_model == "fixed"){
    m <- rma.uni(yi=yi, sei=sei, method="FE")
  } else {
    m <- rma.uni(yi=yi, sei=sei, method="DL")
  }
  beta <- as.numeric(m$b)
  se <- as.numeric(m$se)
  z <- beta / se
  p <- 2 * pnorm(-abs(z))
  I2 <- as.numeric(m$I2)/100
  tau2 <- as.numeric(m$tau2)
  list(beta=beta, se=se, z=z, p=p, tau2=tau2, I2=I2, k=nrow(d))
}

genes <- intersect(unique(all$feature_id), keep_genes)
res <- vector("list", length(genes))
for (i in seq_along(genes)){
  gid <- genes[i]
  d <- all[feature_id == gid]
  m <- meta_one(d)
  res[[i]] <- data.table(
    feature_id = gid,
    meta_logFC = m$beta,
    meta_se = m$se,
    meta_z = m$z,
    meta_p = m$p,
    tau2 = m$tau2,
    I2 = m$I2,
    k = m$k
  )
}
meta_dt <- rbindlist(res, fill=TRUE)
meta_dt[, fdr := p.adjust(meta_p, method="BH")]
meta_dt <- merge(meta_dt, sign_stats[, .(feature_id, n, pos, neg, sign_concordance)], by="feature_id", all.x=TRUE)

dir.create(file.path(outdir, "signature"), recursive=TRUE, showWarnings=FALSE)
fwrite(meta_dt[order(fdr)], file=file.path(outdir, "signature", "gene_meta.tsv"), sep="\t")
message("Saved outputs/signature/gene_meta.tsv")
