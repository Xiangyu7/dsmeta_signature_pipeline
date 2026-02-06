#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(data.table)
  library(limma)
})

opt_list <- list(
  make_option(c("--config"), type="character", help="config yaml"),
  make_option(c("--workdir"), type="character", default="work", help="work dir")
)
opt <- parse_args(OptionParser(option_list=opt_list))
cfg <- yaml::read_yaml(opt$config)

workdir <- opt$workdir
gse_list <- cfg$geo$gse_list

label_mode <- cfg$labeling$mode
regex_rules <- cfg$labeling$regex_rules
explicit <- cfg$labeling$explicit
covariates <- cfg$de$covariates

qc_remove_outliers <- isTRUE(cfg$de$qc$remove_outliers)
pca_outlier_z <- as.numeric(cfg$de$qc$pca_outlier_z)

assign_groups_regex <- function(pheno_dt, rules){
  fields <- c("title","source_name_ch1","characteristics_ch1","description")
  for (f in fields) if (!(f %in% names(pheno_dt))) pheno_dt[, (f) := ""]
  text <- apply(pheno_dt[, ..fields], 1, function(x) paste(x, collapse=" | "))
  text_l <- tolower(text)

  match_any <- function(patterns){
    if (length(patterns) == 0) return(rep(FALSE, length(text_l)))
    Reduce(`|`, lapply(patterns, function(p) grepl(tolower(p), text_l, perl=TRUE)))
  }
  is_case <- match_any(unlist(rules$case$any))
  is_ctrl <- match_any(unlist(rules$control$any))

  group <- rep(NA_character_, length(text_l))
  group[is_case & !is_ctrl] <- "case"
  group[is_ctrl & !is_case] <- "control"
  return(group)
}

pca_outliers <- function(expr_mat){
  x <- t(expr_mat)
  x <- scale(x)
  pc <- prcomp(x, center=TRUE, scale.=FALSE)
  scores <- pc$x[,1:2, drop=FALSE]
  d <- sqrt(rowSums(scores^2))
  z <- (d - mean(d, na.rm=TRUE)) / sd(d, na.rm=TRUE)
  which(z > pca_outlier_z)
}

for (gse in gse_list){
  message("DE (limma) for ", gse)
  gdir <- file.path(workdir, "geo", gse)
  expr_dt <- fread(file.path(gdir, "expr.tsv"))
  pheno_dt <- fread(file.path(gdir, "pheno.tsv"))

  feature_id <- expr_dt$feature_id
  expr_dt[, feature_id := NULL]
  expr <- as.matrix(expr_dt)
  rownames(expr) <- feature_id
  colnames(expr) <- colnames(expr_dt)

  setkey(pheno_dt, gsm)
  pheno_dt <- pheno_dt[colnames(expr), nomatch=0]
  if (nrow(pheno_dt) != ncol(expr)){
    stop("Pheno-sample mismatch for ", gse)
  }

  if (label_mode == "explicit"){
    m <- explicit[[gse]]
    if (is.null(m)) stop("Missing explicit labels for ", gse)
    group <- rep(NA_character_, nrow(pheno_dt))
    group[pheno_dt$gsm %in% m$case_gsm] <- "case"
    group[pheno_dt$gsm %in% m$control_gsm] <- "control"
  } else {
    rules <- regex_rules[[gse]]
    if (is.null(rules)) stop("Missing regex_rules for ", gse)
    group <- assign_groups_regex(pheno_dt, rules)
  }

  pheno_dt[, group := group]
  keep <- which(!is.na(pheno_dt$group))
  if (length(keep) < 4) stop("Too few labeled samples for ", gse, ". Check rules.")
  pheno_dt <- pheno_dt[keep]
  expr <- expr[, keep, drop=FALSE]

  if (qc_remove_outliers){
    out_idx <- pca_outliers(expr)
    if (length(out_idx) > 0){
      message("Removing PCA outliers: ", paste(pheno_dt$gsm[out_idx], collapse=", "))
      keep2 <- setdiff(seq_len(nrow(pheno_dt)), out_idx)
      pheno_dt <- pheno_dt[keep2]
      expr <- expr[, keep2, drop=FALSE]
    }
  }

  pheno_dt[, group := factor(group, levels=c("control","case"))]
  covs <- covariates
  covs <- covs[covs %in% names(pheno_dt)]
  fml <- if (length(covs) == 0) {
    "~ 0 + group"
  } else {
    paste0("~ 0 + group + ", paste(covs, collapse=" + "))
  }
  design <- model.matrix(as.formula(fml), data=pheno_dt)
  colnames(design) <- make.names(colnames(design))

  fit <- lmFit(expr, design)
  cn_case <- grep("^groupcase$", colnames(design), value=TRUE)
  cn_ctrl <- grep("^groupcontrol$", colnames(design), value=TRUE)
  if (length(cn_case)!=1 || length(cn_ctrl)!=1) stop("Group columns not found for ", gse)

  cont <- makeContrasts(contrasts=paste0(cn_case, "-", cn_ctrl), levels=design)
  fit2 <- eBayes(contrasts.fit(fit, cont))

  tab <- topTable(fit2, number=Inf, sort.by="none")
  tab_dt <- as.data.table(tab, keep.rownames="feature_id")
  tab_dt[, gse := gse]
  tab_dt[, se := ifelse(t == 0, NA_real_, abs(logFC / t))]
  tab_dt[, sign := sign(logFC)]

  out_gdir <- file.path(workdir, "de", gse)
  dir.create(out_gdir, recursive=TRUE, showWarnings=FALSE)
  fwrite(pheno_dt, file=file.path(out_gdir, "pheno_labeled.tsv"), sep="\t")
  fwrite(tab_dt, file=file.path(out_gdir, "de.tsv"), sep="\t")
}

message("Done DE.")
