#!/usr/bin/env python3
import argparse
from pathlib import Path
import yaml
import pandas as pd
import numpy as np
from scipy.stats import norm
from rich import print

def stouffer_signed(pvals, signs, weights=None):
    z = signs * norm.isf(pvals/2.0)
    if weights is None:
        weights = np.ones_like(z)
    zc = np.sum(weights*z) / np.sqrt(np.sum(weights**2))
    p = 2*norm.sf(abs(zc))
    return zc, p

def bh_fdr(p):
    p = np.asarray(p)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * m / (np.arange(1, m+1))
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.clip(q, 0, 1)
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--workdir", default="work")
    args = ap.parse_args()
    cfg = yaml.safe_load(open(args.config, "r", encoding="utf-8"))
    workdir = Path(args.workdir)
    outdir = Path(cfg["project"]["outdir"])

    min_conc = float(cfg.get("pathway_meta", {}).get("min_concordance", 0.7))
    gse_list = cfg["geo"]["gse_list"]

    gsea_dir = workdir / "gsea"
    files = list(gsea_dir.glob("*.tsv"))
    if not files:
        raise SystemExit("No GSEA files found. Run scripts/06_gsea_fgsea.R first.")

    gsea = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)
    gsea = gsea[gsea["gse"].isin(gse_list)].copy()

    pdir = outdir / "pathways"
    pdir.mkdir(parents=True, exist_ok=True)

    for lib in sorted(gsea["lib"].unique()):
        sub = gsea[gsea["lib"] == lib].copy()
        rows = []
        for pw, d in sub.groupby("pathway"):
            d = d.dropna(subset=["pval","NES"])
            if len(d) < 2:
                continue
            pvals = d["pval"].values.clip(1e-300, 1.0)
            signs = np.sign(d["NES"].values)
            pos = int(np.sum(signs > 0)); neg = int(np.sum(signs < 0))
            conc = max(pos, neg) / len(signs)
            if conc < min_conc:
                continue
            zc, pmeta = stouffer_signed(pvals, signs)
            rows.append({
                "pathway": pw,
                "k": len(d),
                "pos": pos,
                "neg": neg,
                "concordance": conc,
                "mean_NES": float(d["NES"].mean()),
                "meta_z": float(zc),
                "meta_p": float(pmeta),
            })
        out = pd.DataFrame(rows)
        if out.empty:
            print(f"[yellow]No pathways passed concordance for {lib}[/yellow]")
            continue
        out["fdr"] = bh_fdr(out["meta_p"].values)
        out = out.sort_values("meta_p")
        out.to_csv(pdir / f"{lib}_meta.tsv", sep="\t", index=False)
        print(f"[green]Saved[/green] {pdir / (lib + '_meta.tsv')}")

if __name__ == "__main__":
    main()
