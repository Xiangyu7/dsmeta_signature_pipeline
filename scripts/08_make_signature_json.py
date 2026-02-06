#!/usr/bin/env python3
import argparse, json
from pathlib import Path
import yaml
import pandas as pd
import numpy as np
from rich import print

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--workdir", default="work")
    args = ap.parse_args()
    cfg = yaml.safe_load(open(args.config, "r", encoding="utf-8"))
    outdir = Path(cfg["project"]["outdir"])
    top_n = int(cfg["meta"]["top_n"])
    min_sign = float(cfg["meta"]["min_sign_concordance"])

    ens_path = outdir / "signature" / "gene_meta_ensemble.tsv"
    if ens_path.exists():
        df = pd.read_csv(ens_path, sep="\t")
        df = df.dropna(subset=["meta_logFC","meta_z","fdr"]).copy()
        # smaller ensemble_rank_up => more up (since it's a rank percentile)
        df["signed_score"] = np.where(df["meta_logFC"] > 0, -df["ensemble_rank_up"], df["ensemble_rank_up"])
    else:
        df = pd.read_csv(outdir / "signature" / "gene_meta.tsv", sep="\t")
        df = df.dropna(subset=["meta_logFC","meta_z","fdr"]).copy()
        df["signed_score"] = -df["meta_z"]

    if "sign_concordance" in df.columns:
        df = df[df["sign_concordance"] >= min_sign]

    df = df.sort_values("signed_score")
    up = df.head(top_n).copy()
    down = df.tail(top_n).copy()

    sig_dir = outdir / "signature"
    sig_dir.mkdir(parents=True, exist_ok=True)

    up["weight"] = np.clip(np.abs(up["meta_z"]), 0, 10)
    down["weight"] = np.clip(np.abs(down["meta_z"]), 0, 10)

    (sig_dir / "up_genes.txt").write_text("\n".join(up["feature_id"].astype(str)), encoding="utf-8")
    (sig_dir / "down_genes.txt").write_text("\n".join(down["feature_id"].astype(str)), encoding="utf-8")

    payload = {
        "name": cfg["project"]["name"],
        "top_n": top_n,
        "filters": {"min_sign_concordance": min_sign},
        "up_genes": up[["feature_id","meta_logFC","meta_z","fdr","weight"]].rename(columns={"feature_id":"gene"}).to_dict(orient="records"),
        "down_genes": down[["feature_id","meta_logFC","meta_z","fdr","weight"]].rename(columns={"feature_id":"gene"}).to_dict(orient="records"),
    }
    (sig_dir / "disease_signature_meta.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print("[green]Saved signature outputs.[/green]")

if __name__ == "__main__":
    main()
