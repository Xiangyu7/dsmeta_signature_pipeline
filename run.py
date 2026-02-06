#!/usr/bin/env python3
import argparse, subprocess, shutil, sys, os
from pathlib import Path
import yaml
from rich.console import Console

console = Console()

# Resolve Rscript/python from the same conda env as the running interpreter
_env_bin = Path(sys.executable).resolve().parent
RSCRIPT = str(_env_bin / "Rscript") if (_env_bin / "Rscript").exists() else "Rscript"
PYTHON  = sys.executable

def sh(cmd):
    console.print(f"[bold cyan]$ {' '.join(cmd)}[/bold cyan]")
    env = os.environ.copy()
    env["PATH"] = str(_env_bin) + os.pathsep + env.get("PATH", "")
    r = subprocess.run(cmd, env=env)
    if r.returncode != 0:
        raise SystemExit(r.returncode)

def ensure_dir(p):
    Path(p).mkdir(parents=True, exist_ok=True)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()

    cfg = yaml.safe_load(open(args.config, "r", encoding="utf-8"))
    outdir = cfg["project"]["outdir"]
    workdir = cfg["project"]["workdir"]
    ensure_dir(outdir); ensure_dir(workdir)

    # snapshot config for reproducibility
    cfg_snap = Path(outdir) / "config_snapshot.yaml"
    shutil.copyfile(args.config, cfg_snap)

    sh([RSCRIPT, "scripts/01_fetch_geo.R", "--config", str(cfg_snap), "--workdir", workdir])
    sh([RSCRIPT, "scripts/02_de_limma.R", "--config", str(cfg_snap), "--workdir", workdir])
    sh([RSCRIPT, "scripts/03_meta_effects.R", "--config", str(cfg_snap), "--workdir", workdir])
    sh([PYTHON, "scripts/04_rank_aggregate.py", "--config", str(cfg_snap), "--workdir", workdir])
    sh([PYTHON, "scripts/05_fetch_genesets.py", "--config", str(cfg_snap), "--workdir", workdir])
    sh([RSCRIPT, "scripts/06_gsea_fgsea.R", "--config", str(cfg_snap), "--workdir", workdir])
    sh([PYTHON, "scripts/07_pathway_meta.py", "--config", str(cfg_snap), "--workdir", workdir])
    sh([PYTHON, "scripts/08_make_signature_json.py", "--config", str(cfg_snap), "--workdir", workdir])
    if cfg.get("report", {}).get("enable", True):
        sh([PYTHON, "scripts/09_make_report.py", "--config", str(cfg_snap), "--workdir", workdir])

    console.print(f"[bold green]Done.[/bold green] Outputs in: {outdir}")

if __name__ == "__main__":
    main()
