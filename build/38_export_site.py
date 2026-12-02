"""Copy the explorer into the GitHub Pages repository as a standalone site.

The claude.ai artifact host wraps explorer/index.html in its own <head> (charset, viewport, a small reset).
GitHub Pages serves files as they are, so the exported index.html gets that head added here.
"""
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "explorer"
DEST = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parents[1] / "soybase_grin_pedigree_explorer"

HEAD = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">
<style>:root{padding-top:env(safe-area-inset-top,0px);padding-bottom:env(safe-area-inset-bottom,0px)}body{margin:0;font-size:14px}img{max-width:100%}[hidden]{display:none!important}</style>
</head>
<body>
"""

page = (SRC / "index.html").read_text(encoding="utf8")
(DEST / "index.html").write_text(HEAD + page + "\n</body>\n</html>\n", encoding="utf8")
for f in ["graph.json", "paint.json", "snps.json", "loci.json", "seq.json"]:
    shutil.copy2(SRC / f, DEST / f)
(DEST / "geno").mkdir(exist_ok=True)
for old in (DEST / "geno").glob("*"):
    old.unlink()
for f in sorted((SRC / "geno").glob("*.txt")):
    shutil.copy2(f, DEST / "geno" / f.name)
(DEST / "build").mkdir(exist_ok=True)
for f in ["04_build_trios.py", "pedigree.py", "grin_prose.py", "36_build_explorer_data.py", "37_build_loci.py", "38_export_site.py", "39_registrations.py", "40_grin_observations.py", "46_sequencing.py"]:
    shutil.copy2(ROOT / "scripts" / f, DEST / "build" / f)
# sequencing source tables (shared with the SoybeanPedigreeApp repository)
(DEST / "build" / "sequencing").mkdir(exist_ok=True)
for f in sorted((ROOT / "data" / "sequencing").glob("*")):
    shutil.copy2(f, DEST / "build" / "sequencing" / f.name)
(DEST / ".nojekyll").touch()
print("exported to", DEST)
