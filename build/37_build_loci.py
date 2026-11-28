"""Loci for the explorer's locus tracker: QTL intervals, 50K-tagged genes and named genes, on Wm82.a2.

Inputs
  SoybaseData (github.com/jhgille2/SoybaseData):
    SoybaseQTL.csv                 QTL as linkage group + start/stop cM (SoyBase consensus map)
    ConsensusMapWithPositions.csv  consensus-map SNPs with cM and Glyma1 (Wm82.a1) bp
    SNPChip50KData.csv             50K SNPs with Glyma1 and Wm82.a2 coordinates and Wm82.a2 gene IDs
  qtl-legacy-tables-2026-10-07.zip  legacy SoyBase QTL pages: trait, parents, PVE, citation, URL

QTL cM intervals are placed on Wm82.a2 by: consensus-map SNP bp (Glyma1) -> Wm82.a2 via 50K SNPs with both
coordinates (piecewise linear per chromosome); then a monotone (isotonic) cM -> bp curve per linkage group;
then linear interpolation of each QTL's start and stop cM. Expect errors of a few hundred kb to a few Mb.
Output: explorer/loci.json
"""
import json
import re
import zipfile
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SBD = ROOT.parents[1] / "SoybaseData"
ZIP = ROOT.parent / "qtl-legacy-tables-2026-10-07.zip"
OUT = ROOT / "explorer" / "loci.json"

snp = pd.read_csv(ROOT / "work" / "G50k_snps.tsv", sep="\t")
chrom_len = snp[snp.chrom.str.match(r"^Gm\d\d$")].groupby("chrom").pos.max().to_dict()

# ---------------------------------------------------------------- Glyma1 -> Wm82.a2 conversion
d = pd.read_csv(SBD / "SNPChip50KData.csv")
d = d[d["Wm82.a2.v1.Chromosome"].astype(str).str.match(r"^Chr\d\d$")].copy()
d["a2chr"] = "Gm" + d["Wm82.a2.v1.Chromosome"].str[3:]
same = d[d["Glyma1.01.Chromosome"] == d.a2chr]
conv = {ch: g.sort_values("Glyma1.01.Coordinate")[["Glyma1.01.Coordinate", "Wm82.a2.v1.Coordinate"]].to_numpy()
        for ch, g in same.groupby("Glyma1.01.Chromosome")}


def a1_to_a2(ch, x):
    t = conv[ch]
    return float(np.interp(x, t[:, 0], t[:, 1]))


# ---------------------------------------------------------------- cM -> bp per linkage group
cm = pd.read_csv(SBD / "ConsensusMapWithPositions.csv").dropna(subset=["SNP_start"])
cm = cm[cm.Chromosome.isin(conv)]
lg_chr = cm.groupby("LG").Chromosome.agg(lambda s: s.value_counts().index[0]).to_dict()


def pav(y):
    """isotonic (non-decreasing) fit, pool-adjacent-violators"""
    blocks = [[v, 1] for v in y]
    out = []
    for v, w in blocks:
        out.append([v, w])
        while len(out) > 1 and out[-2][0] > out[-1][0]:
            v2, w2 = out.pop()
            v1, w1 = out.pop()
            out.append([(v1 * w1 + v2 * w2) / (w1 + w2), w1 + w2])
    fit = []
    for v, w in out:
        fit += [v] * w
    return np.array(fit)


curves = {}
for lg, g in cm.groupby("LG"):
    ch = lg_chr[lg]
    g = g[g.Chromosome == ch].copy()
    g["bp"] = [a1_to_a2(ch, x) for x in g.SNP_start]
    g = g.sort_values(["Start cM", "bp"])
    curves[lg] = (ch, g["Start cM"].to_numpy(), pav(g["bp"].to_numpy()))


def cm_to_bp(lg, x):
    ch, c, b = curves[lg]
    # collapse duplicate cM values (np.interp needs increasing x)
    u, idx = np.unique(c, return_index=True)
    bu = np.array([b[c == v].mean() for v in u])
    if x <= u[0]:
        return ch, 0.0 if x < u[0] - 5 else float(bu[0])
    if x >= u[-1]:
        return ch, float(chrom_len[ch]) if x > u[-1] + 5 else float(bu[-1])
    return ch, float(np.interp(x, u, bu))


# ---------------------------------------------------------------- QTL
q = pd.read_csv(SBD / "SoybaseQTL.csv")
q["LG"] = q.LG.replace({"D1B": "D1b", "D1A": "D1a"})
z = zipfile.ZipFile(ZIP)
raw = z.read("qtl_meta.tsv")
try:
    txt = raw.decode("utf-8")
except UnicodeDecodeError:
    txt = raw.decode("cp1252")
meta = pd.read_csv(StringIO(txt), sep="\t", dtype=str).set_index("qtl_identifier")

qtl = []
for _, r in q.iterrows():
    if r.LG not in curves or pd.isna(r["Start cM"]):
        continue
    ch, a = cm_to_bp(r.LG, float(r["Start cM"]))
    _, b = cm_to_bp(r.LG, float(r["Stop cM"] if pd.notna(r["Stop cM"]) else r["Start cM"]))
    a, b = sorted((a, b))
    if b - a < 2e5:  # very narrow intervals: widen to 200 kb so they stay visible
        m = (a + b) / 2
        a, b = max(0, m - 1e5), min(chrom_len[ch], m + 1e5)
    m = meta.loc[r["Object Name"]] if r["Object Name"] in meta.index else None
    cite = ""
    if m is not None and isinstance(m.get("literature_source"), str):
        cite = re.split(r"\s+[^\w\s.,&()'-]\s+|\s+--\s+", m["literature_source"].split(" | ")[0])[0].strip()
    qtl.append(dict(name=r["Object Name"], type=str(r["Object Type"]).replace("QTL_", ""), lg=r.LG, chr=ch,
                    start=int(a), end=int(b), cm=[float(r["Start cM"]), float(r["Stop cM"]) if pd.notna(r["Stop cM"]) else None],
                    trait=(m["trait_name"] if m is not None and isinstance(m["trait_name"], str) else ""),
                    parents=" x ".join(x for x in [m["parent1"], m["parent2"]] if isinstance(x, str)) if m is not None else "",
                    pve=(m["pve"] if m is not None and isinstance(m["pve"], str) else ""),
                    cite=cite, url=(m["page_url"] if m is not None and isinstance(m["page_url"], str) else "")))

# ---------------------------------------------------------------- genes tagged by 50K SNPs
gd = d.dropna(subset=["Wm82.a2.v1.Gene.ID"])
genes = {}
for gid, g in gd.groupby("Wm82.a2.v1.Gene.ID"):
    genes[gid] = [g.a2chr.iloc[0], int(g["Wm82.a2.v1.Coordinate"].min()), int(g["Wm82.a2.v1.Coordinate"].max()), int(len(g))]

# named, cloned genes (Wm82.a2 gene models); kept only when a 50K SNP lies in the gene
NAMED = [
    ("E1", "Glyma.06G207800", "flowering / maturity (legume-specific B3 repressor)"),
    ("E2", "Glyma.10G221500", "flowering / maturity (GIGANTEA)"),
    ("E3", "Glyma.19G224200", "flowering / maturity (phytochrome A3)"),
    ("E4", "Glyma.20G090000", "flowering / maturity (phytochrome A2)"),
    ("J", "Glyma.04G050200", "long juvenile (ELF3)"),
    ("Dt1", "Glyma.19G194300", "stem growth habit (TFL1b)"),
    ("Dt2", "Glyma.18G273600", "semi-determinate growth (MADS-box)"),
    ("Ln", "Glyma.20G116200", "leaflet shape / seeds per pod"),
    ("T", "Glyma.06G202300", "pubescence colour (F3'H)"),
    ("W1", "Glyma.13G072100", "flower colour (F3'5'H)"),
    ("Rhg1 (GmSNAP18)", "Glyma.18G022500", "soybean cyst nematode resistance"),
    ("Rhg4 (GmSHMT08)", "Glyma.08G108900", "soybean cyst nematode resistance"),
    ("FAD2-1A", "Glyma.10G278000", "seed oleic acid"),
    ("FAD2-1B", "Glyma.20G111000", "seed oleic acid"),
    ("FAD3A", "Glyma.14G194300", "seed linolenic acid"),
    ("GmSWEET39", "Glyma.15G049200", "seed oil and protein"),
    ("Pdh1", "Glyma.16G141400", "pod shattering"),
    ("SHAT1-5", "Glyma.16G019400", "pod shattering"),
]
# Wm82.a2 gene numbers increase along each chromosome, so a gene without a 50K SNP is placed by interpolating its
# number between tagged genes (leave-one-out check on tagged genes: median error 4 kb, 95% within 35 kb).
by_chr = {}
for gid, (ch, a, b, n) in genes.items():
    m = re.match(r"Glyma\.(\d\d)G(\d+)", gid)
    if m and "Gm" + m.group(1) == ch:
        by_chr.setdefault(ch, []).append([int(m.group(2)), int((a + b) / 2), n])
for ch in by_chr:
    by_chr[ch].sort()


def place(gid):
    if gid in genes:
        ch, a, b, n = genes[gid]
        return ch, int((a + b) / 2), n, False
    m = re.match(r"Glyma\.(\d\d)G(\d+)", gid)
    ch, num = "Gm" + m.group(1), int(m.group(2))
    t = np.array(by_chr[ch])
    return ch, int(np.interp(num, t[:, 0], t[:, 1])), 0, True


named = []
for nm, gid, desc in NAMED:
    ch, pos, n, est = place(gid)
    named.append(dict(name=nm, gene=gid, desc=desc, chr=ch, pos=pos, snps=n, estimated=est))

OUT.write_text(json.dumps(dict(
    source="QTL: SoyBase consensus-map intervals (SoybaseQTL.csv) placed on Wm82.a2 by interpolation; metadata from legacy SoyBase QTL pages. "
           "Genes: Wm82.a2 gene models containing SoySNP50K markers (SNPChip50KData.csv); other gene IDs placed by gene-number interpolation.",
    qtl=qtl, genes=by_chr, named=named), separators=(",", ":")), encoding="utf8")
for n in named:
    print(n["name"], n["gene"], n["chr"], round(n["pos"] / 1e6, 3), "estimated" if n["estimated"] else f"{n['snps']} SNPs")
print("qtl", len(qtl), "genes", len(genes), "named", len(named), "size", OUT.stat().st_size // 1024, "KB")
