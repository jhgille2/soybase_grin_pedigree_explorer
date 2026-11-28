"""Resolve GRIN pedigrees of genotyped accessions into trios / covered pedigrees.

Outputs work/trios.jsonl, one record per progeny whose pedigree is fully covered by
genotyped ancestors (plus work/pedigree_resolution.tsv summarising every accession).
"""
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from pedigree import classify_text, cover, norm, parse, split_definitions, strip_prefix, top_parents, Name, Cross

ROOT = Path(__file__).resolve().parents[1]
W = ROOT / "work"
samples = pd.read_csv(W / "G50k_samples.txt", header=None)[0].tolist()
sidx = {s: i for i, s in enumerate(samples)}
D = np.load(W / "D50k.npy", mmap_mode="r")

grin = {}
for line in open(ROOT / "data_raw/grin/grin_accessions.jsonl", encoding="utf8"):
    r = json.loads(line)
    grin[r["sample"]] = r

# PIconversion names (one common name per sample id)
conv = {}
with gzip.open(ROOT / "data_raw/soysnp50k/glyma.Wm82.gnm2.div.Song_Hyten_2015.PIconversion.txt.gz", "rt", encoding="utf8", errors="replace") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and f[1].strip():
            conv[f[0].strip()] = f[1].strip()


def base_accession(s):
    m = re.match(r"^(PI|FC)(\d+)([A-Z]?)(-\d+)?$", s)
    return (m.group(1) + m.group(2), m.group(3), m.group(4)) if m else (s, "", None)


# ---------------------------------------------------------------- name index
# priority 0: accession number itself; 1: cultivar / GRIN names; 2: PIconversion common name
index = defaultdict(lambda: defaultdict(set))


def add(key_name, s, prio):
    k = norm(key_name)
    if len(k) >= 2:
        index[k][prio].add(s)


# priorities: 0 exact accession id | 1 sub-lines of a base accession | 2 GRIN cultivar field
#             3 other GRIN names | 4 PIconversion common name
accid_rec = {r.get("accid"): r for r in grin.values()}


def grin_accid(sample):
    m = re.match(r"^(PI|FC)(\d+)([A-Z]?)(-\d+)?$", sample)
    if not m:
        return None
    return f"{m.group(1)} {m.group(2)}" + (f" {m.group(3)}" if m.group(3) else "")


rec_of = {}
for s in samples:
    base, suf, dash = base_accession(s)
    add(s, s, 0)
    if dash:
        add(base + suf, s, 1)
    if suf:
        add(base, s, 1)
    if not dash and not suf:
        add(base, s, 0)
    r = grin.get(s) or accid_rec.get(grin_accid(s))
    rec_of[s] = r
    if r and "error" not in r:
        if r.get("cultivar"):
            add(r["cultivar"], s, 2)
        for nm in r.get("names", []):
            if nm["name"]:
                add(nm["name"], s, 3)
    if s in conv:
        add(conv[s], s, 4)
    if not re.match(r"^(PI|FC)\d", s):
        add(s, s, 2)  # breeder-seed samples named by cultivar

GENE_TOKEN = re.compile(r"^(?:[a-z]{1,4}\d*[a-z]?\d*(?:-[a-z0-9]+)?|[A-Z][a-z]{1,3}\d+[a-z]?(?:-[a-z0-9]+)?|sib|rj\d|Rps\d\w*)$")
ALIAS = {"WM": "Williams", "WILL": "Williams", "WMS": "Williams", "H": "Harosoy"}


def _lookup(name):
    k = norm(name)
    tiers = index.get(k)
    if not tiers:
        return []
    for prio in (0, 1, 2, 3, 4):
        if tiers.get(prio):
            return sorted(tiers[prio])
    return []


def resolve(name):
    m = re.match(r"^\s*([A-Za-z]{1,4})\s?\d\s*$", name)  # 'Wm6', 'H6' = recurrent-parent shorthand
    if m and m.group(1).upper() in ALIAS:
        return _lookup(ALIAS[m.group(1).upper()])
    hits = _lookup(name)
    if hits:
        return hits
    n = name.strip().strip("'\"")
    n = re.sub(r"^(?:Asgrow|Pioneer|cv\.?)\s+", "", n, flags=re.I)
    hits = _lookup(n)
    if hits:
        return hits
    # trailing gene symbols / annotations: 'Clark rj1', 'L76-1988 Rps2 Rmd-c Rj2', 'L64-2281 sib'
    toks = re.split(r"[\s,;]+", n)
    while len(toks) > 1 and GENE_TOKEN.match(toks[-1]):
        if toks[-1] == "sib":  # a sib is not the line itself
            return []
        toks = toks[:-1]
        hits = _lookup(" ".join(toks))
        if hits:
            return hits
    m = re.match(r"^([A-Za-z]+)\s*\d*$", n)  # 'Wm6' = Williams(6)
    if m and m.group(1).upper() in ALIAS:
        return _lookup(ALIAS[m.group(1).upper()])
    return []


def max_divergence(ids):
    if len(ids) < 2:
        return 0.0
    ii = [sidx[i] for i in ids]
    sub = np.asarray(D[np.ix_(ii, ii)])
    return float(sub.max())


rows, trios = [], []
for s in samples:
    r = rec_of.get(s)
    status = (r or {}).get("status", "")
    ped = (r or {}).get("pedigree", "") or ""
    taxon = (r or {}).get("taxon", "")
    row = dict(sample=s, name=(r or {}).get("cultivar") or conv.get(s, ""), status=status, taxon=taxon,
               origin=(r or {}).get("origin", ""), received=(r or {}).get("received", ""), pedigree=ped,
               ped_class=classify_text(ped), resolution="no_pedigree")
    if ped:
        main, defs = split_definitions(ped)
        main = strip_prefix(main)
        tree = parse(main)
        cov = cover(tree, resolve, defs) if tree is not None else None
        if tree is None:
            row["resolution"] = "unparsed"
        elif cov is None:
            missing = [n.name for n in __import__("pedigree").names_in(tree) if not resolve(n.name)]
            row["resolution"] = "incomplete"
            row["missing"] = "; ".join(missing[:8])
        else:
            # drop self-references and dedupe groups
            groups = []
            for g in cov:
                g = tuple(x for x in g if x != s and not x.startswith(base_accession(s)[0] + "-"))
                if not g:
                    continue
                if g not in groups:
                    groups.append(g)
            if not groups:
                row["resolution"] = "self_reference"
            else:
                amb = [g for g in groups if len(g) > 6 or max_divergence(g) > 0.15]
                tp = top_parents(tree)
                direct = all(isinstance(t, Name) and resolve(t.name) for t in tp)
                bc = max((n.bc for n in __import__("pedigree").names_in(tree)), default=1)
                kind = ("selection" if len(groups) == 1 else
                        "biparental" if (len(tp) == 2 and direct and len(groups) == 2 and bc == 1) else
                        "backcross" if bc > 1 else "multiparent")
                row.update(resolution="ambiguous_names" if amb else "covered", kind=kind,
                           ancestors=" | ".join(",".join(g) for g in groups), n_groups=len(groups))
                if not amb:
                    trios.append(dict(progeny=s, kind=kind, groups=[list(g) for g in groups],
                                      ped_class=row["ped_class"], pedigree=ped, main=main))
    rows.append(row)

df = pd.DataFrame(rows)
df.to_csv(W / "pedigree_resolution.tsv", sep="\t", index=False)
with open(W / "trios.jsonl", "w", encoding="utf8") as fh:
    for t in trios:
        fh.write(json.dumps(t) + "\n")
print(df.resolution.value_counts())
print(pd.Series([t["kind"] for t in trios]).value_counts())
