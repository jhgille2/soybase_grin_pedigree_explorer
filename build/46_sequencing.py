"""Attach public sequencing records to every node of the pedigree explorer.

Sources (in trio_survey/data/sequencing, shared with the SoybeanPedigreeApp
repo, branch claude/project-thread-9r6ikl):
  ena_runs_by_sample.tsv.gz  ENA portal: every Glycine max / soja run,
                             grouped by sample x study x platform x strategy
  ena_assemblies.tsv.gz      ENA portal: genome assemblies (mirrors NCBI)
  soybase_genomes.tsv        SoyBase / LIS Data Store genome assemblies
  soybase_panels.tsv.gz      SoyBase Data Store resequencing / GBS panels

Matching follows R/sequencing.R in that repo: upper-case alphanumeric keys
from a node's name, PI number and synonyms; keys shared by two nodes at the
same rank are dropped; record labels that are bare numbers, under three
characters or species/placeholder words are not used; PI numbers are not
read from records that describe progeny or crosses.

Output: explorer/seq.json  {"meta": ..., "rec": {node_id: [[cat, src, dataset,
detail, accession, url, citation, matched_on], ...]}}
"""
import csv, gzip, json, re, sys, collections
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data" / "sequencing"
EXP = ROOT / "explorer"
csv.field_size_limit(10**8)

SB = "https://data.soybase.org/Glycine/max"
CATS = ["assembly", "long_read", "short_read", "genotyping", "other"]

PANELS = {
    "Wm82.gnm2.div.Valliyodan_Brown_2021": "https://doi.org/10.1038/s41438-021-00473-5",
    "Wm82.gnm2.div.Zhang_Jiang_2020": "https://doi.org/10.1038/s41588-020-0670-1",
    "Wm82.gnm2.div.Torkamaneh_Laroche_2019": "https://doi.org/10.1111/tpj.14481",
    "Wm82.gnm2.div.Torkamaneh_Laroche_2017": "https://doi.org/10.3389/fpls.2017.00939",
    "Wm82.gnm2.div.dosSantos_Valliyodan_2016": "https://doi.org/10.1186/s12863-016-0430-0",
    "Wm82.gnm2.div.Wei_Mesquita_2017": "",
    "Wm82.gnm2.div.Song_Yan_2017": "https://doi.org/10.1534/g3.117.300121",
}
# SoySNP50K is what this site is built on; every genotyped node has it.
SKIP_PANELS = {"Wm82.gnm2.div.Song_Hyten_2015"}

ALIASES = {"WM82": "Williams 82", "WM82ISU01": "Williams 82", "WM82NJAU": "Williams 82",
           "WM82IGA1008": "Williams 82", "ZH13": "Zhonghuang 13", "ZH13IGA1005": "Zhonghuang 13"}
NOT_NAMES = {"GLYCINEMAX", "GLYCINESOJA", "GMAX", "GSOJA", "SOYBEAN", "SOY", "WILD",
             "CULTIVATED", "UNKNOWN", "MISSING", "NOTAPPLICABLE", "NOTCOLLECTED", "NONE",
             "NULL", "LANDRACE", "CULTIVAR", "WILDTYPE", "CONTROL", "MOCK", "ROOT", "LEAF",
             "SEED", "STEM", "FLOWER", "POD", "SHOOT", "NODULE", "WT", "MUTANT", "POPULATION",
             "LABORATORYCULTURE", "PARENT", "CHECK", "BULK", "POOL"}
# Fields that often hold a place or a lab code rather than the line: only
# designations containing a digit are taken from them.
WEAK_FIELDS = {"isolate", "ecotype", "sub_strain"}
STRONG_FIELDS = {"name", "cultivar", "cultivar_name", "variety", "pi"}
ENA_FIELDS = ["cultivar", "cultivar_name", "variety", "strain", "isolate", "ecotype",
              "sub_strain", "sample_title", "sample_alias"]
FIELD_RANK = {"name": 1, "cultivar": 1, "cultivar_name": 1, "variety": 2, "pi": 3, "strain": 4,
              "isolate": 5, "ecotype": 6, "sub_strain": 7, "sample_title": 8, "sample_alias": 9}
PROGENY = re.compile(r"\sx\s|×|/|\bRIL|\bF[2-9]\b|\bcross|\bprogeny|\bpopulation|\bmutant|\bderived", re.I)
PIRX = re.compile(r"\bPI[ _-]?\d{5,6}[A-Z]?\b")


def key(x):
    return re.sub(r"[^A-Z0-9]", "", (x or "").upper())


def usable(k):
    return len(k) >= 3 and re.search(r"[A-Z]", k) and k not in NOT_NAMES


def rows(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", errors="replace", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def gb(b):
    try:
        b = float(b)
    except (TypeError, ValueError):
        return ""
    if not b:
        return ""
    return f"{b/1e9:.1f} Gb" if b >= 1e9 else f"{b/1e6:.0f} Mb"


def tech(text):
    t = (text or "").lower()
    ont = re.search(r"nanopore|\bont\b|promethion|minion", t)
    pb = re.search(r"pacbio|smrt|hifi|\bccs\b|single.molecule real.time", t)
    return "PacBio and Nanopore" if ont and pb else "Oxford Nanopore" if ont else "PacBio" if pb else None


def ena_cat(platform, strategy, source):
    p, s, so = (platform or "").upper(), (strategy or "").upper(), (source or "").upper()
    if s in ("RAD-SEQ", "GBS"):
        return "genotyping"
    genomic = s in ("WGS", "WGA", "WCS", "WXS", "HI-C", "SYNTHETIC-LONG-READ", "CLONE", "POOLCLONE",
                    "FINISHING", "TARGETED-CAPTURE") or (s == "OTHER" and so == "GENOMIC")
    if genomic and p in ("PACBIO_SMRT", "OXFORD_NANOPORE"):
        return "long_read"
    return "short_read" if genomic else "other"


# ---------------------------------------------------------------- node keys
g = json.loads((EXP / "graph.json").read_text(encoding="utf-8"))
cand = collections.defaultdict(list)  # key -> [(rank, node, how)]
for n in g["nodes"]:
    if n["kind"] == "cross":
        continue
    nid = n["id"]
    ks = [(1, n.get("name"), "name")]
    if n.get("accid"):
        ks.append((2, n["accid"], "PI number"))
    if n["kind"] == "accession" and re.match(r"^(PI|FC)\d", nid):
        ks.append((2, nid, "PI number"))
    for s in n.get("other_names") or []:
        ks.append((3, s, "synonym"))
    seen = set()
    for r, txt, how in ks:
        k = key(txt)
        if len(k) >= 3 and k not in seen:
            seen.add(k)
            cand[k].append((r, nid, how))
names = {n["id"]: n.get("name") for n in g["nodes"]}
for k, nm in ALIASES.items():
    ids = [nid for nid, x in names.items() if x == nm and not nid.startswith("n:")]
    if len(ids) == 1:
        cand[k].append((1, ids[0], "name"))
KEYS = {}
for k, lst in cand.items():
    best = min(r for r, _, _ in lst)
    ids = sorted({nid for r, nid, _ in lst if r == best})
    if len(ids) > 1:  # a bare name node loses to accessions carrying the name
        acc = [i for i in ids if not i.startswith("n:")]
        ids = acc or ids
    # Names held by a few accessions (seed lots, reselections) are kept and
    # attached to each, flagged as ambiguous; more than four are dropped.
    if len(ids) <= 4:
        KEYS[k] = (ids, next(h for r, i, h in lst if i == ids[0] and r == best))
print("node keys:", len(KEYS))

# ---------------------------------------------------------------- records
out = collections.defaultdict(dict)  # node -> {(cat,src,acc,detail): rec}
stats = collections.Counter()


def match(labels, rec):
    """labels: list of (field, text). Best-ranked field wins."""
    hits = []
    for field, txt in labels:
        k = key(txt)
        if not (usable(k) and k in KEYS):
            continue
        if field in WEAK_FIELDS and not re.search(r"\d", k):
            continue
        ids0, how0 = KEYS[k]
        nid0 = ids0[0]
        if len(ids0) > 1 and field not in STRONG_FIELDS:
            continue
        # Bare-name nodes and synonyms only match a cultivar/variety/PI field.
        if (nid0.startswith("n:") or how0 == "synonym") and field not in STRONG_FIELDS:
            continue
        if how0 == "synonym" and len(k) < 4:
            continue
        if True:
            hits.append((FIELD_RANK.get(field, 10), field, txt, k))
    if not hits:
        return
    r = min(h[0] for h in hits)
    _, field, txt, k = next(h for h in hits if h[0] == r)
    ids, how = KEYS[k]
    shown = labels[0][1]
    m = f"{how}: {txt}" + ("" if key(shown) == k else f" (listed as {shown})")
    if len(ids) > 1:
        m = f"ambiguous: {m}; this name is shared by {len(ids)} entries, record may belong to another"
    sig = (rec[0], rec[1], rec[4], rec[3])
    for nid in ids:
        if sig not in out[nid]:
            out[nid][sig] = rec + [m]
            stats[rec[0]] += 1


for r in rows(D / "soybase_genomes.tsv"):
    label = r["genotype"] or r["dataset"].split(".")[0]
    url = f"{SB}/genomes/{r['dataset']}/"
    cit = f"https://doi.org/{r['publication_doi']}" if r.get("publication_doi") else ""
    lab = [("name", label), ("name", r["dataset"].split(".")[0])]
    match(lab, ["assembly", "SoyBase Data Store", r["dataset"], r["synopsis"] or r["dataset"], r["dataset"], url, cit])
    t = tech(r["description"])
    if t:
        match(lab, ["long_read", "SoyBase Data Store", r["dataset"], f"{t} reads used for assembly {r['dataset']}",
                    r["dataset"], cit or url, cit])

for r in rows(D / "soybase_panels.tsv.gz"):
    if r["dataset"] in SKIP_PANELS:
        continue
    lab = [(f, x) for f, x in (("name", r["name"]), ("pi", r["pi_number"])) if x]
    if not lab:
        continue
    det = r["method"] + (f", {r['detail']}" if r["detail"] else "")
    match(lab, [r["category"], "SoyBase Data Store", r["dataset"], det, r["sample_id"],
                f"{SB}/diversity/{r['dataset']}/", PANELS.get(r["dataset"], "")])


def ena_labels(r, text_extra=""):
    lab = [(f, r[f]) for f in ENA_FIELDS if r.get(f)]
    txt = " ".join([r.get(f) or "" for f in ENA_FIELDS] + [r.get("description") or "", text_extra])
    if not PROGENY.search(txt):
        m = PIRX.search(txt)
        if m:
            lab.append(("pi", m.group(0)))
    return lab


for r in rows(D / "ena_runs_by_sample.tsv.gz"):
    cat = ena_cat(r["instrument_platform"], r["library_strategy"], r["library_source"])
    n = int(r["n_runs"] or 0)
    plat = (r["instrument_model"] or r["instrument_platform"] or "").replace("_", " ")
    det = f"{plat}, {r['library_strategy']}, {n} run{'s' if n != 1 else ''}"
    if gb(r["bases"]):
        det += f", {gb(r['bases'])}"
    if r["study_title"]:
        det += f" ({r['study_title']})"
    acc = r["sample_accession"] or r["secondary_sample_accession"]
    match(ena_labels(r), [cat, "INSDC (NCBI SRA / ENA)", r["study_accession"], det, acc,
                          f"https://www.ncbi.nlm.nih.gov/sra/?term={acc}", ""])

for r in rows(D / "ena_assemblies.tsv.gz"):
    det = f"{r['assembly_name'] or r['accession']} ({r['assembly_level']}) {r['assembly_title']}".strip()
    lab = ena_labels(r)
    nm = re.sub(r"[ _]v?\d+(\.\d+)*$", "", r["assembly_name"] or "")
    if nm and not r.get("cultivar"):
        lab.append(("name", nm))
    match(lab, ["assembly", "INSDC (NCBI Assembly / ENA)", r["study_accession"] or r["accession"], det,
                          r["accession"], f"https://www.ncbi.nlm.nih.gov/datasets/genome/{r['accession']}/", ""])

rec = {nid: sorted(v.values(), key=lambda x: (CATS.index(x[0]), x[1], x[2])) for nid, v in out.items()}
lines = collections.Counter()
for nid, v in rec.items():
    for c in {x[0] for x in v}:
        lines[c] += 1
src = (D / "ENA_SOURCE.txt").read_text().strip().splitlines() + (D / "SOYBASE_SOURCE.txt").read_text().strip().splitlines()
meta = {"cats": CATS, "records": dict(stats), "lines": dict(lines), "n_lines": len(rec), "sources": src}
(EXP / "seq.json").write_text(json.dumps({"meta": meta, "rec": rec}, separators=(",", ":")), encoding="utf-8")
print(json.dumps(meta, indent=1))
# Lines with most records, to eyeball false positives
top = sorted(rec.items(), key=lambda kv: -len(kv[1]))[:25]
for nid, v in top:
    print(nid, names.get(nid), len(v), collections.Counter(x[0] for x in v).most_common(), v[0][-1])
