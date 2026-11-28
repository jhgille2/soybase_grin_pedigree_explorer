"""Data for the pedigree explorer prototype (public SoySNP50K + GRIN only).

Builds, under explorer/:
  graph.json   nodes (accessions, ungenotyped named lines, unnamed intermediate crosses) with written-pedigree
               parent edges, name-match confidence, trio-test results, kinship screen per edge, line stability
  paint.json   parent-of-origin painting (segments) for every fully covered trio, plus non-parental blocks
  snps.json    SNP map; thin.json indices of a thinned SNP set for relationship matrices
  geno/gNN.bin 2-bit packed genotypes of all genotyped nodes (0,1,2 = alt dosage, 3 = missing)
"""
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
W, RES = ROOT / "work", ROOT / "results"
OUT = ROOT / "explorer"
(OUT / "geno").mkdir(parents=True, exist_ok=True)

# reuse the name index and resolver from 04 (everything before its main loop)
src = (Path(__file__).parent / "04_build_trios.py").read_text(encoding="utf8").split("rows, trios = [], []")[0]
ns = {"__file__": str(Path(__file__).parent / "04_build_trios.py"), "__name__": "build_trios_lib"}
exec(compile(src, "04_build_trios.py", "exec"), ns)
import sys
sys.path.insert(0, str(Path(__file__).parent))
from pedigree import Cross, Name, cover, norm, parse, split_definitions, strip_prefix  # noqa: E402
from grin_prose import normalize  # noqa: E402


samples, sidx, index, rec_of, conv, D = ns["samples"], ns["sidx"], ns["index"], ns["rec_of"], ns["conv"], ns["D"]
resolve = ns["resolve"]
TIER = {0: "accession number", 1: "sub-line of accession", 2: "cultivar name", 3: "other GRIN name", 4: "SoySNP50K common name"}


def tier_of(name, hits):
    k = norm(name)
    t = index.get(k, {})
    for p in range(5):
        if t.get(p) and set(t[p]) == set(hits):
            return TIER[p]
    return "alias / gene-tag stripped"


G = np.load(W / "G50k.npy", mmap_mode="r")
snp = pd.read_csv(W / "G50k_snps.tsv", sep="\t")
res = pd.read_csv(W / "pedigree_resolution.tsv", sep="\t").set_index("sample")
TR = pd.read_csv(RES / "trio_results.tsv", sep="\t").set_index("progeny")
dup = pd.read_csv(W / "duplicate_pairs.tsv", sep="\t")

nodes, parents = {}, {}


def sample_node(s):
    if s in nodes:
        return s
    r = rec_of.get(s) or {}
    nodes[s] = dict(id=s, kind="accession", genotyped=True, name=(r.get("cultivar") or conv.get(s) or ""),
                    accid=r.get("accid") or s, status=r.get("status", ""), origin=r.get("origin", ""),
                    received=r.get("received", ""), developed=r.get("developed", ""), taxon=r.get("taxon", ""),
                    reproductive=r.get("reproductive", ""), ipr=r.get("ipr", ""), pedigree=r.get("pedigree", "") or "",
                    other_names=[n["name"] for n in r.get("names", []) if n.get("name")][:6])
    parents[s] = None  # filled lazily
    return s


def bc_weights(parts):
    bcs = [p.bc if isinstance(p, Name) else 1 for p in parts]
    if max(bcs) > 1 and len(parts) >= 2:
        i = int(np.argmax(bcs))
        wr = 1 - 0.5 ** bcs[i]
        rest = (1 - wr) / (len(parts) - 1)
        return [wr if j == i else rest for j in range(len(parts))]
    return [1 / len(parts)] * len(parts)


# written "parents" that are places, collectors or notes rather than lines
JUNK = re.compile(r"^(?:.{0,2}|\d+|selection|recurrent selection|(?:four|three|two)[- ]way cross|natural cross|unknown.*|no common name found|.*\b(?:university|province|prefecture|county|china|japan|korea|manchuria|russia|tokyo|illinois|iowa|virginia|maryland|dakota|farm|station|garden|institute|market)\b.*)$", re.I)


def term_node(t, defs, depth=0):
    """Return node id for a pedigree term (creating it and its parents)."""
    if t is None or depth > 25:
        return None
    if isinstance(t, Name):
        hits = resolve(t.name)
        via = t.name
        for a in t.aliases:
            if not hits:
                hits, via = resolve(a), a
        if hits:
            hits = sorted(hits, key=lambda h: (("-" in h), h))
            s = sample_node(hits[0])
            nodes[s].setdefault("match", dict(written=t.name, tier=tier_of(via, hits), alternatives=hits[1:6]))
            return s
        if JUNK.match(t.name.strip(" '\"")):
            return None
        k = norm(t.name)
        key = "n:" + k
        if key not in nodes:
            nodes[key] = dict(id=key, kind="named", genotyped=False, name=t.name.strip().strip("'\""), pedigree="")
            parents[key] = []
        if not parents[key]:  # fill an intermediate line's parents from whichever pedigree defines it
            sub, text = t.expansion, ""
            if sub is None and k in defs:
                text = defs[k]
                sub = parse(text)
            if sub is not None:
                parents[key] = [p for p in cross_parents(sub, defs, depth + 1) if p["p"] != key]
                if text:
                    nodes[key]["pedigree"] = text
            elif k in defs.get("__sibs__", {}):  # sister line: same parents as its sib
                sib = defs["__sibs__"][k]
                hits = resolve(sib)
                if hits:
                    s2 = sample_node(sorted(hits, key=lambda h: (("-" in h), h))[0])
                    expand_sample(s2)
                    parents[key] = [dict(p) for p in parents[s2] or []]
                    nodes[key]["pedigree"] = f"sister line of {sib}"
        return key
    # unnamed intermediate cross
    kids = cross_parents(t, defs, depth + 1)
    key = "x:" + "|".join(sorted(f"{k['p']}:{k['w']:.3f}" for k in kids))
    if key not in nodes:
        nm = " x ".join(nodes[k["p"]]["name"] or k["p"] for k in kids)
        nodes[key] = dict(id=key, kind="cross", genotyped=False, name=f"({nm})" if len(nm) < 60 else "(unnamed cross)", pedigree="")
        parents[key] = kids
    return key


def cross_parents(t, defs, depth=0):
    if isinstance(t, Name):
        p = term_node(t, defs, depth)
        return [dict(p=p, w=1.0)] if p else []
    parts = [p for p in t.parts if p is not None]
    out = []
    if not parts:
        return out
    for p, w in zip(parts, bc_weights(parts)):
        pid = term_node(p, defs, depth + 1)
        if pid:
            bc = p.bc if isinstance(p, Name) else 1
            out.append(dict(p=pid, w=round(w, 4), bc=bc))
    return out


def expand_sample(s):
    if parents.get(s) is not None:
        return
    parents[s] = []
    ped = nodes[s]["pedigree"]
    if not ped:
        return
    n = nodes[s]
    main, defs, sibs = normalize(ped, [n.get("name"), n.get("accid"), s, *(n.get("other_names") or [])])
    defs["__sibs__"] = sibs
    tree = parse(main) if main else None
    if tree is None:
        nodes[s]["ped_parse"] = "unparsed"
        return
    ps = cross_parents(tree, defs) if isinstance(tree, Cross) else cross_parents(tree, defs)
    ps = [p for p in ps if p["p"] != s]
    if len(ps) == 1:
        ps[0]["w"] = 1.0
        nodes[s]["selection"] = True
    parents[s] = ps


# seeds: every genotyped accession with a written pedigree
for s in samples:
    r = rec_of.get(s) or {}
    if (r.get("pedigree") or "").strip():
        sample_node(s)
changed = True
while changed:
    changed = False
    for s in [k for k, v in list(parents.items()) if v is None]:
        expand_sample(s)
        changed = True
print("nodes", len(nodes), pd.Series([n["kind"] for n in nodes.values()]).value_counts().to_dict())

# keep only nodes that take part in an edge
used = set()
for c, ps in parents.items():
    if ps:
        used.add(c)
        used.update(p["p"] for p in ps)
nodes = {k: v for k, v in nodes.items() if k in used}
gl = [k for k, v in nodes.items() if v["genotyped"]]
print("kept", len(nodes), "genotyped", len(gl))

# ---------------------------------------------------------------- line stability
gidx = np.array([sidx[s] for s in gl])
Gs = np.asarray(G[gidx])
het = (Gs == 1).mean(1) / np.maximum((Gs >= 0).mean(1), 1e-9)
miss = (Gs < 0).mean(1)
sub = defaultdict(list)
for _, r in dup.iterrows():
    for a, b in ((r.a, r.b), (r.b, r.a)):
        sub[a].append((b, float(r.d), r.cls))
for k, s in enumerate(gl):
    sl = sorted(sub.get(s, []), key=lambda x: -x[1])
    maxd = max([x[1] for x in sl], default=0.0)
    h = float(het[k])
    level = "stable" if h < 0.02 and maxd < 0.02 else ("variable" if h < 0.05 and maxd < 0.10 else "unstable")
    nodes[s]["stab"] = dict(het=round(h * 100, 2), miss=round(float(miss[k]) * 100, 2), level=level,
                            same=[dict(id=b, d=round(d * 100, 1), cls=c) for b, d, c in sl[:6]], maxd=round(maxd * 100, 1))

# ---------------------------------------------------------------- trio tests
for s in gl:
    if s in TR.index:
        r = TR.loc[s]
        nodes[s]["trio"] = dict(outcome=r.outcome, kind=r.kind, npa=round(float(r.npa_rate) * 100, 3),
                                foreign=round(float(r.foreign_frac) * 100, 2), blocks=int(r.seg_n),
                                p1=None if pd.isna(r.p1_frac) else round(float(r.p1_frac), 3),
                                ancestors=str(r.ancestors).split(","), ancestor_names=str(r.ancestor_names))
    rr = res.loc[s] if s in res.index else None
    if rr is not None:
        nodes[s]["resolution"] = rr.resolution

# ---------------------------------------------------------------- kinship screen on genotyped edges
edges = []
for c, ps in parents.items():
    if c not in nodes:
        continue
    for p in ps or []:
        e = dict(c=c, p=p["p"], w=p["w"], bc=p.get("bc", 1))
        if nodes[c]["genotyped"] and nodes[p["p"]]["genotyped"]:
            row = np.asarray(D[sidx[c]])
            d = float(row[sidx[p["p"]]])
            pct = float((row < d).mean() * 100)
            e.update(d=round(d * 100, 2), rank_pct=round(pct, 2))
        edges.append(e)
print("edges", len(edges), "screened", sum("d" in e for e in edges))

# ---------------------------------------------------------------- painting for covered trios
chrom = snp.chrom.values
pos = snp.pos.values
segs = pd.read_csv(W / "npa_segments.tsv", sep="\t")


def viterbi_paint(g, A, ch):
    """A: k x m ancestor genotypes (0/2/-1/1); g progeny. Returns per-site state over informative sites."""
    k = A.shape[0]
    ok = (g == 0) | (g == 2)
    hom = (A == 0) | (A == 2)
    amax = np.where(hom, A, -9).max(0)
    amin = np.where(hom, A, 9).min(0)
    inf = ok & (hom.sum(0) >= 2) & (amax != amin)
    idx = np.flatnonzero(inf)
    E = np.where(~hom[:, idx], np.log(0.5), np.where(A[:, idx] == g[idx], np.log(0.98), np.log(0.02)))
    out = np.empty(len(idx), dtype=np.int16)
    sw = np.log(2e-3)
    stay = np.log(1 - 2e-3)
    for c in np.unique(ch[idx]):
        js = np.flatnonzero(ch[idx] == c)
        n = len(js)
        V = E[:, js[0]].copy()
        back = np.zeros((n, k), dtype=np.int16)
        for t in range(1, n):
            best = int(np.argmax(V))
            alt = V[best] + sw
            keep = V + stay
            take = alt > keep
            back[t] = np.where(take, best, np.arange(k))
            V = np.where(take, alt, keep) + E[:, js[t]]
        st = int(np.argmax(V))
        for t in range(n - 1, -1, -1):
            out[js[t]] = st
            st = back[t][st]
    return idx, out


paint = {}
trios = [json.loads(l) for l in open(W / "trios.jsonl", encoding="utf8")]
for n_t, t in enumerate(trios):
    s = t["progeny"]
    if s not in nodes:
        continue
    anc = [g[0] for g in t["groups"]]
    A = np.asarray(G[[sidx[a] for a in anc]]).astype(np.int8)
    g = np.asarray(G[sidx[s]]).astype(np.int8)
    if len(anc) == 1:
        idx = np.flatnonzero((g == 0) | (g == 2))
        st = np.zeros(len(idx), dtype=np.int16)
    else:
        idx, st = viterbi_paint(g, A, chrom)
    sg = []
    if len(idx):
        brk = np.flatnonzero((np.diff(st) != 0) | (chrom[idx][1:] != chrom[idx][:-1])) + 1
        starts = np.r_[0, brk]
        ends = np.r_[brk, len(idx)]
        for a, b in zip(starts, ends):
            sg.append([chrom[idx[a]], int(pos[idx[a]]), int(pos[idx[b - 1]]), int(st[a]), int(b - a)])
    npa = segs[segs.progeny == s]
    paint[s] = dict(anc=anc, seg=sg, npa=[[r.chrom, int(r.start), int(r["end"]), r.donor1_name if isinstance(r.donor1_name, str) else ""]
                                          for _, r in npa.iterrows()])
    if n_t % 100 == 0:
        print("painted", n_t, flush=True)

# ---------------------------------------------------------------- genotype packing
order = sorted(gl)
CH = 150
gfile = {}
for ci in range(0, len(order), CH):
    block = order[ci:ci + CH]
    X = np.asarray(G[[sidx[s] for s in block]]).astype(np.int16)
    X[X < 0] = 3
    m = X.shape[1]
    pad = (-m) % 4
    X = np.pad(X, ((0, 0), (0, pad)), constant_values=3).reshape(len(block), -1, 4)
    packed = (X[:, :, 0] | (X[:, :, 1] << 2) | (X[:, :, 2] << 4) | (X[:, :, 3] << 6)).astype(np.uint8)
    name = f"g{ci // CH:02d}.txt"   # base64 text: the artifact host serves no raw binary
    (OUT / "geno" / name).write_text(__import__("base64").b64encode(packed.tobytes()).decode())
    for r, s in enumerate(block):
        gfile[s] = [name, r]
bytes_per = (len(snp) + 3) // 4
for s in gl:
    nodes[s]["geno"] = gfile[s]

# thinned SNP set for relationship matrices (every 4th SNP with MAF >= 0.05 in this set)
p = np.clip(Gs, 0, 2).sum(0) / np.maximum(2 * (Gs >= 0).sum(0), 1)
maf = np.minimum(p, 1 - p)
thin = [int(j) for j in np.flatnonzero(maf >= 0.05)[::4]]

# ---------------------------------------------------------------- write
chrom_len = snp.groupby("chrom").pos.max()
chrom_len = {c: int(v) for c, v in chrom_len.items() if re.match(r"^Gm\d\d$", c)}
meta = dict(n_snps=int(len(snp)), bytes_per_line=bytes_per, chrom_len=chrom_len,
            source="SoySNP50K (Song et al. 2015, Wm82.a2 coordinates) and GRIN-Global passport data")
for n in nodes.values():
    n["parents"] = [e for e in edges if e["c"] == n["id"]]
(OUT / "graph.json").write_text(json.dumps(dict(meta=meta, nodes=list(nodes.values())), separators=(",", ":")), encoding="utf8")
(OUT / "paint.json").write_text(json.dumps(paint, separators=(",", ":")), encoding="utf8")
(OUT / "snps.json").write_text(json.dumps(dict(chrom=snp.chrom.tolist(), pos=snp.pos.tolist(), id=snp.id.tolist(),
                                                 ref=snp.ref.tolist(), alt=snp.alt.tolist(), thin=thin,
                                                 thin_p=[round(float(p[j]), 4) for j in thin]),
                                            separators=(",", ":")), encoding="utf8")
print("done; graph nodes", len(nodes), "paintings", len(paint), "thin snps", len(thin))
