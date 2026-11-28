"""Registration articles, PVP certificates and experimental names from GRIN-Global IPR text, with DOIs from Crossref.

GRIN's intellectual-property panel reads like
  "Crop Science Registration . CV-485, SOYBEAN. Issued: 01 Nov 2006. Burton, J. W., T. E. Carter, Jr., ... 2006.
   NC-Raleigh Soybean. Crop Sci. (Madison) 46(6):2710. ... U.S. Plant Variety Protection PVP 8800138 ...
   Experimental name/synonym: V78-184 ..."
The citation is parsed, then matched to a DOI with the Crossref REST API (query.bibliographic). A DOI is kept only
when Crossref's record agrees on journal (Crop Science or Journal of Plant Registrations), volume and first page.
Output: work/registrations.json  {sample: {...}}
"""
import html
import json
import re
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "work" / "registrations.json"
CACHE = ROOT / "work" / "crossref_cache.json"
UA = "pedigree-explorer-registration-lookup/1.0"   # generic client name; no personal details sent

recs = [json.loads(l) for l in open(ROOT / "data_raw/grin/grin_accessions.jsonl", encoding="utf8")]


def text_of(ipr):
    t = html.unescape(re.sub(r"<[^>]+>", " ", ipr))
    t = re.sub(r"^.*?Intellectual Property Rights", "", t, flags=re.S)
    t = re.split(r"\s+Material Transfer Agreement|\s+Close\s+\$\(", t)[0]
    return re.sub(r"\s+", " ", t).strip()


CIT = re.compile(
    r"(?P<authors>[A-Z][^.]*?(?:\.[^.]*?)*?)\s(?P<year>(?:18|19|20)\d\d)\.\s(?P<title>.+?)\.\s"
    r"(?P<journal>Crop Sci\.?(?: \(Madison\))?|J\. ?Pl(?:ant)?\.? Regis?t(?:r|rations)?\.?|Agron\.? J\.?)\s*"
    r"(?P<vol>\d+)(?:\((?P<iss>[^)]+)\))?:(?P<page>[A-Za-z]?\d+)(?:[-–](?P<page2>\d+))?")


def parse(t):
    out = {}
    m = re.search(r"\b(CV|GP|PL|MP|GS|PI)-\s?(\d+)\b", t)
    if m:
        out["reg_number"] = f"{m.group(1)}-{m.group(2)}"
    m = re.search(r"Issued:\s*([0-9]{1,2} \w{3} \d{4})", t)
    if m:
        out["issued"] = m.group(1)
    body = t.split("Issued:", 1)[-1]
    body = re.sub(r"^\s*\d{1,2} \w{3} \d{4}\.\s*", "", body)
    m = CIT.search(body)
    if m:
        a = re.sub(r"^\s*\d{1,2} \w{3} \d{4}\.\s*", "", m.group("authors")).strip(" .")
        out["citation"] = dict(authors=a, year=int(m.group("year")), title=m.group("title").strip(),
                               journal="Crop Science" if m.group("journal").startswith("Crop") else "Agronomy Journal" if m.group("journal").startswith("Agron") else "Journal of Plant Registrations",
                               volume=m.group("vol"), issue=m.group("iss") or "", page=m.group("page"))
    for pvp in re.findall(r"\bPVP\s*(\d{7,})", t):
        out.setdefault("pvp", []).append(pvp)
    m = re.search(r"Experimental name/synonym:\s*([^\s].*?)\s+(?:Crop:|Applicant:|Taxonomy:|$)", t)
    if m and m.group(1).upper() not in ("NA", "N/A"):
        out["experimental_name"] = m.group(1).strip()
    m = re.search(r"U\.S\. Patent\s*(?:No\.?)?\s*([\d,]{6,})", t)
    if m:
        out["patent"] = m.group(1)
    return out


ISSN = {"Crop Science": {"0011-183X", "1435-0653"}, "Journal of Plant Registrations": {"1936-5209", "1940-3496"}, "Agronomy Journal": {"0002-1962", "1435-0645"}}
cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}


def crossref(c):
    key = f"{c['journal']}|{c['volume']}|{c['page']}|{c['title']}"
    if key in cache:
        return cache[key]
    q = f"{c['title']} {c['authors'].split(',')[0]} {c['year']} {c['journal']}"
    url = "https://api.crossref.org/works?" + urllib.parse.urlencode({"query.bibliographic": q, "rows": 5,
                                                                     "select": "DOI,volume,page,ISSN,title,issued"})
    doi = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            items = json.load(urllib.request.urlopen(req, timeout=30))["message"]["items"]
            for it in items:
                pg = (it.get("page") or "").split("-")[0]
                if set(it.get("ISSN") or []) & ISSN[c["journal"]] and str(it.get("volume")) == c["volume"] and pg.lstrip("0") == c["page"].lstrip("0"):
                    doi = it["DOI"]
                    break
            break
        except Exception:
            time.sleep(2 + 3 * attempt)
    cache[key] = doi
    return doi


rows = {}
for r in recs:
    if r.get("ipr"):
        p = parse(text_of(r["ipr"]))
        if p:
            rows[r["sample"]] = p
cits = [(s, p["citation"]) for s, p in rows.items() if "citation" in p]
print("accessions with IPR info", len(rows), "with a parsed citation", len(cits))


def work(item):
    s, c = item
    d = crossref(c)
    time.sleep(0.15)
    return s, d


with ThreadPoolExecutor(4) as ex:
    for k, (s, d) in enumerate(ex.map(work, cits)):
        if d:
            rows[s]["citation"]["doi"] = d
        if k % 100 == 0:
            print(k, flush=True)
            CACHE.write_text(json.dumps(cache))
CACHE.write_text(json.dumps(cache))
OUT.write_text(json.dumps(rows, indent=0), encoding="utf8")
print("DOIs found", sum(1 for p in rows.values() if p.get("citation", {}).get("doi")), "of", len(cits))
