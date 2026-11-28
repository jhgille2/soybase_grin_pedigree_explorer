"""Fetch GRIN-Global observation (phenotype) data for the genotyped accessions in the pedigree explorer.

The accession detail page carries an Observations tab: category, descriptor, value, study. Rows are appended to
work/grin_observations.jsonl (one record per accession), so the script can be resumed.
"""
import html
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "work" / "grin_observations.jsonl"
URL = "https://npgsweb.ars-grin.gov/gringlobal/accessiondetail?"
UA = "Mozilla/5.0 (soybean pedigree research script)"

g = json.loads((ROOT / "explorer" / "graph.json").read_text(encoding="utf8"))
todo = [(n["id"], n.get("accid")) for n in g["nodes"] if n["genotyped"] and re.match(r"^(PI|FC) ", n.get("accid") or "")]
done = set()
if OUT.exists():
    for line in OUT.open(encoding="utf8"):
        done.add(json.loads(line)["sample"])
todo = [t for t in todo if t[0] not in done]
print("to fetch", len(todo), flush=True)


def cells(row):
    return [re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", c))).strip() for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.S)]


def parse(t):
    i = t.find('id="MainContent_ctrlObservation_pnlObservations"')
    if i < 0:
        return []
    j = t.find('role="tabpanel"', i + 100)
    seg = t[i: j if j > 0 else len(t)]
    out = []
    for r in re.findall(r"<tr[^>]*>(.*?)</tr>", seg, re.S):
        c = cells(r)
        if len(c) >= 6 and c[0] != "Category":
            desc = re.sub(r'^.*">', "", c[1])          # tooltip remnants such as '50 percent.">Late shattering score'
            out.append([c[0], desc, c[3], c[5]])
    return out


def fetch(item):
    sample, accid = item
    url = URL + urllib.parse.urlencode({"accid": accid})
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept-Encoding": "identity"})
            t = urllib.request.urlopen(req, timeout=60).read().decode("utf8", "replace")
            time.sleep(0.5)
            return dict(sample=sample, accid=accid, obs=parse(t))
        except Exception as e:  # noqa: BLE001
            err = str(e)
            time.sleep(3 * (attempt + 1))
    return dict(sample=sample, accid=accid, obs=None, error=err)


with OUT.open("a", encoding="utf8") as fh, ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
    for k, rec in enumerate(ex.map(fetch, todo)):
        fh.write(json.dumps(rec) + "\n")
        if k % 100 == 0:
            fh.flush()
            print(k, rec["sample"], len(rec["obs"] or []), flush=True)
print("done", flush=True)
