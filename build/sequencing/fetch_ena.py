#!/usr/bin/env python3
"""Download soybean sequencing records from the ENA Portal API.

ENA mirrors every INSDC record (NCBI SRA/BioSample/Assembly, ENA, DDBJ),
so one source covers all public raw reads and genome assemblies.

Writes, into the directory given as the first argument (default: the
directory holding this script):

  ena_runs_by_sample.tsv.gz  one row per sample x study x platform x
                             library strategy, with the number of runs and
                             bases, plus the sample's name fields
  ena_assemblies.tsv.gz      one row per genome assembly
  ENA_SOURCE.txt             query and download date

Run from the repository root:
  python3 data-raw/sequencing/fetch_ena.py

Uses only the Python standard library so it runs anywhere, including the
GitHub Actions workflow in .github/workflows/fetch-sequencing.yml.
"""

import csv
import datetime
import gzip
import io
import json
import os
import sys
import time
import urllib.parse
import urllib.error
import urllib.request

API = "https://www.ebi.ac.uk/ena/portal/api"
# Glycine max and Glycine soja (and anything below them in the taxonomy).
QUERY = "tax_tree(3847) OR tax_tree(3848)"

# Fields that can hold the name of the line that was sequenced.
NAME_FIELDS = ["cultivar", "strain", "isolate", "ecotype", "variety",
               "sub_strain", "cultivar_name", "sample_alias", "sample_title"]

RUN_FIELDS = ["run_accession", "sample_accession", "secondary_sample_accession",
              "study_accession", "secondary_study_accession", "study_title",
              "instrument_platform", "instrument_model", "library_strategy",
              "library_source", "library_layout", "base_count", "first_public",
              "tax_id", "scientific_name"] + NAME_FIELDS

SAMPLE_FIELDS = ["sample_accession", "secondary_sample_accession",
                 "description", "tax_id"] + NAME_FIELDS

ASSEMBLY_FIELDS = ["accession", "assembly_name", "assembly_title",
                   "assembly_level", "assembly_type", "genome_representation",
                   "sample_accession", "study_accession", "base_count",
                   "first_public", "tax_id", "scientific_name"] + NAME_FIELDS


def http(path, params, tries=5):
    url = f"{API}/{path}?{urllib.parse.urlencode(params)}"
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "soybean-pedigree-app"})
            with urllib.request.urlopen(req, timeout=900) as r:
                return r.read().decode("utf-8")
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", "replace")[:300]
            msg = f"HTTP {e.code} from {path} ({params.get('result')}): {body}"
            if e.code < 500 or i == tries - 1:
                raise SystemExit(msg)
            print(f"  retry: {msg}", file=sys.stderr)
        except Exception as e:  # network hiccups: back off and retry
            if i == tries - 1:
                raise SystemExit(f"{path} ({params.get('result')}) failed: {e}")
            print(f"  retry {path}: {e}", file=sys.stderr)
        time.sleep(10 * (i + 1))


def available(result, wanted):
    got = json.loads(http("returnFields", {"result": result, "format": "json"}))
    have = {f["columnId"] for f in got}
    return [f for f in wanted if f in have]


def search(result, fields, tries=4):
    """All records of one type. ENA streams large results and a dropped
    connection can return a short table, so check against /count."""
    fields = available(result, fields)
    expected = int(http("count", {"result": result, "query": QUERY}).strip().splitlines()[-1])
    for i in range(tries):
        txt = http("search", {"result": result, "query": QUERY,
                              "fields": ",".join(fields), "format": "tsv",
                              "limit": "0"})
        rows = list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
        print(f"{result}: {len(rows)} of {expected} rows", file=sys.stderr)
        if len(rows) >= expected:
            return rows, fields
        time.sleep(30)
    raise SystemExit(f"{result}: only got {len(rows)} of {expected} rows after {tries} tries")


def write_tsv(path, rows, fields):
    with gzip.open(path, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (r.get(k) or "").replace("\t", " ").replace("\n", " ")
                        for k in fields})


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    os.makedirs(out, exist_ok=True)

    samples, _ = search("sample", SAMPLE_FIELDS)
    by_sample = {s["sample_accession"]: s for s in samples}

    runs, run_fields = search("read_run", RUN_FIELDS)

    # Collapse runs to one row per sample x study x platform x strategy.
    key_fields = ["sample_accession", "study_accession", "instrument_platform",
                  "instrument_model", "library_strategy", "library_source"]
    agg = {}
    for r in runs:
        k = tuple(r.get(f, "") for f in key_fields)
        a = agg.get(k)
        if a is None:
            a = {f: r.get(f, "") for f in run_fields if f not in ("run_accession", "base_count", "first_public")}
            s = by_sample.get(r.get("sample_accession", ""), {})
            for f in NAME_FIELDS + ["description"]:
                if not a.get(f) and s.get(f):
                    a[f] = s[f]
            a.update(n_runs=0, bases=0, first_public=r.get("first_public", ""),
                     example_run=r.get("run_accession", ""))
            agg[k] = a
        a["n_runs"] += 1
        try:
            a["bases"] += int(r.get("base_count") or 0)
        except ValueError:
            pass
        fp = r.get("first_public", "")
        if fp and (not a["first_public"] or fp < a["first_public"]):
            a["first_public"] = fp
    run_out = (key_fields + ["secondary_sample_accession", "secondary_study_accession",
                             "study_title", "library_layout", "tax_id", "scientific_name"]
               + NAME_FIELDS + ["description", "n_runs", "bases", "first_public", "example_run"])
    rows = sorted(agg.values(), key=lambda a: (a.get("sample_accession", ""), a.get("study_accession", "")))
    for a in rows:
        a["n_runs"] = str(a["n_runs"])
        a["bases"] = str(a["bases"])
    write_tsv(os.path.join(out, "ena_runs_by_sample.tsv.gz"), rows, run_out)

    assemblies, asm_fields = search("assembly", ASSEMBLY_FIELDS)
    for a in assemblies:
        s = by_sample.get(a.get("sample_accession", ""), {})
        for f in NAME_FIELDS + ["description"]:
            if not a.get(f) and s.get(f):
                a[f] = s[f]
    write_tsv(os.path.join(out, "ena_assemblies.tsv.gz"), assemblies,
              ASSEMBLY_FIELDS + ["description"])

    with open(os.path.join(out, "ENA_SOURCE.txt"), "w") as f:
        f.write(f"ENA Portal API ({API}), query: {QUERY}\n")
        f.write(f"Downloaded: {datetime.datetime.now(datetime.timezone.utc):%Y-%m-%d %H:%M} UTC\n")
        f.write(f"Samples: {len(samples)}; runs: {len(runs)} "
                f"({len(rows)} sample x study x platform groups); "
                f"assemblies: {len(assemblies)}\n")


if __name__ == "__main__":
    main()
