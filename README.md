# SoySNP50K Pedigree Explorer

An interactive browser for the written pedigrees of publicly genotyped USDA soybean accessions, checked against their SoySNP50K marker data.

**Live site:** https://jhgille2.github.io/soybase_grin_pedigree_explorer/

## What it shows

- **Pedigree graph.** 3,364 lines linked by the pedigrees recorded in GRIN-Global, 2,161 of them genotyped. Search for a line by name or PI number, then walk back through its ancestors, forward through its descendants, or both. By default, a branch that reaches the generation limit at an intermediate cross keeps going until it ends at a named line; untick *Extend crosses to named lines* to stop exactly at the limit.
- **Parent links (edge colour).** How well the markers support each recorded parent: supported, partly supported, contradicted, or not testable.
  - Thick edges come from a full trio test, where every recorded ancestor is genotyped.
  - Thin edges come from a marker screen: the recorded parent should rank among the accessions closest to the line.
- **Line stability (node outline).** Heterozygosity, and how far accessions sharing a name disagree with each other.
- **Line card.** GRIN passport fields, the written pedigree, how the pedigree name was matched to an accession, each recorded parent with its verdict, and the trio-test result. For the 941 fully tested lines it adds a chromosome map coloured by parent of origin, with non-parental blocks marked.
- **Pedigree sources.** Parent links come from GRIN-Global's written pedigrees and from the [SoyBase parentage table](https://www.soybase.org/tools/parentage/).
  - SoyBase holds mostly breeding lines that GRIN mentions only in prose. It adds 515 parent links and confirms 616.
  - Where both sources record parents, the card shows whether they agree. They agree on 318 lines, partly agree on 45 and disagree on 31.
  - Each parent link notes which source records it.
- **Registration and traits.**
  - Passports list the registration number, PVP certificate and experimental name.
  - They also show the registration article, with a DOI link where Crossref has a matching record (556 of 624 citations).
  - Traits are summarised from GRIN-Global evaluation observations for 2,162 accessions: maturity group, growth habit, flower, pubescence, pod, hilum and seed colours, protein, oil, seed weight, height, yield, lodging, fatty acids, and disease and nematode reactions.
- **Exports for one line.** A full PDF report, passport and test results (JSON or CSV), marker genotypes (CSV), the haplotype map (PNG or SVG), haplotype segments (CSV) and a pedigree diagram (PNG). Links in the PDF report open this site at the line and offer the matching file.
- **Lineage haplotypes.** For any genotyped line, a stacked genome view of the line and its genotyped ancestors, 1 to 6 generations back, computed in the browser:
  - Each generation is painted against its own nearest genotyped parents (forward-backward hidden Markov model), and the labels are carried down the pedigree. This follows the chained tracing of PATRIOT (Shook, Lourenco & Singh 2021, *Front. Plant Sci.* 12:676269, [doi:10.3389/fpls.2021.676269](https://doi.org/10.3389/fpls.2021.676269)).
  - Stretches where the parents are identical by state are shown as "source cannot be told apart" instead of being forced to one parent. Material matching no genotyped parent gets its own pattern.
  - Crossovers in each generation are marked: switches between parental runs of at least 15 markers and 1 Mb.
  - Choose which ancestors to use, and highlight any of them, including intermediate lines, to follow their segments through later generations.
  - Zoom into a chromosome and click a position to trace that locus back through the pedigree.
  - **Track a locus** by name or position:
    - named, cloned genes such as E1–E4, J, Dt1, Dt2, Rhg1, Rhg4, FAD2-1A/B and Pdh1;
    - any Wm82.a2 gene ID;
    - any of 4,364 SoyBase QTL;
    - a position or interval, such as `Gm18:1.5-1.8 Mb`.

    For an interval, a table shows which ancestor each line's copy came from. The zoomed view also draws the chromosome's QTL and named genes above the rows, and a QTL can be clicked to track it.
  - Export the view as SVG or PNG.
- **Selection workbench.** Select part of the graph to get:
  - pedigree (A) and marker (G, VanRaden) relationship matrices;
  - a comparison of the two, listing the pairs that disagree most;
  - founder contributions and the effective number of founders;
  - CSV exports of the pedigree table, genotypes, matrices and pairwise comparisons, and a TSV of the selection's sequencing records.
- **Sequencing data.** Each line card lists the public genome assemblies, long reads (PacBio, Nanopore), whole-genome short reads, GBS and other runs (RNA-seq and the like) found for the line, with links to each record. It also counts how many of the line's recorded ancestors have each kind of data, and downloads the records for the line alone or for the line and every ancestor.
- **Comparing lines.** *Add to comparison* (next to the search box, or on a line card) draws several pedigrees together, up to 12 lines. Ancestors found in more than one pedigree are shaded. An option keeps only the paths through shared ancestors. A panel lists, for each pair of lines:
  - the coefficient of parentage over every recorded generation;
  - SNP identity;
  - the nearest shared ancestors.

  A second table gives each shared ancestor's expected contribution to every compared line. The pairs, shared ancestors and the sequencing records for all the compared pedigrees can be downloaded. A comparison has its own link, `#compare=<id>,<id>,...`.

## Methods in brief

- **Trio test.** At markers where all recorded ancestors carry the same allele, a different allele in the line is non-parental. Runs of three or more such markers form blocks.
  - consistent: no blocks
  - minor: blocks cover 5% of the genome or less
  - substantial: 5–25%
  - incompatible: more than 25%, or a biparental line with under 15% of informative markers from one parent
- **Marker screen.** Applies where not every ancestor is genotyped, and only to parents expected to contribute 25% or more.
  - supported: the parent ranks among the closest 1% of all 20,087 accessions to the line
  - partly supported: 1–10%
  - contradicted: beyond 10%

  The cut-offs come from the trio results, where 96–97% of parents in consistent trios rank in the closest 1%.
- **Stability.**
  - stable: under 2% heterozygous calls and under 2% divergence between accessions sharing a name
  - variable: under 5% and 10%
  - unstable: above those
- **Relationship matrices.** A assumes inbred lines and unrelated founders, and weights backcross parents by their recurrent doses. G is VanRaden's matrix on 8,216 thinned SNPs, using allele frequencies from the whole panel.

## Data sources

- SoySNP50K genotypes: Song Q, Hyten DL, Jia G, et al. (2015) Fingerprinting soybean germplasm and its utility in genomic research. *G3* 5:1999–2006. Wm82.a2 coordinates, distributed through [SoyBase](https://www.soybase.org/).
- Passport data, pedigree text, intellectual-property records and evaluation observations: [USDA GRIN-Global](https://npgsweb.ars-grin.gov/gringlobal/).
- Parentage of breeding lines: [SoyBase parentage table](https://www.soybase.org/tools/parentage/) (`glyma.mixed.ped.2023-11-08.tsv.gz` from the SoyBase data store).
- Registration article DOIs: matched through the [Crossref](https://www.crossref.org/) API. A match is accepted only when the journal, volume and first page agree.
- QTL and gene positions: [SoyBase](https://www.soybase.org/). QTL intervals are from the SoyBase consensus map, and QTL metadata from the legacy SoyBase QTL pages. 50K SNPs are linked to Wm82.a2 gene models through the tables in [SoybaseData](https://github.com/jhgille2/SoybaseData).
  - QTL cM intervals are placed on Wm82.a2 in two steps. Consensus-map SNPs are first converted from Glyma1 to Wm82.a2. A monotone cM-to-bp curve per linkage group is then interpolated. Positions are approximate, often off by 1–2 Mb.
  - Gene IDs without a 50K SNP are placed by interpolating their gene number between tagged genes. Checked by leaving out each tagged gene in turn, this gives a median error of 4 kb, with 95% within 35 kb.

- Sequencing records:
  - INSDC (NCBI SRA, BioSample and Assembly), downloaded in full for *Glycine max* and *G. soja* through the [ENA Portal API](https://www.ebi.ac.uk/ena/portal/api) (`build/sequencing/fetch_ena.py`);
  - the genome assemblies and resequencing and GBS panels of the [SoyBase/LIS Data Store](https://data.soybase.org/Glycine/max/).

  Records are matched to lines by name, synonym and PI number (`build/46_sequencing.py`). Names that only a few accessions share are kept and flagged as ambiguous. Records that describe a cross or a progeny population are not attached to its parents. China's GSA/GWH archives are not searched.

Please cite both sources when you use the explorer or its exports.

## Repository layout

| Path | Contents |
| --- | --- |
| `index.html` | the page; Cytoscape.js, dagre and jsPDF load from public CDNs |
| `graph.json` | pedigree nodes and edges, passport fields, trio tests, marker screens, stability |
| `paint.json` | parent-of-origin segments for the fully tested trios |
| `snps.json` | SNP map and the thinned SNP set used for G |
| `loci.json` | SoyBase QTL intervals, 50K-tagged gene models and named genes on Wm82.a2 (built by `build/37_build_loci.py`) |
| `seq.json` | sequencing records matched to each line (built by `build/46_sequencing.py` from the tables in `build/sequencing/`) |
| `geno/` | 2-bit packed genotypes, base64 text, 150 lines per file |
| `build/` | scripts that produced the data files |

The site is static, with no server code. `build/36_build_explorer_data.py` regenerates the data files. It expects the trio-survey working directory: the SoySNP50K matrix converted to NumPy, the pairwise distance matrix, the GRIN scrape and the trio-test results. `04_build_trios.py` and `pedigree.py` supply the pedigree parser and name resolver it uses.

Report links take the form `#<accession>-<file>`, where `<file>` is `markers`, `passport`, `segments`, `ideogram`, `pedigree` or `report`.

## License

The code in this repository is released under the [MIT License](LICENSE). The underlying genotype and passport data come from SoySNP50K and USDA GRIN-Global and remain subject to their providers' terms; please cite them as above.
