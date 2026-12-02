# Genome-Guided Metabolome Mining: A Data-Driven Approach for Targeted Glycopeptide Discovery

**Sam E. Williams, Jens-Peter Rodler, Thomas J Booth, Christopher M. Whitford, Anna Rudenko, Christian Kronborg Cantalapiedra, Pep Charusanti, Evi Stegmann and Tilmann Weber**

We started with candidate glycopeptide biosynthetic gene clusters (BGCs), then used the predicted peptide scaffold to decide what to look for in the MS/MS data. This repository contains the two genome screens and the MassQL query used in the study.

- [Find antiSMASH X-domain annotations](#find-x-domains)
- [Find VanHAX homologues and check gene order](#find-vanhax)
- [Run the Dpg–Dpg MassQL query](#run-the-massql-query)
- [Results](#results)
- [Study data and citation](#study-data-and-citation)

## Setup

The genomics scripts were tested with Python 3.12, Biopython 1.87 and DIAMOND 2.1.16. Install DIAMOND and put it on your PATH for the VanHAX search. The X-domain finder only needs Biopython.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Find X domains

Put your antiSMASH **region** GenBank files in one folder and run:

```bash
python genomics/find_x_domains.py \
  --regions inputs/regions \
  --output results/x_domains.tsv
```

The TSV has one row per exact `/aSDomain="X"` annotation, with the region, protein identifier, strand and region-relative nucleotide coordinates. This is an annotation screen. The paper also reviewed a borderline X-domain candidate manually.

## Find VanHAX

Supply annotated **whole-genome** GenBank files, one file per genome. Include all contigs and replicons together in that genome's file. Both scripts accept `.gb`, `.gbk`, `.gbff` and their gzip equivalents.

Build a protein FASTA with IDs in the form `Family|Accession`, such as `>VanH|AEI58859.1`. Use the references below to reproduce the study search.

| Family | Vancomycin reference | Teicoplanin reference |
| --- | --- | --- |
| VanH | `AEI58859.1` | `CAE53343.1` |
| VanA | `AEI58860.1` | `CAE53344.1` |
| VanX | `AEI58861.1` | `CAE53345.1` |

Include the housekeeping ligase `SCO5560` as `>Ddl|SCO5560` to distinguish VanA candidates from Ddl-like hits. [Vancomycin reference cluster](https://mibig.secondarymetabolites.org/repository/BGC0000455.6/) · [Teicoplanin reference cluster](https://mibig.secondarymetabolites.org/repository/BGC0000440.5/) · [Ddl protein FASTA](https://rest.kegg.jp/get/sco:SCO5560/aaseq)

```bash
python genomics/find_vanhax.py \
  --genomes inputs/genomes \
  --queries inputs/vanhax_references.faa \
  --outdir results/vanhax
```

For BGC co-location, add `--region-map inputs/region_map.csv`. The `genome` field is the full filename in `--genomes`. The `region` path is relative to the CSV. Add a row for each region you want to compare.

```csv
genome,region
strain_01.gbff,regions/strain_01.region001.gbk
```

The finder checks that each region sequence matches its mapped genome at the recorded antiSMASH coordinates. It reports hits inside, crossing the boundary, elsewhere on the same contig, or on a different contig. Distances are intervening base pairs. Without a map, co-location is recorded as `not_assessed`.

DIAMOND runs in sensitive mode at E ≤ 10⁻⁵ with the target cap removed. Calls require at least 40% amino-acid identity and 75% coverage of both proteins. A canonical cassette has consecutive, same-strand CDSs in *vanH–vanA–vanX* transcriptional order and gaps of at most 1 kb. The tables include noncanonical and partial neighbourhoods within 10 kb. These are sequence-based calls.

| Output | Contents |
| --- | --- |
| `vanhax_hits.tsv` | Locus tags, best alignment per family and CDS, hit status and any region relationship |
| `vanhax_neighborhoods.tsv` | Member loci, gene order and region relationship for each called neighbourhood |
| `vanhax_summary.tsv` | One row per genome with presence calls and neighbourhood counts |

## Run the MassQL query

Copy [the Dpg–Dpg query](metabolomics/dpg_dpg.massql) into a MassQL runner and select your MS/MS data. It looks for product ions at **138.05, 303.10 and 331.09** within ±0.01 Da in the same spectrum. The manuscript records MassQL 2024.12.12. The example below was checked with MassQL 2026.3.14. [MassQL documentation](https://mwang87.github.io/MassQueryLanguage_Documentation/)

To try it without downloading the study data, run the query on the [two synthetic spectra](examples/dpg_dpg_example.mgf). Only **scan 1** should match. Scan 2 has its third ion outside the tolerance.

```bash
python -m pip install massql==2026.3.14
python - <<'PY'
from pathlib import Path
from massql import msql_engine

query = Path("metabolomics/dpg_dpg.massql").read_text()
matches = msql_engine.process_query(query, "examples/dpg_dpg_example.mgf")
print(matches["scan"].tolist())
PY
```

## Results

### VanHAX and X-domain summary across the candidate GPA strains and full collection

We screened the 13 candidate GPA strains (14 antiSMASH v7.0.0 regions, including both terminal-repeat copies in NBC 00450) with DIAMOND v2.1.16 and compared them against a whole-collection `cblaster` search across all 1,034 NBC genomes (`AEI58859.1` VanH, `AEI58860.1` VanA, `AEI58861.1` VanX). Across the full collection, 88 of 1,034 strains (8.51%) carried a complete 3-gene `vanHAX` locus, compared with 8 of 13 candidate GPA strains (61.54%; 7.85-fold enrichment vs non-candidates, Fisher's exact *p* = 1.83 × 10⁻⁶). Seven of the eight candidate strains carried a canonical `vanH–vanA–vanX` cassette, and NBC 00450 carried a noncanonical arrangement inside both terminal-repeat copies; in NBC 00654, the canonical cassette crosses the antiSMASH v7.0.0 region boundary (`vanX` extends 154 bp outside).

| Download | What's in it |
| --- | --- |
| [Unified Supplementary Table S1](study-results/Supplementary_Table_S1_Candidate_GPA_BGCs_Xdomain_VanHAX.csv) | Candidate GPA BGC 1-based intervals, NRPS locus tags, X-domain coordinates, VanHAX cassette calls, BGC co-localisation, and DIAMOND + cblaster % identities |
| [Supplementary VanHAX table](study-results/vanhax/Supplementary_Table_VanHAX.csv) | Locus tags, presence and absence calls, DIAMOND + cblaster alignment statistics, thresholds and BGC co-location |
| [Candidate region summary](study-results/vanhax/VanHAX_candidate_region_summary.csv) | One row per antiSMASH region, with genome-wide presence, full containment, X-domain loci, and DIAMOND + cblaster % identities |
| [VanHAX neighbourhoods](study-results/vanhax/VanHAX_neighborhoods.csv) | Gene order, cassette class and position relative to the candidate BGC |
| [Whole-collection cblaster % identity](study-results/vanhax/cblaster_NBC1034_vanHAX_identity.csv) | Whole-collection (1,034 genomes) `cblaster` BLASTp % identities for `AEI58859.1`, `AEI58860.1` and `AEI58861.1` |
| [Whole-collection cblaster hit counts](study-results/vanhax/cblaster_NBC1034_vanHAX_counts.csv) | Whole-collection (1,034 genomes) `cblaster` per-query hit counts (`0/1/2`) |
| [X-domain and NRPS loci](study-results/x-domains/Supplementary_Table_X_domains.csv) | antiSMASH v7.0.0 region boundaries, X-domain coordinates and NRPS locus tags (including manual `OG866_24035` review for NBC 00663) |

The VanHAX supplementary table includes the identity, query and subject coverage, E-value, thresholds, `cblaster` % identity, and per-gene co-localisation. `fully inside` and `crosses boundary` are separate calls. In NBC 00654, VanX crosses the antiSMASH v7.0.0 region boundary. In NBC 00663, antiSMASH v7.0.0 annotates `nrpspksdomains_OG866_24035_Condensation_LCL.8` (`5,274,356–5,275,342`); `hmmscan` and MAFFT alignment identify a split X-domain HMM match disrupted by an internal insertion.

The original antiSMASH v7.0.0 coordinates in the X-domain and Table S1 files are 1-based and inclusive (whereas `cblaster` reports 0-based `Start` coordinates). Source files and the supplementary tables can be regenerated locally using `study-results/build_supplementary_tables.py` with the project root and output folder as arguments.

## Study data and citation

The accessions below are listed in the manuscript.

- NBC actinomycete genomes and sequencing reads. [NCBI BioProject PRJNA747871](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA747871)
- LC–MS/MS data. [MassIVE MSV000097346](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000097346)
- RNA-seq data reanalysed in the study. [NCBI BioProject PRJNA1309148](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1309148)

If you use these scripts or the query, cite the manuscript by Williams and colleagues using the title above. The repository code is released under the [MIT license](LICENSE).
