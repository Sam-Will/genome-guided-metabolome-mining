# Genome-Guided Metabolome Mining: A Data-Driven Approach for Targeted Glycopeptide Discovery

**Sam E. Williams, Jens-Peter Rodler, Thomas J Booth, Christopher M. Whitford, Anna Rudenko, Christian Kronborg Cantalapiedra, Pep Charusanti, Evi Stegmann and Tilmann Weber**

We started with candidate glycopeptide biosynthetic gene clusters (BGCs), then used the predicted peptide scaffold to decide what to look for in the MS/MS data. This repository contains the X-domain screen, the `cblaster` *vanHAX* study tables, and the MassQL query used in the study.

- [Find antiSMASH X-domain annotations](#find-x-domains)
- [Whole-collection `cblaster` *vanHAX* queries](#cblaster-vanhax-queries)
- [Run the Dpg–Dpg MassQL query](#run-the-massql-query)
- [Results](#results)
- [Study data and citation](#study-data-and-citation)

## Setup

The genomics scripts were tested with Python 3.12 and Biopython 1.87.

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

The TSV has one row per exact `/aSDomain="X"` annotation, with the region, protein identifier, strand and region-relative nucleotide coordinates. This is an annotation screen; in `NBC_00663`, antiSMASH v7.0.0 annotates `nrpspksdomains_OG866_24035_Condensation_LCL.8` (`5,274,356–5,275,342`), while `hmmscan` and MAFFT alignment identify a split X-domain HMM match disrupted by an internal insertion.

## `cblaster` *vanHAX* queries

We searched all 1,034 genomes in the NBC actinomycete collection with `cblaster` using the *vanHAX* resistance cassette from the vancomycin reference cluster ([MIBiG BGC0000455](https://mibig.secondarymetabolites.org/repository/BGC0000455.6/)):

| Family | Vancomycin reference (`BGC0000455`) |
| --- | --- |
| VanH | `AEI58859.1` |
| VanA | `AEI58860.1` |
| VanX | `AEI58861.1` |

A canonical *vanHAX* cassette has consecutive, same-strand CDSs in *vanH–vanA–vanX* transcriptional order with inter-CDS gaps of at most 1 kb (`NBC_00450` carries a noncanonical arrangement inside both terminal-repeat copies).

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

### GNPS public library specificity check

To evaluate background hit rates across characterised metabolites, we also screened the `ALL_GNPS.mgf` reference library (`Last-Modified: 29 March 2026`, accessed `10 November 2026`; `2,091,446` total spectra, `1,802,077` positive ion) using a strict `>0.5%` relative-intensity version of the query ([`dpg_dpg_intensity_0p5.massql`](metabolomics/gnps_library_screen/dpg_dpg_intensity_0p5.massql), `MassQL v2026.3.14`). This returned `83 / 1,802,077` (`0.0046%`) positive-ion library hits (`6 / 1,802,077`, `0.00033%` at precursor *m/z* ≥ 800), none of which were glycopeptides; full hit tables and provenance are stored in [`metabolomics/gnps_library_screen/`](metabolomics/gnps_library_screen/README.md).

## Results

### *vanHAX* and X-domain summary across the candidate GPA strains and full collection

Across the 1,034-genome NBC collection, 88 strains (8.51%) carried a complete 3-gene `vanHAX` locus (`AEI58859.1–AEI58861.1`), compared with 8 of the 13 candidate GPA strains (61.54%; 7.85-fold enrichment vs non-candidates, Fisher's exact *p* = 1.83 × 10⁻⁶). Seven of the eight candidate strains carried a canonical `vanH–vanA–vanX` cassette, and `NBC_00450` carried a noncanonical arrangement inside both terminal-repeat copies; in `NBC_00654`, the canonical cassette crosses the antiSMASH v7.0.0 region boundary (`vanX` extends 154 bp outside).

| Download | What's in it |
| --- | --- |
| [Supplementary Table S1](study-results/Supplementary_Table_S1_Candidate_GPA_BGCs_Xdomain_VanHAX.csv) | Candidate GPA BGC 1-based intervals, NRPS locus tags, X-domain coordinates, `vanHAX` cassette calls, BGC co-localisation, and `cblaster` % identities (`AEI58859.1–AEI58861.1`) |
| [Whole-collection `cblaster` % identity](study-results/vanhax/cblaster_NBC1034_vanHAX_identity.csv) | Whole-collection (1,034 genomes) `cblaster` BLASTp % identities for `AEI58859.1`, `AEI58860.1` and `AEI58861.1` |
| [Whole-collection `cblaster` hit counts](study-results/vanhax/cblaster_NBC1034_vanHAX_counts.csv) | Whole-collection (1,034 genomes) `cblaster` per-query hit counts (`0/1/2`) |
| [Candidate region summary](study-results/vanhax/VanHAX_candidate_region_summary.csv) | One row per antiSMASH region, with genome-wide presence, full containment, X-domain loci, and `cblaster` % identities |
| [`vanHAX` neighbourhoods](study-results/vanhax/VanHAX_neighborhoods.csv) | Gene order, cassette class and position relative to the candidate BGC |
| [X-domain and NRPS loci](study-results/x-domains/Supplementary_Table_X_domains.csv) | antiSMASH v7.0.0 region boundaries, X-domain coordinates and NRPS locus tags (including manual `OG866_24035` review for `NBC_00663`) |

The antiSMASH v7.0.0 coordinates in the X-domain and Table S1 files are 1-based and inclusive (whereas `cblaster` reports 0-based `Start` coordinates). Source files and the supplementary tables can be regenerated locally using `study-results/build_supplementary_tables.py` with the project root and output folder as arguments.

### GNPS public library MassQL screen

| Download | What's in it |
| --- | --- |
| [Strict `>0.5%` MassQL query](metabolomics/gnps_library_screen/dpg_dpg_intensity_0p5.massql) | Three-ion query (*m/z* 138.05, 303.1, 331.09; ±0.01 Da) requiring `INTENSITYPERCENT>0.5` |
| [GNPS `>0.5%` library hits](metabolomics/gnps_library_screen/gnps_hits_intensity_gt_0p5.csv) | 126 GNPS library spectra (83 positive, 43 negative) passing `INTENSITYPERCENT>0.5` |
| [GNPS unfiltered matches](metabolomics/gnps_library_screen/gnps_all_unfiltered_matches.csv) | All 233 GNPS library spectra (185 positive, 48 negative) matching the three mass windows prior to intensity filtering |
| [GNPS filter comparison](metabolomics/gnps_library_screen/gnps_filter_comparison.csv) | Hit counts and positive-ion percentages across intensity (`none`, `>0.5%`, `>1%`, `>1.5%`) and precursor (`none`, `≥800`) thresholds |
| [GNPS screen notes](metabolomics/gnps_library_screen/README.md) | `ALL_GNPS.mgf` snapshot provenance (`29 March 2026`, accessed `10 November 2026`) and interpretation caveats |

## Study data and citation

The accessions below are listed in the manuscript.

- NBC actinomycete genomes and sequencing reads. [NCBI BioProject PRJNA747871](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA747871)
- LC–MS/MS data. [MassIVE MSV000097346](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000097346)
- RNA-seq data reanalysed in the study. [NCBI BioProject PRJNA1309148](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1309148)

If you use these scripts or the query, cite the manuscript by Williams and colleagues using the title above. The repository code is released under the [MIT license](LICENSE).
