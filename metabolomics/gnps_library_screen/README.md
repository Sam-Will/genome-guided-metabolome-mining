# GNPS public library specificity check

This directory contains the strict `>0.5%` relative-intensity MassQL query and the matching spectral records from screening the public GNPS reference library (`ALL_GNPS.mgf`) to evaluate the background hit rate and false-positive risk of the three-ion Dpg query (*m/z* 138.05, 303.10, and 331.09, ±0.01 Da).

## Snapshot and software provenance

- **Library snapshot:** `ALL_GNPS.mgf` (`Last-Modified: 29 March 2026 01:41:47 GMT`, accessed `10 November 2026`; `4,533,916,079` bytes).
- **Library size:** `2,091,446` total MS/MS spectra (`1,802,077` positive ion, `287,708` negative ion, `1,661` unknown polarity).
- **Strict intensity query:** [`dpg_dpg_intensity_0p5.massql`](dpg_dpg_intensity_0p5.massql), executed with `MassQL v2026.3.14` requiring `INTENSITYPERCENT>0.5` (strictly greater than `0.5%` of each spectrum's base peak) on all three product-ion windows (`±0.01 Da`) against the retrieved unfiltered candidate records.

## Summary of library hits

| Filter | Precursor *m/z* | Positive hits | Negative hits | Total hits | % of 1,802,077 positive spectra |
| --- | --- | ---: | ---: | ---: | ---: |
| Unfiltered (±0.01 Da only) | Any | 185 | 48 | 233 | 0.0103% |
| `INTENSITYPERCENT > 0.5` | Any | 83 | 43 | 126 | 0.0046% |
| `INTENSITYPERCENT > 0.5` | ≥ 800 | 6 | 3 | 9 | 0.00033% |

*(See [`gnps_filter_comparison.csv`](gnps_filter_comparison.csv) for additional `>1%` and `>1.5%` threshold comparisons.)*

## Files in this folder

| File | Description |
| --- | --- |
| [`dpg_dpg_intensity_0p5.massql`](dpg_dpg_intensity_0p5.massql) | Strict MassQL query requiring `INTENSITYPERCENT>0.5` for *m/z* 138.05, 303.1, and 331.09 (`±0.01 Da`) |
| [`gnps_hits_intensity_gt_0p5.csv`](gnps_hits_intensity_gt_0p5.csv) | The 126 GNPS library spectra (83 positive, 43 negative) passing the `>0.5%` relative-intensity threshold in MassQL, with `precursor_mz_ge_800` flag, fragment intensities, and metadata |
| [`gnps_all_unfiltered_matches.csv`](gnps_all_unfiltered_matches.csv) | All 233 GNPS library spectra (185 positive, 48 negative) matching the three mass windows before intensity filtering |
| [`gnps_filter_comparison.csv`](gnps_filter_comparison.csv) | Summary table comparing hit counts across relative-intensity (`none`, `>0.5%`, `>1%`, `>1.5%`) and precursor (`none`, `≥800`) filters |

## Interpretation notes

- **Counts reflect spectral records, not unique compounds:** replicate spectra and suspect/propagated annotations exist in `ALL_GNPS.mgf`, so hit percentages represent library spectrum hit frequencies rather than independently validated chemical false-positive rates.
- **No GPAs among the `>0.5%` positive-ion hits:** none of the 83 positive-ion library spectra passing `>0.5%` are annotated as glycopeptides. Three unfiltered teichomycin (teicoplanin) spectra (`CCMSLIB00004721533`, `CCMSLIB00004721539`, `CCMSLIB00004721540`) matched the three mass windows without intensity filtering but were excluded at `>0.5%` because their *m/z* 331 peak measured only `0.035–0.136%` of the base peak.
- **Precursor *m/z* ≥ 800 caveat:** applying an `m/z ≥ 800` precursor cutoff reduces positive-ion hits from `83` to `6` (`0.00033%`), but is illustrative only—it excludes doubly or multiply charged GPA ions below *m/z* 800 (such as the `m/z 719.2197` feature observed in `NBC_01261`).
