# Multi-omics analysis maps tissue-specific G-quadruplex landscapes and their regulatory associations in human cells

This repository contains analysis scripts for our study of DNA G-quadruplexes (G4s) in 296 samples across 14 human tissue categories. We integrated G4 profiles with multi-omics data to examine how tissue-specific G4 patterns relate to gene regulation and 3D genome organization.

## 1. Data processing

The [Data_processing](Data_processing/) scripts build a shared catalogue of human G4 sites (hg38) and quantify each site across samples and tissues.

| Step | Analysis |
| --- | --- |
| 1. [Filter peaks](Data_processing/step1_narrowPeak_filter.sh) | Subtract ENCODE blacklist regions and retain narrowPeak records with fold enrichment > 4. |
| 2. [Merge G4 sites](Data_processing/step2_summitexpand_merged.py) | Pool filtered peaks, extend each summit by 200 bp on either side, and merge overlapping intervals into a nonredundant G4 catalogue. |
| 3. [Tissue occupancy](Data_processing/step3_tissue_occupancy_matrix.py) | Count the samples with an overlapping peak at each site within each tissue. |
| 4. [Sample occupancy](Data_processing/step4_sample_occupancy_matrix.py) | Record peak presence (1) or absence (0) for each site in each sample. |
| 5. [Sample RPKM](Data_processing/step5_sample_RPKM_matrix.py) | Calculate the mean signal across each G4 interval from each sample's normalized bigWig track. |
| 6. [Tissue RPKM](Data_processing/step6_tissue_meanRPKM_matrix.py) | Take the median of the sample-level interval means within each tissue. |

## 2. G4 classification

The [G4classify](G4classify/) scripts compare a target tissue with all other tissues using peak occupancy and RPKM signal. The thresholds below are script defaults unless otherwise specified.

### Tissue-specific G4s (tsG4s)

- [Occupancy screen](G4classify/SpecificG4/SpecificG4_occupancy.py) — Retain sites detected in a user-defined minimum number of target samples, with no peaks in other tissues and a target-tissue RPKM of at least 1.
- [Signal comparison](G4classify/SpecificG4/SpecificG4_RPKM.py) — Require peaks in at least two target samples and none elsewhere. Test for higher RPKM in the target tissue using a one-sided Mann–Whitney U test with Benjamini–Hochberg correction (q < 0.05).

### Tissue-absent G4s (aG4s)

- [Occupancy screen](G4classify/AbsentG4/AbsentG4_occupancy.py) — Select sites detected in at most two target samples and in at least two other tissues.
- [Signal comparison](G4classify/AbsentG4/AbsentG4_RPKM.py) — Test for lower signal in the target tissue using a one-sided Mann–Whitney U test. Retain sites with an FDR-adjusted p-value ≤ 0.05 and a difference in mean log₂(RPKM + 1) of ≤ −0.5 (target minus others).

## 3. Downstream analyses

[Figure 1](Figure1/) and [Figure 2](Figure2/) cover cross-tissue G4 patterns and chromatin states. [Figure 3](Figure3/) and [Figure 4](Figure4/) examine transcription factor binding and tissue prediction from gene expression. [Figure 5](Figure5/) and [Figure 6](Figure6/) explore G4 distribution across chromatin domains and local Hi-C contact patterns.
