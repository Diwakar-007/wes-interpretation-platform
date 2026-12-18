# ACMG engine validation against ClinVar

Truth: ClinVar classifications collapsed to P/LP, VUS, B/LB. The engine never sees ClinVar's classification of the variant itself (input VCF stripped of INFO; VEP run without the ClinVar track; PS1/PM5 exclude the variant's own record).

## Expert panel / practice guideline (3-4 stars)

22672 variants (0 could not be annotated).

| ClinVar \ wesinterp | P/LP | VUS | B/LB | total |
|---|---:|---:|---:|---:|
| **P/LP** | 9535 | 3303 | 7 | 12845 |
| **VUS** | 349 | 3515 | 219 | 4083 |
| **B/LB** | 8 | 2787 | 2949 | 5744 |

- Exact 3-class agreement: **70.6%**
- Pathogenic variants called P/LP (sensitivity): **74.2%**; called VUS: 3303; called B/LB: **7**
- Benign variants called B/LB: **51.3%**; called P/LP: **8**
- When the engine says P/LP it is right (precision): **96.4%**

### By consequence

| Consequence | n | agreement | P/LP sens. | B/LB sens. | P→B | B→P |
|---|---:|---:|---:|---:|---:|---:|
| LoF (nonsense/frameshift/canonical splice) | 8995 | 92.8% | 93.8% | 15.4% | 1 | 3 |
| missense | 8218 | 57.3% | 37.5% | 42.7% | 5 | 5 |
| synonymous | 2421 | 37.0% | 0.0% | 34.9% | 0 | 0 |
| intronic | 1417 | 87.9% | 0.0% | 91.4% | 1 | 0 |
| splice region (non-canonical) | 682 | 36.7% | 0.0% | 28.7% | 0 | 0 |
| UTR / non-coding / other | 628 | 69.4% | 0.0% | 70.4% | 0 | 0 |
| in-frame indel / stop-lost | 311 | 39.5% | 0.0% | 19.0% | 0 | 0 |

### Per criterion

How often each criterion fires in each truth class. A good pathogenic criterion fires often on P/LP and rarely on B/LB; *precision* is the share of its firings that are on the expected side.

| Criterion | fires on P/LP | fires on VUS | fires on B/LB | precision |
|---|---:|---:|---:|---:|
| BA1 | 0 (0.0%) | 1 | 916 (15.9%) | 100.0% |
| BP4 | 20 (0.2%) | 291 | 871 (15.2%) | 97.8% |
| BP7 | 3 (0.0%) | 97 | 2145 (37.3%) | 99.9% |
| BS1 | 3 (0.0%) | 17 | 961 (16.7%) | 99.7% |
| PM1 | 1137 (8.9%) | 435 | 24 (0.4%) | 97.9% |
| PM2 | 12250 (95.4%) | 3478 | 2125 (37.0%) | 85.2% |
| PM4 | 141 (1.1%) | 112 | 58 (1.0%) | 70.9% |
| PM5 | 2041 (15.9%) | 521 | 37 (0.6%) | 98.2% |
| PP3 | 3136 (24.4%) | 1328 | 255 (4.4%) | 92.5% |
| PS1 | 197 (1.5%) | 20 | 0 (0.0%) | 100.0% |
| PVS1 | 8731 (68.0%) | 180 | 9 (0.2%) | 99.9% |

## Two stars, random sample (multiple submitters, no conflicts)

9000 variants (0 could not be annotated).

| ClinVar \ wesinterp | P/LP | VUS | B/LB | total |
|---|---:|---:|---:|---:|
| **P/LP** | 2202 | 793 | 5 | 3000 |
| **VUS** | 31 | 2212 | 757 | 3000 |
| **B/LB** | 0 | 1250 | 1750 | 3000 |

- Exact 3-class agreement: **68.5%**
- Pathogenic variants called P/LP (sensitivity): **73.4%**; called VUS: 793; called B/LB: **5**
- Benign variants called B/LB: **58.3%**; called P/LP: **0**
- When the engine says P/LP it is right (precision): **98.6%**

### By consequence

| Consequence | n | agreement | P/LP sens. | B/LB sens. | P→B | B→P |
|---|---:|---:|---:|---:|---:|---:|
| missense | 3878 | 64.9% | 28.4% | 78.9% | 0 | 0 |
| LoF (nonsense/frameshift/canonical splice) | 2205 | 91.3% | 92.4% | 0.0% | 1 | 0 |
| synonymous | 1590 | 47.7% | 0.0% | 47.5% | 0 | 0 |
| intronic | 681 | 77.7% | 0.0% | 79.9% | 4 | 0 |
| splice region (non-canonical) | 364 | 37.4% | 0.0% | 23.5% | 0 | 0 |
| UTR / non-coding / other | 210 | 81.4% | 0.0% | 87.2% | 0 | 0 |
| in-frame indel / stop-lost | 72 | 51.4% | 0.0% | 42.9% | 0 | 0 |

### Per criterion

How often each criterion fires in each truth class. A good pathogenic criterion fires often on P/LP and rarely on B/LB; *precision* is the share of its firings that are on the expected side.

| Criterion | fires on P/LP | fires on VUS | fires on B/LB | precision |
|---|---:|---:|---:|---:|
| BA1 | 1 (0.0%) | 1 | 621 (20.7%) | 99.8% |
| BP4 | 17 (0.6%) | 1033 | 482 (16.1%) | 96.6% |
| BP7 | 1 (0.0%) | 5 | 1499 (50.0%) | 99.9% |
| BS1 | 1 (0.0%) | 5 | 407 (13.6%) | 99.8% |
| PM1 | 135 (4.5%) | 23 | 1 (0.0%) | 99.3% |
| PM2 | 2769 (92.3%) | 2170 | 1033 (34.4%) | 72.8% |
| PM4 | 26 (0.9%) | 32 | 14 (0.5%) | 65.0% |
| PM5 | 390 (13.0%) | 29 | 1 (0.0%) | 99.7% |
| PP3 | 612 (20.4%) | 610 | 41 (1.4%) | 93.7% |
| PS1 | 37 (1.2%) | 0 | 0 (0.0%) | 100.0% |
| PVS1 | 2152 (71.7%) | 32 | 1 (0.0%) | 100.0% |

Serious discordances (P/LP ↔ B/LB): 20, listed in `discordant.tsv`.
