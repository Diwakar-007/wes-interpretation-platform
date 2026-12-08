# ACMG engine validation against ClinVar

Truth: ClinVar classifications collapsed to P/LP, VUS, B/LB. The engine never sees ClinVar's classification of the variant itself (input VCF stripped of INFO; VEP run without the ClinVar track; PS1/PM5 exclude the variant's own record).

## Expert panel / practice guideline (3-4 stars)

22672 variants (0 could not be annotated).

| ClinVar \ wesinterp | P/LP | VUS | B/LB | total |
|---|---:|---:|---:|---:|
| **P/LP** | 9141 | 3688 | 16 | 12845 |
| **VUS** | 240 | 3626 | 217 | 4083 |
| **B/LB** | 9 | 2989 | 2746 | 5744 |

- Exact 3-class agreement: **68.4%**
- Pathogenic variants called P/LP (sensitivity): **71.2%**; called VUS: 3688; called B/LB: **16**
- Benign variants called B/LB: **47.8%**; called P/LP: **9**
- When the engine says P/LP it is right (precision): **97.3%**

### By consequence

| Consequence | n | agreement | P/LP sens. | B/LB sens. | P→B | B→P |
|---|---:|---:|---:|---:|---:|---:|
| LoF (nonsense/frameshift/canonical splice) | 8995 | 92.8% | 93.9% | 15.4% | 1 | 5 |
| missense | 8218 | 53.7% | 26.1% | 43.6% | 14 | 4 |
| synonymous | 2421 | 36.9% | 0.0% | 35.2% | 1 | 0 |
| intronic | 1417 | 74.4% | 0.0% | 75.6% | 0 | 0 |
| splice region (non-canonical) | 682 | 35.5% | 0.0% | 23.5% | 0 | 0 |
| UTR / non-coding / other | 628 | 69.4% | 0.0% | 70.4% | 0 | 0 |
| in-frame indel / stop-lost | 311 | 39.5% | 0.0% | 19.0% | 0 | 0 |

### Per criterion

How often each criterion fires in each truth class. A good pathogenic criterion fires often on P/LP and rarely on B/LB; *precision* is the share of its firings that are on the expected side.

| Criterion | fires on P/LP | fires on VUS | fires on B/LB | precision |
|---|---:|---:|---:|---:|
| BA1 | 1 (0.0%) | 1 | 916 (15.9%) | 99.9% |
| BP4 | 30 (0.2%) | 261 | 531 (9.2%) | 94.7% |
| BP7 | 11 (0.1%) | 111 | 2187 (38.1%) | 99.5% |
| BS1 | 3 (0.0%) | 17 | 961 (16.7%) | 99.7% |
| PM2 | 12250 (95.4%) | 3478 | 2125 (37.0%) | 85.2% |
| PM4 | 141 (1.1%) | 112 | 58 (1.0%) | 70.9% |
| PM5 | 2041 (15.9%) | 521 | 37 (0.6%) | 98.2% |
| PP3 | 2737 (21.3%) | 1114 | 188 (3.3%) | 93.6% |
| PS1 | 197 (1.5%) | 20 | 0 (0.0%) | 100.0% |
| PVS1 | 8737 (68.0%) | 184 | 11 (0.2%) | 99.9% |

## Two stars, random sample (multiple submitters, no conflicts)

9000 variants (0 could not be annotated).

| ClinVar \ wesinterp | P/LP | VUS | B/LB | total |
|---|---:|---:|---:|---:|
| **P/LP** | 2153 | 843 | 4 | 3000 |
| **VUS** | 30 | 2164 | 806 | 3000 |
| **B/LB** | 1 | 1356 | 1643 | 3000 |

- Exact 3-class agreement: **66.2%**
- Pathogenic variants called P/LP (sensitivity): **71.8%**; called VUS: 843; called B/LB: **4**
- Benign variants called B/LB: **54.8%**; called P/LP: **1**
- When the engine says P/LP it is right (precision): **98.6%**

### By consequence

| Consequence | n | agreement | P/LP sens. | B/LB sens. | P→B | B→P |
|---|---:|---:|---:|---:|---:|---:|
| missense | 3876 | 62.4% | 21.7% | 80.0% | 2 | 0 |
| LoF (nonsense/frameshift/canonical splice) | 2205 | 91.3% | 92.4% | 0.0% | 1 | 1 |
| synonymous | 1590 | 48.7% | 0.0% | 48.5% | 1 | 0 |
| intronic | 683 | 60.8% | 0.0% | 61.2% | 0 | 0 |
| splice region (non-canonical) | 364 | 36.0% | 0.0% | 21.5% | 0 | 0 |
| UTR / non-coding / other | 210 | 81.4% | 0.0% | 87.2% | 0 | 0 |
| in-frame indel / stop-lost | 72 | 51.4% | 0.0% | 42.9% | 0 | 0 |

### Per criterion

How often each criterion fires in each truth class. A good pathogenic criterion fires often on P/LP and rarely on B/LB; *precision* is the share of its firings that are on the expected side.

| Criterion | fires on P/LP | fires on VUS | fires on B/LB | precision |
|---|---:|---:|---:|---:|
| BA1 | 1 (0.0%) | 1 | 621 (20.7%) | 99.8% |
| BP4 | 13 (0.4%) | 1090 | 238 (7.9%) | 94.8% |
| BP7 | 2 (0.1%) | 4 | 1535 (51.2%) | 99.9% |
| BS1 | 1 (0.0%) | 5 | 407 (13.6%) | 99.8% |
| PM2 | 2769 (92.3%) | 2170 | 1033 (34.4%) | 72.8% |
| PM4 | 26 (0.9%) | 32 | 14 (0.5%) | 65.0% |
| PM5 | 390 (13.0%) | 29 | 1 (0.0%) | 99.7% |
| PP3 | 538 (17.9%) | 481 | 5 (0.2%) | 99.1% |
| PS1 | 37 (1.2%) | 0 | 0 (0.0%) | 100.0% |
| PVS1 | 2153 (71.8%) | 34 | 2 (0.1%) | 99.9% |

Serious discordances (P/LP ↔ B/LB): 30, listed in `discordant.tsv`.
