# ACMG engine validation against ClinVar

Truth: ClinVar classifications collapsed to P/LP, VUS, B/LB. The engine never sees ClinVar's classification of the variant itself (input VCF stripped of INFO; VEP run without the ClinVar track; PS1/PM5 exclude the variant's own record).

## Expert panel / practice guideline (3-4 stars)

22672 variants (0 could not be annotated).

| ClinVar \ wesinterp | P/LP | VUS | B/LB | total |
|---|---:|---:|---:|---:|
| **P/LP** | 9899 | 2928 | 18 | 12845 |
| **VUS** | 442 | 3190 | 451 | 4083 |
| **B/LB** | 8 | 1427 | 4309 | 5744 |

- Exact 3-class agreement: **76.7%**
- Pathogenic variants called P/LP (sensitivity): **77.1%**; called VUS: 2928; called B/LB: **18**
- Benign variants called B/LB: **75.0%**; called P/LP: **8**
- When the engine says P/LP it is right (precision): **95.7%**

### By consequence

| Consequence | n | agreement | P/LP sens. | B/LB sens. | P→B | B→P |
|---|---:|---:|---:|---:|---:|---:|
| LoF (nonsense/frameshift/canonical splice) | 8995 | 92.7% | 93.7% | 46.2% | 2 | 3 |
| missense | 8218 | 62.5% | 48.1% | 64.9% | 11 | 5 |
| synonymous | 2421 | 70.8% | 0.0% | 72.7% | 0 | 0 |
| intronic | 1417 | 91.4% | 0.0% | 95.4% | 2 | 0 |
| splice region (non-canonical) | 682 | 43.8% | 0.0% | 46.7% | 2 | 0 |
| UTR / non-coding / other | 628 | 73.9% | 0.0% | 83.7% | 1 | 0 |
| in-frame indel / stop-lost | 311 | 47.9% | 0.0% | 67.2% | 0 | 0 |

### Per criterion

How often each criterion fires in each truth class. A good pathogenic criterion fires often on P/LP and rarely on B/LB; *precision* is the share of its firings that are on the expected side.

| Criterion | fires on P/LP | fires on VUS | fires on B/LB | precision |
|---|---:|---:|---:|---:|
| BA1 | 3 (0.0%) | 7 | 2033 (35.4%) | 99.9% |
| BP3 | 2 (0.0%) | 3 | 19 (0.3%) | 90.5% |
| BP4 | 21 (0.2%) | 488 | 965 (16.8%) | 97.9% |
| BP7 | 3 (0.0%) | 97 | 2145 (37.3%) | 99.9% |
| BS1 | 25 (0.2%) | 73 | 807 (14.0%) | 97.0% |
| PM1 | 1137 (8.9%) | 435 | 24 (0.4%) | 97.9% |
| PM2 | 11037 (85.9%) | 2860 | 826 (14.4%) | 93.0% |
| PM4 | 139 (1.1%) | 109 | 39 (0.7%) | 78.1% |
| PM5 | 2041 (15.9%) | 521 | 37 (0.6%) | 98.2% |
| PP2 | 249 (1.9%) | 65 | 26 (0.5%) | 90.5% |
| PP3 | 3458 (26.9%) | 1768 | 267 (4.6%) | 92.8% |
| PS1 | 197 (1.5%) | 20 | 0 (0.0%) | 100.0% |
| PVS1 | 8731 (68.0%) | 180 | 9 (0.2%) | 99.9% |

## Two stars, random sample (multiple submitters, no conflicts)

9000 variants (0 could not be annotated).

| ClinVar \ wesinterp | P/LP | VUS | B/LB | total |
|---|---:|---:|---:|---:|
| **P/LP** | 2339 | 654 | 7 | 3000 |
| **VUS** | 43 | 1977 | 980 | 3000 |
| **B/LB** | 0 | 852 | 2148 | 3000 |

- Exact 3-class agreement: **71.8%**
- Pathogenic variants called P/LP (sensitivity): **78.0%**; called VUS: 654; called B/LB: **7**
- Benign variants called B/LB: **71.6%**; called P/LP: **0**
- When the engine says P/LP it is right (precision): **98.2%**

### By consequence

| Consequence | n | agreement | P/LP sens. | B/LB sens. | P→B | B→P |
|---|---:|---:|---:|---:|---:|---:|
| missense | 3877 | 63.1% | 47.0% | 83.3% | 0 | 0 |
| LoF (nonsense/frameshift/canonical splice) | 2205 | 91.3% | 92.4% | 0.0% | 1 | 0 |
| synonymous | 1590 | 68.0% | 0.0% | 68.1% | 1 | 0 |
| intronic | 681 | 84.1% | 0.0% | 87.6% | 5 | 0 |
| splice region (non-canonical) | 364 | 39.3% | 0.0% | 26.3% | 0 | 0 |
| UTR / non-coding / other | 211 | 81.0% | 0.0% | 87.2% | 0 | 0 |
| in-frame indel / stop-lost | 72 | 51.4% | 0.0% | 64.3% | 0 | 0 |

### Per criterion

How often each criterion fires in each truth class. A good pathogenic criterion fires often on P/LP and rarely on B/LB; *precision* is the share of its firings that are on the expected side.

| Criterion | fires on P/LP | fires on VUS | fires on B/LB | precision |
|---|---:|---:|---:|---:|
| BA1 | 1 (0.0%) | 2 | 637 (21.2%) | 99.8% |
| BP3 | 0 (0.0%) | 4 | 4 (0.1%) | 100.0% |
| BP4 | 18 (0.6%) | 1167 | 510 (17.0%) | 96.6% |
| BP7 | 1 (0.0%) | 5 | 1499 (50.0%) | 99.9% |
| BS1 | 1 (0.0%) | 14 | 415 (13.8%) | 99.8% |
| PM1 | 135 (4.5%) | 23 | 1 (0.0%) | 99.3% |
| PM2 | 2544 (84.8%) | 1453 | 586 (19.5%) | 81.3% |
| PM4 | 26 (0.9%) | 28 | 10 (0.3%) | 72.2% |
| PM5 | 390 (13.0%) | 29 | 1 (0.0%) | 99.7% |
| PP2 | 195 (6.5%) | 99 | 5 (0.2%) | 97.5% |
| PP3 | 684 (22.8%) | 661 | 42 (1.4%) | 94.2% |
| PS1 | 37 (1.2%) | 0 | 0 (0.0%) | 100.0% |
| PVS1 | 2152 (71.7%) | 32 | 1 (0.0%) | 100.0% |

Serious discordances (P/LP ↔ B/LB): 33, listed in `discordant.tsv`.
