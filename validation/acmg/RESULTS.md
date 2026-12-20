# ACMG engine validation against ClinVar

Truth: ClinVar classifications collapsed to P/LP, VUS, B/LB. The engine never sees ClinVar's classification of the variant itself (input VCF stripped of INFO; VEP run without the ClinVar track; PS1/PM5 exclude the variant's own record).

## Expert panel / practice guideline (3-4 stars)

22672 variants (0 could not be annotated).

| ClinVar \ wesinterp | P/LP | VUS | B/LB | total |
|---|---:|---:|---:|---:|
| **P/LP** | 9701 | 3137 | 7 | 12845 |
| **VUS** | 404 | 3258 | 421 | 4083 |
| **B/LB** | 9 | 2041 | 3694 | 5744 |

- Exact 3-class agreement: **73.5%**
- Pathogenic variants called P/LP (sensitivity): **75.5%**; called VUS: 3137; called B/LB: **7**
- Benign variants called B/LB: **64.3%**; called P/LP: **9**
- When the engine says P/LP it is right (precision): **95.9%**

### By consequence

| Consequence | n | agreement | P/LP sens. | B/LB sens. | P→B | B→P |
|---|---:|---:|---:|---:|---:|---:|
| LoF (nonsense/frameshift/canonical splice) | 8995 | 92.8% | 93.8% | 15.4% | 1 | 3 |
| missense | 8218 | 57.6% | 42.2% | 48.2% | 5 | 6 |
| synonymous | 2421 | 60.3% | 0.0% | 61.5% | 0 | 0 |
| intronic | 1417 | 90.9% | 0.0% | 94.9% | 1 | 0 |
| splice region (non-canonical) | 682 | 37.1% | 0.0% | 30.1% | 0 | 0 |
| UTR / non-coding / other | 628 | 69.4% | 0.0% | 70.4% | 0 | 0 |
| in-frame indel / stop-lost | 311 | 45.0% | 0.0% | 50.0% | 0 | 0 |

### Per criterion

How often each criterion fires in each truth class. A good pathogenic criterion fires often on P/LP and rarely on B/LB; *precision* is the share of its firings that are on the expected side.

| Criterion | fires on P/LP | fires on VUS | fires on B/LB | precision |
|---|---:|---:|---:|---:|
| BA1 | 0 (0.0%) | 1 | 916 (15.9%) | 100.0% |
| BP3 | 2 (0.0%) | 3 | 19 (0.3%) | 90.5% |
| BP4 | 21 (0.2%) | 488 | 965 (16.8%) | 97.9% |
| BP7 | 3 (0.0%) | 97 | 2145 (37.3%) | 99.9% |
| BS1 | 3 (0.0%) | 17 | 961 (16.7%) | 99.7% |
| PM1 | 1137 (8.9%) | 435 | 24 (0.4%) | 97.9% |
| PM2 | 11254 (87.6%) | 2741 | 1081 (18.8%) | 91.2% |
| PM4 | 139 (1.1%) | 109 | 39 (0.7%) | 78.1% |
| PM5 | 2041 (15.9%) | 521 | 37 (0.6%) | 98.2% |
| PP3 | 3458 (26.9%) | 1768 | 267 (4.6%) | 92.8% |
| PS1 | 197 (1.5%) | 20 | 0 (0.0%) | 100.0% |
| PVS1 | 8731 (68.0%) | 180 | 9 (0.2%) | 99.9% |

## Two stars, random sample (multiple submitters, no conflicts)

9000 variants (0 could not be annotated).

| ClinVar \ wesinterp | P/LP | VUS | B/LB | total |
|---|---:|---:|---:|---:|
| **P/LP** | 2235 | 759 | 6 | 3000 |
| **VUS** | 31 | 1986 | 983 | 3000 |
| **B/LB** | 0 | 863 | 2137 | 3000 |

- Exact 3-class agreement: **70.6%**
- Pathogenic variants called P/LP (sensitivity): **74.5%**; called VUS: 759; called B/LB: **6**
- Benign variants called B/LB: **71.2%**; called P/LP: **0**
- When the engine says P/LP it is right (precision): **98.6%**

### By consequence

| Consequence | n | agreement | P/LP sens. | B/LB sens. | P→B | B→P |
|---|---:|---:|---:|---:|---:|---:|
| missense | 3877 | 60.5% | 32.9% | 82.7% | 0 | 0 |
| LoF (nonsense/frameshift/canonical splice) | 2205 | 91.3% | 92.4% | 0.0% | 1 | 0 |
| synonymous | 1590 | 67.4% | 0.0% | 67.5% | 0 | 0 |
| intronic | 681 | 84.3% | 0.0% | 87.8% | 5 | 0 |
| splice region (non-canonical) | 364 | 39.0% | 0.0% | 25.9% | 0 | 0 |
| UTR / non-coding / other | 211 | 81.5% | 0.0% | 87.2% | 0 | 0 |
| in-frame indel / stop-lost | 72 | 51.4% | 0.0% | 64.3% | 0 | 0 |

### Per criterion

How often each criterion fires in each truth class. A good pathogenic criterion fires often on P/LP and rarely on B/LB; *precision* is the share of its firings that are on the expected side.

| Criterion | fires on P/LP | fires on VUS | fires on B/LB | precision |
|---|---:|---:|---:|---:|
| BA1 | 1 (0.0%) | 1 | 621 (20.7%) | 99.8% |
| BP3 | 0 (0.0%) | 4 | 4 (0.1%) | 100.0% |
| BP4 | 18 (0.6%) | 1168 | 510 (17.0%) | 96.6% |
| BP7 | 1 (0.0%) | 5 | 1499 (50.0%) | 99.9% |
| BS1 | 1 (0.0%) | 5 | 407 (13.6%) | 99.8% |
| PM1 | 135 (4.5%) | 23 | 1 (0.0%) | 99.3% |
| PM2 | 2535 (84.5%) | 1451 | 590 (19.7%) | 81.1% |
| PM4 | 26 (0.9%) | 28 | 10 (0.3%) | 72.2% |
| PM5 | 390 (13.0%) | 29 | 1 (0.0%) | 99.7% |
| PP3 | 684 (22.8%) | 660 | 42 (1.4%) | 94.2% |
| PS1 | 37 (1.2%) | 0 | 0 (0.0%) | 100.0% |
| PVS1 | 2152 (71.7%) | 32 | 1 (0.0%) | 100.0% |

Serious discordances (P/LP ↔ B/LB): 22, listed in `discordant.tsv`.
