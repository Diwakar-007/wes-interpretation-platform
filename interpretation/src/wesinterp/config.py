"""All classification thresholds in one place, with their sources.

These are generic (gene-agnostic) defaults. Expert panels (ClinGen VCEPs) publish
gene-specific values, e.g. different allele-frequency cut-offs for CFTR or MYH7.
"""

from dataclasses import dataclass

# gnomAD continental populations used for the "popmax" allele frequency.
# Founder / small populations (ASJ, FIN, MID, AMI, "remaining") are excluded, as ClinGen recommends.
POPMAX_POPULATIONS = ("AFR", "AMR", "EAS", "NFE", "SAS")


@dataclass(frozen=True)
class Thresholds:
    # --- population frequency ---
    ba1_af: float = 0.05        # BA1: > 5% in any continental population (ClinGen SVI, Ghosh 2018)
    # BS1: allele frequency higher than expected for the disorder. Depends on inheritance:
    #  - recessive: healthy carriers are common (CFTR p.Phe508del is ~1.5% in Europeans), so the
    #    cut-off must be high. 0.02 ~ the allele frequency behind a 1/2500 recessive disease.
    #  - dominant: one allele causes disease, so even 0.1% is too common for a rare disorder.
    #  - unknown / mixed inheritance: generic 1%.
    bs1_af: float = 0.01
    bs1_af_recessive: float = 0.02
    bs1_af_dominant: float = 0.001
    pm2_af: float = 0.0001      # PM2_Supporting: absent, or extremely rare (ClinGen SVI 2020 downgrade)

    # --- PP3 / BP4 from REVEL (Pejaver et al. 2022, AJHG 109:2163) ---
    revel_pp3_strong: float = 0.932
    revel_pp3_moderate: float = 0.773
    revel_pp3_supporting: float = 0.644
    revel_bp4_supporting: float = 0.290
    revel_bp4_moderate: float = 0.183
    revel_bp4_strong: float = 0.016

    # --- SpliceAI, ClinGen SVI splicing subgroup (Walker et al. 2023, AJHG 110:1046) ---
    spliceai_pp3: float = 0.2   # >= : splicing impact predicted (PP3)
    spliceai_bp4: float = 0.1   # <= : no splicing impact predicted (BP4; required for BP7)

    # --- PVS1: loss of function must be a known disease mechanism for the gene ---
    # Any of: ClinGen haploinsufficiency score 3 (dominant) or 30 (recessive);
    # at least `lof_clinvar_min` OTHER pathogenic truncating variants in ClinVar (>= 1 star);
    # gnomAD LOEUF < 0.6 (LoF-intolerant). LOEUF alone misses recessive and adult-onset genes
    # (CFTR, PAH, BRCA1/2), whose carriers are not depleted in the population.
    loeuf_max: float = 0.6
    lof_clinvar_min: int = 3

    # --- PM1: mutational hotspot, derived from ClinVar ---
    # At least `pm1_min_residues` OTHER residues within +/- `pm1_window` amino acids carry a pathogenic/likely
    # pathogenic missense variant (>= 1 star), and no benign/likely benign missense variant lies in the window.
    # Chosen on the ClinVar validation set (validation/acmg): +/-5 aa and >= 4 residues raised missense
    # sensitivity from 26% to 37% with one extra benign variant called pathogenic.
    pm1_window: int = 5
    pm1_min_residues: int = 4


# ClinGen SVI BA1 exception list (Ghosh et al. 2018, Hum Mutat 39:1525; list dated 2018-07-30).
# These variants are common (> 5% in a population) but are not benign, so neither BA1 nor BS1 is applied.
# Matched on gene + HGVS c. (transcript version ignored); the transcripts are the MANE Select ones.
BA1_EXCEPTIONS = {
    ("ACAD9", "c.-44_-41dup"),
    ("GJB2", "c.109G>A"),       # p.Val37Ile
    ("HFE", "c.187C>G"),        # p.His63Asp
    ("HFE", "c.845G>A"),        # p.Cys282Tyr
    ("MEFV", "c.1105C>T"),      # p.Pro369Ser
    ("MEFV", "c.1223G>A"),      # p.Arg408Gln
    ("PIBF1", "c.1214G>A"),     # p.Arg405Gln
    ("ACADS", "c.511C>T"),      # p.Arg171Trp
    ("BTD", "c.1330G>C"),       # p.Asp444His
}


DEFAULT_THRESHOLDS = Thresholds()

# Tavtigian 2020 point ranges for the final 5-tier classification
CLASS_POINTS = (
    (10, "Pathogenic"),
    (6, "Likely pathogenic"),
    (0, "Uncertain significance"),
    (-6, "Likely benign"),
)
BENIGN = "Benign"
