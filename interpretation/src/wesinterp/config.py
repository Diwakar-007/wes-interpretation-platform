"""All classification thresholds in one place, with their sources.

These are generic (gene-agnostic) defaults. Expert panels (ClinGen VCEPs) publish
gene-specific values, e.g. different allele-frequency cut-offs for CFTR or MYH7.
"""

from dataclasses import dataclass

# gnomAD continental populations used for the "popmax" allele frequency.
# Founder / small populations (ASJ, FIN, MID, AMI, "remaining") are excluded, as ClinGen recommends.
POPMAX_POPULATIONS = ("AFR", "AMR", "EAS", "NFE", "SAS")

# gnomAD v4.1 allele numbers per population (e = exomes, g = genomes), taken as 1 / the smallest non-zero AF the VEP
# cache reports. VEP gives frequencies only, so allele counts and the filtering allele frequency are estimated from
# these (see vcf_reader.faf95). Sites with lower coverage have a smaller AN, which makes the estimate slightly high.
GNOMAD_AN = {
    ("e", "AFR"): 33478, ("e", "AMR"): 44723, ("e", "EAS"): 39698, ("e", "NFE"): 1111975, ("e", "SAS"): 86282,
    ("g", "AFR"): 41597, ("g", "AMR"): 15314, ("g", "EAS"): 5208, ("g", "NFE"): 68073, ("g", "SAS"): 4838,
}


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
    # PM2_Supporting (ClinGen SVI 2020 downgrade): absent, or rarer than these popmax AFs.
    # The SVI's 0.0001 was set on gnomAD v2 (~250k alleles); gnomAD v4 has ~6x more, so a variant at 0.0001 is
    # seen in ~160 alleles and is no longer "extremely rare". Recessive genes keep 0.0001 (healthy carriers of
    # pathogenic alleles are common enough to reach it); dominant, mixed and unknown use 0.00001. On the ClinVar
    # validation set this raised benign sensitivity from 51% to 63% with unchanged pathogenic sensitivity.
    pm2_af: float = 0.00001
    pm2_af_recessive: float = 0.0001

    # --- PM4 / BP3: in-frame indels in tandem repeats (ACMG 2015: PM4 only in non-repeat regions) ---
    # A perfect tandem repeat of a 1-6 bp unit, >= 4 copies and >= 12 bp, overlapping the indel. In validation
    # such indels were mostly benign (22 B/LB vs 2 P/LP for 1-3 bp units with >= 4 copies).
    repeat_max_unit: int = 6
    repeat_min_copies: int = 4
    repeat_min_bp: int = 12

    # --- PP3 / BP4 from REVEL (Pejaver et al. 2022, AJHG 109:2163) ---
    revel_pp3_strong: float = 0.932
    revel_pp3_moderate: float = 0.773
    revel_pp3_supporting: float = 0.644
    revel_bp4_supporting: float = 0.290
    revel_bp4_moderate: float = 0.183
    revel_bp4_strong: float = 0.016

    # --- PP3 / BP4 from AlphaMissense (Bergquist et al. 2025, Genet Med 27:101402, Table 1). BP4 never reaches
    # Strong (-1 disables it); the +3/-3 point intervals are used as Moderate, as for REVEL. ---
    am_pp3_strong: float = 0.990
    am_pp3_moderate: float = 0.906
    am_pp3_supporting: float = 0.792
    am_bp4_supporting: float = 0.169
    am_bp4_moderate: float = 0.099
    am_bp4_strong: float = -1.0
    # which missense predictor gives PP3/BP4: "revel" (default), "alphamissense", or "revel_am" (REVEL, and
    # AlphaMissense only where REVEL has no score). ClinGen asks for one tool chosen in advance, not the best of two.
    missense_predictor: str = "revel"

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

    # --- PM5_Strong: at least this many OTHER different amino-acid changes at the residue are P/LP in ClinVar
    # (the upgrade used by the ClinGen RASopathy, SCN and BRCA1/2 panels; 0 disables it). In a gene with a ClinGen
    # VCEP specification the upgrade is made only if the panel allows PM5 at Strong. ---
    pm5_strong_min_changes: int = 2

    # --- PP2: missense variant in a gene where missense variation is rarely benign and often pathogenic. Derived
    # from ClinVar (>= 1 star, the variant itself left out): >= `pp2_min_pathogenic` P/LP missense variants and at
    # most `pp2_max_benign_fraction` of the gene's classified missense variants B/LB. Genes with a VCEP
    # specification get PP2 only where the panel allows it (most do not). 0 disables it. ---
    pp2_min_pathogenic: int = 20
    pp2_max_benign_fraction: float = 0.10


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


# Genes whose coding tandem repeats have a known function: in-frame expansions of them cause disease (polyalanine:
# PHOX2B congenital central hypoventilation, ARX, HOXD13, HOXA13, FOXL2, ZIC2, SOX3, RUNX2, PABPN1; polyglutamine:
# HTT, ATXN1/2/3/7, CACNA1A, TBP, AR, ATN1). ACMG limits BP3 to repeats "without a known function", so in these
# genes the repeat check is not applied: PM4 stays and BP3 is never given.
FUNCTIONAL_REPEAT_GENES = frozenset({
    "PHOX2B", "ARX", "HOXD13", "HOXA13", "FOXL2", "ZIC2", "SOX3", "RUNX2", "PABPN1",
    "HTT", "ATXN1", "ATXN2", "ATXN3", "ATXN7", "CACNA1A", "TBP", "AR", "ATN1",
})

DEFAULT_THRESHOLDS = Thresholds()

# Tavtigian 2020 point ranges for the final 5-tier classification
CLASS_POINTS = (
    (10, "Pathogenic"),
    (6, "Likely pathogenic"),
    (0, "Uncertain significance"),
    (-6, "Likely benign"),
)
BENIGN = "Benign"
