import dataclasses

import pytest
from conftest import make_variant

from wesinterp.acmg import criteria as c
from wesinterp.acmg.vcep import MissenseRule
from wesinterp.resources import ClinVarProteinRecord


# ---------------- PVS1
def test_pvs1_stop_gained_in_intolerant_gene_is_very_strong(ctx):
    e = c.pvs1(make_variant(consequence=["stop_gained"]), ctx)
    assert e.code == "PVS1" and e.strength == "VeryStrong" and e.points == 8


def test_pvs1_not_applied_in_lof_tolerant_gene(ctx):
    assert c.pvs1(make_variant(gene="TOLERANT", consequence=["stop_gained"]), ctx) is None


def test_pvs1_not_applied_when_gene_constraint_unknown(ctx):
    assert c.pvs1(make_variant(gene="UNKNOWN", consequence=["frameshift_variant"]), ctx) is None


def test_pvs1_last_exon_truncation_downgraded_to_moderate(ctx):
    e = c.pvs1(make_variant(consequence=["frameshift_variant"], exon="10/10"), ctx)
    assert e.strength == "Moderate" and e.label == "PVS1_Moderate"


def test_pvs1_splice_donor_in_last_exon_stays_very_strong(ctx):
    e = c.pvs1(make_variant(consequence=["splice_donor_variant"], exon="10/10"), ctx)
    assert e.strength == "VeryStrong"


def test_pvs1_start_lost_is_moderate(ctx):
    assert c.pvs1(make_variant(consequence=["start_lost"]), ctx).strength == "Moderate"


def test_pvs1_missense_not_applied(ctx):
    assert c.pvs1(make_variant(), ctx) is None


def test_pvs1_recessive_gene_via_clingen_despite_high_loeuf(ctx):
    # CFTR-like: LoF tolerant in carriers (high LOEUF), but ClinGen curates it as AR loss of function
    ctx.loeuf["RECESSIVE"] = 1.15
    ctx.clingen_hi["RECESSIVE"] = "30"
    e = c.pvs1(make_variant(gene="RECESSIVE", consequence=["stop_gained"]), ctx)
    assert e.strength == "VeryStrong" and "recessive" in e.reason


def test_pvs1_haploinsufficient_gene_via_clingen(ctx):
    ctx.clingen_hi["HI3"] = "3"
    assert c.pvs1(make_variant(gene="HI3", consequence=["frameshift_variant"]), ctx).code == "PVS1"


def test_pvs1_clingen_dosage_unlikely_is_not_evidence(ctx):
    ctx.clingen_hi["TOLERANT"] = "40"
    assert c.pvs1(make_variant(gene="TOLERANT", consequence=["stop_gained"]), ctx) is None


def test_pvs1_via_clinvar_truncating_variants_leaves_the_variant_itself_out(ctx):
    v = make_variant(gene="TOLERANT", consequence=["stop_gained"])
    others = {"chr1-1-A-T", "chr1-2-A-T"}
    ctx.clinvar_lof["TOLERANT"] = others | {v.key}      # 3 records, but one is the variant itself
    assert c.pvs1(v, ctx) is None
    ctx.clinvar_lof["TOLERANT"] = others | {"chr1-3-A-T"}
    assert "3 pathogenic truncating" in c.pvs1(v, ctx).reason


def test_pvs1_canonical_splice_indel_still_applies(ctx):
    for hgvsc in ("ENST1:c.1018+1G>A", "c.1018+2_1018+5del", "c.100-2A>G", "c.99_100+3del"):
        v = make_variant(consequence=["splice_donor_variant"], hgvsc=hgvsc)
        assert c.pvs1(v, ctx).strength == "VeryStrong", hgvsc


def test_pvs1_not_applied_when_shifted_indel_spares_canonical_site(ctx):
    # Real HG002 calls: VEP flags splice_donor at the left-aligned position; the 3'-shifted HGVS
    # shows the deletion starts at +4 / +6, so the GT dinucleotide is intact.
    for hgvsc in ("ENST1:c.1018+4_1018+7del", "c.1097+6_1097+11del", "c.200-12_200-3del"):
        v = make_variant(consequence=["splice_donor_variant", "intron_variant"], hgvsc=hgvsc)
        assert c.pvs1(v, ctx) is None, hgvsc


def test_pvs1_still_applies_to_utr_intron_canonical_splice(ctx):
    # GJB2 c.-22-2A>C-like: expert-panel pathogenic, so 5'UTR intron splice sites keep PVS1
    v = make_variant(consequence=["splice_acceptor_variant"], hgvsc="c.-22-2A>C")
    assert c.pvs1(v, ctx).strength == "VeryStrong"


def test_pvs1_exonic_shifted_deletion_over_start_codon_is_start_loss(ctx):
    # Real HG002 call (H6PD): VEP says splice_acceptor at the left-aligned position, HGVS c.-7_1del is exonic
    v = make_variant(consequence=["splice_acceptor_variant", "5_prime_UTR_variant", "intron_variant"], hgvsc="c.-7_1del")
    assert c.pvs1(v, ctx).strength == "Moderate"
    # exonic frameshift next to a splice site (MLH1 c.210_213del-like): still a null variant
    v = make_variant(consequence=["splice_acceptor_variant", "coding_sequence_variant"], hgvsc="c.210_213del")
    assert c.pvs1(v, ctx).strength == "VeryStrong"


def test_pvs1_start_codon_deletion_with_frameshift_is_moderate(ctx):
    v = make_variant(consequence=["frameshift_variant", "start_lost"], hgvsc="c.-7_1del")
    assert c.pvs1(v, ctx).strength == "Moderate"


# ---------------- PS1 / PM5
def test_ps1_same_amino_acid_change_different_nucleotide(ctx):
    e = c.ps1_pm5(make_variant(hgvsp="p.Arg100Trp"), ctx)
    assert e.code == "PS1" and e.points == 4


def test_ps1_not_applied_to_the_same_genomic_variant(ctx):
    # the query IS the ClinVar variant -> not PS1 (that would be circular)
    assert c.ps1_pm5(make_variant(pos=999, ref="G", alt="A", hgvsp="p.Arg100Trp"), ctx) is None


def test_pm5_different_change_same_residue(ctx):
    e = c.ps1_pm5(make_variant(hgvsp="p.Gly200Val"), ctx)
    assert e.code == "PM5" and e.points == 2


def test_ps1_pm5_need_missense(ctx):
    assert c.ps1_pm5(make_variant(consequence=["synonymous_variant"], hgvsp="p.Arg100="), ctx) is None


def _add_gly200arg(ctx):
    ctx.clinvar_protein["GENE1"][200].append(
        ClinVarProteinRecord("GENE1", "Gly", 200, "Arg", "chr1", 2001, "G", "C", "Pathogenic", 2, "333"))


def test_pm5_strong_with_two_other_pathogenic_changes(ctx):
    _add_gly200arg(ctx)
    e = c.ps1_pm5(make_variant(hgvsp="p.Gly200Val"), ctx)
    assert e.label == "PM5_Strong" and e.points == 4 and "p.Gly200Arg" in e.reason
    # the variant's own record is not counted: Gly200Arg itself has only Gly200Asp beside it
    e = c.ps1_pm5(make_variant(pos=2001, ref="G", alt="C", hgvsp="p.Gly200Arg"), ctx)
    assert e.label == "PM5"


def test_pm5_strong_follows_vcep(ctx):
    _add_gly200arg(ctx)
    ctx.vcep_missense["GENE1"] = MissenseRule("GENE1", "GN000 v1", frozenset({"Moderate", "Supporting"}), None)
    assert c.ps1_pm5(make_variant(hgvsp="p.Gly200Val"), ctx).label == "PM5"
    ctx.vcep_missense["GENE1"] = MissenseRule("GENE1", "GN000 v1", frozenset({"Strong", "Moderate"}), None)
    assert c.ps1_pm5(make_variant(hgvsp="p.Gly200Val"), ctx).label == "PM5_Strong"
    ctx.thresholds = dataclasses.replace(ctx.thresholds, pm5_strong_min_changes=0)     # upgrade switched off
    assert c.ps1_pm5(make_variant(hgvsp="p.Gly200Val"), ctx).label == "PM5"


# ---------------- PP2
def test_pp2_gene_with_mostly_pathogenic_missense(ctx):
    ctx.thresholds = dataclasses.replace(ctx.thresholds, pp2_min_pathogenic=2)
    ctx.clinvar_benign_missense = {}
    e = c.pp2(make_variant(), ctx)                                   # 2 P/LP, 0 B/LB in GENE1
    assert e.label == "PP2" and e.points == 1
    assert c.pp2(make_variant(pos=999, ref="G", alt="A"), ctx) is None   # leaves itself out: only 1 other P/LP
    assert c.pp2(make_variant(consequence=["synonymous_variant"]), ctx) is None
    assert c.pp2(make_variant(gene="TOLERANT"), ctx) is None


def test_pp2_not_applied_with_benign_missense_or_without_benign_index(ctx):
    ctx.thresholds = dataclasses.replace(ctx.thresholds, pp2_min_pathogenic=2)
    assert c.pp2(make_variant(), ctx) is None                        # benign index not loaded
    ctx.clinvar_benign_missense = {"GENE1": {150: {"chr1-1500-A-G"}}}
    assert c.pp2(make_variant(), ctx) is None                        # 1 of 3 benign > 10%


def test_pp2_follows_vcep(ctx):
    ctx.thresholds = dataclasses.replace(ctx.thresholds, pp2_min_pathogenic=2)
    ctx.clinvar_benign_missense = {}
    ctx.vcep_missense["GENE1"] = MissenseRule("GENE1", "GN000 v1", None, frozenset())       # not applicable
    assert c.pp2(make_variant(), ctx) is None
    ctx.vcep_missense["GENE1"] = MissenseRule("GENE1", "GN000 v1", None, frozenset({"Supporting"}))
    assert c.pp2(make_variant(), ctx).label == "PP2"


def test_vcep_missense_table_loads():
    from wesinterp.acmg.vcep import VCEP_MISSENSE_RULES
    assert VCEP_MISSENSE_RULES["MYH7"].pp2 == frozenset()            # cardiomyopathy VCEP: PP2 not applicable
    assert "Strong" in VCEP_MISSENSE_RULES["PTPN11"].pm5             # RASopathy VCEP allows PM5_Strong
    assert VCEP_MISSENSE_RULES["PTEN"].pp2 == frozenset({"Supporting"})


# ---------------- frequency: PM2 / BS1 / BA1
def test_pm2_supporting_when_absent(ctx):
    e = c.pm2(make_variant(popmax_af=None), ctx)
    assert e.label == "PM2_Supporting" and e.points == 1


def test_pm2_not_applied_when_common(ctx):
    assert c.pm2(make_variant(popmax_af=0.001), ctx) is None


def test_pm2_threshold_depends_on_inheritance(ctx):
    ctx.gene_modes = {"RECGENE": {"AR"}, "DOMGENE": {"AD"}, "MIXED": {"AD", "AR"}}
    assert c.pm2(make_variant(gene="RECGENE", popmax_af=5e-5), ctx) is not None    # carriers: < 0.0001 is rare
    assert c.pm2(make_variant(gene="RECGENE", popmax_af=2e-4), ctx) is None
    for gene in ("DOMGENE", "MIXED", "UNKNOWN"):
        assert c.pm2(make_variant(gene=gene, popmax_af=5e-5), ctx) is None        # ~80 gnomAD v4 alleles
        assert c.pm2(make_variant(gene=gene, popmax_af=5e-6), ctx) is not None


def test_ba1_above_5_percent(ctx):
    assert c.ba1(make_variant(popmax_af=0.30), ctx).code == "BA1"
    assert c.ba1(make_variant(popmax_af=0.04), ctx) is None


def test_bs1_between_1_and_5_percent(ctx):
    assert c.bs1(make_variant(popmax_af=0.02), ctx).points == -4
    assert c.bs1(make_variant(popmax_af=0.30), ctx) is None   # BA1 territory, not double counted
    assert c.bs1(make_variant(popmax_af=0.005), ctx) is None


# ---------------- PP3 / BP4 (REVEL, Pejaver 2022)
def test_pp3_strengths(ctx):
    assert c.pp3_bp4(make_variant(revel=0.95), ctx).label == "PP3_Strong"
    assert c.pp3_bp4(make_variant(revel=0.80), ctx).label == "PP3_Moderate"
    assert c.pp3_bp4(make_variant(revel=0.70), ctx).label == "PP3"


def test_bp4_strengths(ctx):
    assert c.pp3_bp4(make_variant(revel=0.25), ctx).label == "BP4"
    assert c.pp3_bp4(make_variant(revel=0.10), ctx).label == "BP4_Moderate"
    assert c.pp3_bp4(make_variant(revel=0.01), ctx).label == "BP4_Strong"


def test_revel_indeterminate_range_gives_nothing(ctx):
    assert c.pp3_bp4(make_variant(revel=0.5), ctx) is None


def test_missense_predictor_choice(ctx):
    import dataclasses
    v = make_variant(revel=0.5, am_score=0.995)
    assert c.pp3_bp4(v, ctx) is None                                       # default: REVEL only
    ctx.thresholds = dataclasses.replace(ctx.thresholds, missense_predictor="alphamissense")
    assert c.pp3_bp4(v, ctx).label == "PP3_Strong"
    assert c.pp3_bp4(make_variant(am_score=0.95), ctx).label == "PP3_Moderate"
    assert c.pp3_bp4(make_variant(am_score=0.80), ctx).label == "PP3"
    assert c.pp3_bp4(make_variant(am_score=0.05), ctx).label == "BP4_Moderate"   # never BP4_Strong
    assert c.pp3_bp4(make_variant(am_score=0.15), ctx).label == "BP4"
    assert c.pp3_bp4(make_variant(am_score=0.5), ctx) is None
    ctx.thresholds = dataclasses.replace(ctx.thresholds, missense_predictor="revel_am")
    assert c.pp3_bp4(v, ctx) is None                                       # REVEL scored: AM not consulted
    assert c.pp3_bp4(make_variant(revel=None, am_score=0.995), ctx).label == "PP3_Strong"


# ---------------- PM4 / BP7
def test_pm4_inframe_deletion(ctx):
    assert c.pm4(make_variant(consequence=["inframe_deletion"]), ctx).points == 2
    assert c.bp3(make_variant(consequence=["inframe_deletion"]), ctx) is None        # repeat not checked


def test_pm4_bp3_tandem_repeat(ctx):
    in_rep = make_variant(consequence=["inframe_deletion"], repeat="(GCC)x9")
    assert c.pm4(in_rep, ctx) is None
    assert c.bp3(in_rep, ctx).points == -1
    unique = make_variant(consequence=["inframe_insertion"], repeat="")
    assert c.pm4(unique, ctx).points == 2 and "not in a tandem repeat" in c.pm4(unique, ctx).reason
    assert c.bp3(unique, ctx) is None
    # genes whose coding repeats cause disease when expanded: repeat check not applied
    arx = make_variant(gene="ARX", consequence=["inframe_insertion"], repeat="(GCG)x16")
    assert c.pm4(arx, ctx).points == 2 and "expansions cause disease" in c.pm4(arx, ctx).reason
    assert c.bp3(arx, ctx) is None
    # stop-loss keeps PM4 whatever the repeat context; null variants get neither
    assert c.pm4(make_variant(consequence=["stop_lost"], repeat="(A)x12"), ctx).points == 2
    assert c.bp3(make_variant(consequence=["frameshift_variant", "inframe_deletion"], repeat="(A)x12"), ctx) is None


def test_find_tract():
    from wesinterp.repeats import find_tract
    flank_l, flank_r = "TTGACTGATCGTAC", "TGATCGTTAGCAT"
    rep = flank_l + "CAG" * 6 + flank_r
    a = len(flank_l) + 6                                   # delete the 3rd CAG
    assert find_tract(rep, a, a + 3) == ("CAG", 6)
    # the same 3 bp deleted from unique sequence
    uniq = flank_l + "CAGTCAAGGCTA" + flank_r
    assert find_tract(uniq, len(flank_l), len(flank_l) + 3) is None
    # three copies are not enough
    short = flank_l + "CAG" * 3 + flank_r
    assert find_tract(short, len(flank_l), len(flank_l) + 3) is None
    # insertion: must be made of the repeat unit
    gcc = flank_l + "GCC" * 5 + flank_r
    assert find_tract(gcc, len(flank_l) + 3, len(flank_l) + 3, inserted="GCCGCC") is not None
    assert find_tract(gcc, len(flank_l) + 3, len(flank_l) + 3, inserted="TTA") is None
    # composite tract (FOXG1-like CCG/CAG): a deletion spanning both halves is still in a repeat
    comp = flank_l + "CCG" * 4 + "CAG" * 4 + flank_r
    assert find_tract(comp, len(flank_l), len(flank_l) + 24) is not None
    # homopolymer
    poly = flank_l + "A" * 14 + flank_r
    assert find_tract(poly, len(flank_l) + 2, len(flank_l) + 5) == ("A", 14)


def test_annotate_repeats_vcf_coordinates(tmp_path):
    """VCF-style records (anchor base + indel) against a real indexed FASTA."""
    pysam = pytest.importorskip("pysam")
    from wesinterp.repeats import annotate_repeats
    left = "ACGTTGCATGCTAGCTAGGATCCATGACTGATCGTAC"          # 37 bp, no repeats
    seq = left + "CAG" * 7 + "TTGACCATGGTACGATCGATGCTAGTCAGT"
    fa = tmp_path / "ref.fa"
    fa.write_text(">chrT\n" + seq + "\n")
    pysam.faidx(str(fa))
    anchor = len(left)                                       # 1-based position of the last base of `left`
    dele = make_variant(chrom="chrT", pos=anchor, ref="C" + "CAG", alt="C", consequence=["inframe_deletion"])
    ins = make_variant(chrom="chrT", pos=anchor, ref="C", alt="C" + "CAGCAG", consequence=["inframe_insertion"])
    # a deletion in the unique 3' flank
    p = len(left) + 21 + 4                                   # inside "TTGACCATGG..."
    uniq = make_variant(chrom="chrT", pos=p, ref=seq[p - 1:p + 3], alt=seq[p - 1], consequence=["inframe_deletion"])
    miss = make_variant(chrom="chrT", pos=5)
    out = annotate_repeats([dele, ins, uniq, miss], str(fa))
    assert out[0].repeat == "(CAG)x7"
    assert out[1].repeat == "(CAG)x7"
    assert out[2].repeat == ""
    assert out[3].repeat is None                             # not an in-frame indel: not checked


def test_bp7_synonymous_outside_splice_region(ctx):
    assert c.bp7(make_variant(consequence=["synonymous_variant"]), ctx).points == -1
    assert c.bp7(make_variant(consequence=["synonymous_variant", "splice_region_variant"]), ctx) is None


# ---------------- PVS1 at UTR splice sites
def test_pvs1_utr_only_splice_deletion_is_moderate(ctx):
    # NPRL3 c.-67-2_-38del: removes a 5'UTR acceptor plus UTR sequence, no coding change
    v = make_variant(ref="AGAGGAGGACGGAGCCGGAGGCGGAGGGGGCCT", alt="A", hgvsc="NM_1:c.-67-2_-38del",
                     consequence=["splice_acceptor_variant", "5_prime_UTR_variant"])
    assert c.pvs1(v, ctx).strength == "Moderate"


def test_pvs1_utr_splice_snv_stays_very_strong(ctx):
    # GJB2 c.-22-2A>C: expert-panel pathogenic
    v = make_variant(hgvsc="NM_1:c.-22-2A>C", consequence=["splice_acceptor_variant"])
    assert c.pvs1(v, ctx).strength == "VeryStrong"


# ---------------- PM1 hotspot
def _hotspot_ctx(ctx, residues, benign=None):
    from wesinterp.resources import ClinVarProteinRecord
    for i, q in enumerate(residues):
        ctx.clinvar_protein.setdefault("GENE1", {}).setdefault(q, []).append(
            ClinVarProteinRecord("GENE1", "Ala", q, "Val", "chr1", 5000 + i, "C", "T", "Pathogenic", 2, str(i)))
    ctx.clinvar_benign_missense = {"GENE1": benign or {}}
    return ctx


def test_pm1_hotspot(ctx):
    _hotspot_ctx(ctx, [96, 98, 101, 104])
    e = c.pm1(make_variant(), ctx)                      # p.Arg100Trp
    assert e.label == "PM1" and e.points == 2


def test_pm1_not_applied_with_benign_missense_in_window(ctx):
    _hotspot_ctx(ctx, [96, 98, 101, 104], benign={103: {"chr1-7000-G-A"}})
    assert c.pm1(make_variant(), ctx) is None


def test_pm1_needs_enough_other_residues(ctx):
    _hotspot_ctx(ctx, [98, 101, 104])                   # own residue 100 does not count
    assert c.pm1(make_variant(), ctx) is None


def test_pm1_disabled_without_benign_index(ctx):
    for q in (96, 98, 101, 104):
        ctx.clinvar_protein.setdefault("GENE1", {}).setdefault(q, [])
    assert c.pm1(make_variant(), ctx) is None


# ---------------- SpliceAI (Walker 2023)
def test_spliceai_pp3_for_intronic_variant(ctx):
    v = make_variant(consequence=["intron_variant"], hgvsp="", spliceai=0.45, spliceai_note="acceptor gain 0.45 at -12 bp")
    e = c.pp3_bp4(v, ctx)
    assert e.label == "PP3" and "acceptor gain" in e.reason


def test_spliceai_bp4_for_intronic_low_score(ctx):
    v = make_variant(consequence=["intron_variant"], hgvsp="", spliceai=0.02)
    assert c.pp3_bp4(v, ctx).label == "BP4"


def test_spliceai_no_bp4_at_near_splice_positions(ctx):
    for csq in (["splice_donor_5th_base_variant", "intron_variant"],
                ["splice_polypyrimidine_tract_variant", "splice_region_variant", "intron_variant"]):
        assert c.pp3_bp4(make_variant(consequence=csq, hgvsp="", spliceai=0.03), ctx) is None
    # a high score still gives PP3 there
    v = make_variant(consequence=["splice_donor_5th_base_variant", "intron_variant"], hgvsp="", spliceai=0.5)
    assert c.pp3_bp4(v, ctx).label == "PP3"
    # plain splice_region (e.g. +7/+8) keeps BP4
    v = make_variant(consequence=["splice_region_variant", "intron_variant"], hgvsp="", spliceai=0.03)
    assert c.pp3_bp4(v, ctx).label == "BP4"


def test_spliceai_no_bp4_for_utr_or_unscored(ctx):
    assert c.pp3_bp4(make_variant(consequence=["5_prime_UTR_variant"], hgvsp="", spliceai=0.0), ctx) is None
    assert c.pp3_bp4(make_variant(consequence=["intron_variant"], hgvsp=""), ctx) is None


def test_missense_benign_revel_but_splice_effect(ctx):
    v = make_variant(revel=0.05, spliceai=0.6)
    assert c.pp3_bp4(v, ctx).label == "PP3"          # splicing PP3 wins over REVEL BP4
    v = make_variant(revel=0.05, spliceai=0.15)
    assert c.pp3_bp4(v, ctx) is None                 # grey zone: splice impact not excluded, no BP4
    v = make_variant(revel=0.05, spliceai=0.01)
    assert c.pp3_bp4(v, ctx).code == "BP4"


def test_missense_strong_revel_kept_over_splice(ctx):
    assert c.pp3_bp4(make_variant(revel=0.95, spliceai=0.5), ctx).strength == "Strong"


def test_bp7_uses_spliceai(ctx):
    syn = dict(consequence=["synonymous_variant", "splice_region_variant"], hgvsp="p.Leu10=")
    assert c.bp7(make_variant(**syn, spliceai=0.03), ctx).label == "BP7"
    assert c.bp7(make_variant(**syn, spliceai=0.3), ctx) is None
    assert c.pp3_bp4(make_variant(**syn, spliceai=0.3), ctx).label == "PP3"


def test_spliceai_info_parsing():
    from wesinterp.spliceai import parse_info
    got = parse_info("X=1;SpliceAI=A|GENE1|0.00|0.91|0.00|0.02|-2|-1|34|5,A|GENE2|0.10|0.00|0.00|0.00|3|0|0|0")
    assert got["GENE1"] == (0.91, "acceptor loss 0.91 at -1 bp")
    assert got["GENE2"][0] == 0.10


# ---------------- BA1 exception list
def test_ba1_exception_list_skips_ba1_and_bs1(ctx):
    hfe = make_variant(gene="HFE", hgvsc="NM_000410.4:c.845G>A", popmax_af=0.07)
    assert c.ba1(hfe, ctx) is None and c.bs1(hfe, ctx) is None
    acad9 = make_variant(gene="ACAD9", hgvsc="NM_014049.5:c.-44_-41dupTAAG", popmax_af=0.12)
    assert c.ba1(acad9, ctx) is None
    other = make_variant(gene="HFE", hgvsc="NM_000410.4:c.100G>A", popmax_af=0.07)
    assert c.ba1(other, ctx) is not None
