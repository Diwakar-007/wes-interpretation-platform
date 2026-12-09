from conftest import make_variant

from wesinterp.acmg import classify_variant
from wesinterp.acmg.classifier import clinvar_concordance, points_to_class
from wesinterp.clinvar_index import parse_missense, review_stars, truncating_kind
from wesinterp.models import Evidence


def test_point_boundaries():
    assert points_to_class(10, []) == "Pathogenic"
    assert points_to_class(6, []) == "Likely pathogenic"
    assert points_to_class(5, []) == "Uncertain significance"
    assert points_to_class(0, []) == "Uncertain significance"
    assert points_to_class(-1, []) == "Likely benign"
    assert points_to_class(-6, []) == "Likely benign"
    assert points_to_class(-7, []) == "Benign"


def test_ba1_overrides_pathogenic_evidence():
    ev = [Evidence("PVS1", "VeryStrong", ""), Evidence("BA1", "StandAlone", "")]
    assert points_to_class(8, ev) == "Benign"


def test_rare_nonsense_in_intolerant_gene_is_likely_pathogenic(ctx):
    # PVS1 (8) + PM2_Supporting (1) = 9 -> Likely pathogenic
    r = classify_variant(make_variant(consequence=["stop_gained"], hgvsp="p.Arg100Ter"), ctx)
    assert r.criteria == "PVS1;PM2_Supporting"
    assert r.points == 9 and r.classification == "Likely pathogenic"


def test_ps1_plus_strong_revel_plus_absent_is_pathogenic(ctx):
    # PS1 (4) + PM2_Supporting (1) + PP3_Strong (4) = 9 -> Likely pathogenic
    r = classify_variant(make_variant(hgvsp="p.Arg100Trp", revel=0.95), ctx)
    assert r.points == 9 and r.classification == "Likely pathogenic"


def test_common_damaging_missense_is_benign(ctx):
    # like MTHFR p.Ala222Val: REVEL says damaging, but 30% allele frequency -> BA1 wins
    r = classify_variant(make_variant(hgvsp="p.Ala222Val", revel=0.84, popmax_af=0.32), ctx)
    assert "BA1" in r.criteria and "PP3_Moderate" in r.criteria
    assert r.classification == "Benign"


def test_clinvar_discordance_flag():
    v = make_variant(clinvar_sig="Pathogenic", clinvar_review="criteria_provided&_multiple_submitters&_no_conflicts")
    assert clinvar_concordance(v, "Likely pathogenic") == "concordant"
    assert clinvar_concordance(v, "Likely benign") == "discordant"
    one_star = make_variant(clinvar_sig="Pathogenic", clinvar_review="criteria_provided&_single_submitter")
    assert clinvar_concordance(one_star, "Benign") == ""


def test_review_stars():
    assert review_stars("practice guideline") == 4
    assert review_stars("reviewed_by_expert_panel") == 3
    assert review_stars("criteria provided, multiple submitters, no conflicts") == 2
    assert review_stars("criteria provided, single submitter") == 1
    assert review_stars("no assertion criteria provided") == 0


def test_parse_missense():
    assert parse_missense("p.Leu858Arg") == ("Leu", 858, "Arg")
    assert parse_missense("p.Arg100Ter") is None     # nonsense, not missense
    assert parse_missense("p.Phe508del") is None
    assert parse_missense("p.Val276=") is None


def test_truncating_kind_from_clinvar_names():
    assert truncating_kind('c.1687C>T', 'p.Gln563Ter') == 'nonsense'
    assert truncating_kind('c.68_69del', 'p.Glu23fs') == 'frameshift'
    assert truncating_kind('c.4185+1G>A', None) == 'splice'
    assert truncating_kind('c.4186-2A>G', None) == 'splice'
    assert truncating_kind('c.4185+5G>A', None) is None        # not canonical
    assert truncating_kind('c.4185+12G>A', None) is None
    assert truncating_kind('c.181T>G', 'p.Cys61Gly') is None
    assert truncating_kind('c.5563T>C', 'p.Ter1855Glnext') is None   # stop-loss


def test_expert_panel_classification_is_reused_engine_call_kept(ctx):
    # CFTR p.Phe508del: in-frame, common in carriers; the engine alone reaches only VUS
    v = make_variant(gene="CFTR", consequence=["inframe_deletion"], hgvsp="p.Phe508del", popmax_af=0.005,
                     clinvar_sig="Pathogenic", clinvar_review="practice_guideline")
    r = classify_variant(v, ctx)
    assert r.classification == "Pathogenic" and r.engine_classification == "Uncertain significance"
    assert "practice guideline" in r.classification_basis
    assert r.clinvar_concordance == "discordant"          # still flagged: the engine disagrees


def test_expert_classification_not_reused_on_noncoding_overlap(ctx):
    v = make_variant(gene="CFTR-AS1", biotype="lncRNA", consequence=["intron_variant"],
                     clinvar_sig="Pathogenic", clinvar_review="practice_guideline")
    assert classify_variant(v, ctx).classification_basis == "ACMG criteria"


def test_single_submitter_clinvar_is_not_reused(ctx):
    v = make_variant(clinvar_sig="Benign", clinvar_review="criteria_provided,_single_submitter")
    r = classify_variant(v, ctx)
    assert r.classification == r.engine_classification and r.classification_basis == "ACMG criteria"


def test_conflicting_expert_entry_not_reused(ctx):
    v = make_variant(clinvar_sig="Conflicting_classifications_of_pathogenicity",
                     clinvar_review="reviewed_by_expert_panel")
    assert classify_variant(v, ctx).classification_basis == "ACMG criteria"
