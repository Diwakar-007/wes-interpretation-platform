import math

import pytest
from conftest import make_variant

from wesinterp.acmg import Context
from wesinterp.acmg import criteria as c
from wesinterp.acmg.vcep import VCEP_RULES
from wesinterp.vcf_reader import faf95, gnomad_counts


def test_table_loads_and_is_consistent():
    assert len(VCEP_RULES) >= 90
    assert VCEP_RULES["TP53"].spec == "GN009"
    for r in VCEP_RULES.values():
        assert r.ba1 is None or r.bs1 is None or r.ba1 > r.bs1, r.gene
        assert r.bs1_supporting is None or r.bs1_supporting < r.bs1, r.gene
        assert r.pm2 in ("", "absent", "ac1") or float(r.pm2) < r.bs1, r.gene
        assert r.pm2_af in ("popmax", "total") and r.pm2_strength in ("Supporting", "Moderate")


def test_filtering_allele_frequency():
    assert faf95(0, 1000) == 0
    assert math.isclose(faf95(1, 100_000), 0.05129 / 100_000, rel_tol=1e-3)     # -ln(0.95)
    assert math.isclose(faf95(10, 1000), 5.4254 / 1000, rel_tol=1e-3)          # chi2(0.05, 20) / 2
    # the large-count approximation joins the exact bound smoothly
    assert math.isclose(faf95(50, 1000), faf95(51, 1000) * 50 / 51, rel_tol=0.01)


def test_gnomad_counts_from_vep_frequencies():
    faf, ac = gnomad_counts({"gnomADe_NFE_AF": str(1 / 1111975), "gnomADe_AFR_AF": "0", "gnomADg_EAS_AF": "0"})
    assert ac == 1 and faf < 1e-7
    faf, ac = gnomad_counts({"gnomADg_SAS_AF": "0.0004134"})        # 2 alleles in ~4,800
    assert ac == 2 and faf < 0.0001
    assert gnomad_counts({}) == (None, None)


@pytest.fixture
def vctx() -> Context:
    return Context()


def test_vcep_ba1_and_bs1_use_gene_cut_offs(vctx):
    # RASopathy VCEP: BA1 >= 0.05%, BS1 >= 0.025% (the generic rules would give nothing below 0.1%)
    assert c.ba1(make_variant(gene="PTPN11", popmax_af=0.001, popmax_faf=0.0006), vctx).code == "BA1"
    e = c.bs1(make_variant(gene="PTPN11", popmax_af=0.0004, popmax_faf=0.0003), vctx)
    assert e.strength == "Strong" and "GN043" in e.reason
    assert c.bs1(make_variant(gene="PTPN11", popmax_af=0.001, popmax_faf=0.0006), vctx) is None   # BA1 instead
    # the filtering AF decides: one allele in a small population is not BS1
    assert c.bs1(make_variant(gene="PTPN11", popmax_af=0.0004, popmax_faf=0.00001), vctx) is None
    # HHT VCEP (ACVRL1): BS1_Supporting between 0.08% and 0.2%
    assert c.bs1(make_variant(gene="ACVRL1", popmax_af=0.0015, popmax_faf=0.001), vctx).strength == "Supporting"
    # BRCA1: BS1_Supporting left out (set on gnomAD's non-cancer subset)
    assert c.bs1(make_variant(gene="BRCA1", popmax_af=1e-4, popmax_faf=5e-5), vctx) is None
    # ABCA4: BA1 only above 16.3%, so the generic 5% BA1 does not apply
    assert c.ba1(make_variant(gene="ABCA4", popmax_af=0.08, popmax_faf=0.07), vctx) is None
    assert c.bs1(make_variant(gene="ABCA4", popmax_af=0.08, popmax_faf=0.07), vctx).code == "BS1"


def test_vcep_pm2(vctx):
    # ENIGMA: PM2_Supporting only when absent
    assert c.pm2(make_variant(gene="BRCA1", popmax_af=None), vctx).strength == "Supporting"
    assert c.pm2(make_variant(gene="BRCA1", popmax_af=1e-6, gnomad_ac=1), vctx) is None
    # LDLR: the VCEP's 0.02% cut-off, but Supporting strength (its Moderate PM2 assumes its own capped PP3)
    assert c.pm2(make_variant(gene="LDLR", popmax_af=1e-4), vctx).points == 1
    assert c.pm2(make_variant(gene="LDLR", popmax_af=3e-4), vctx) is None
    # SCN1A: one allele allowed
    assert c.pm2(make_variant(gene="SCN1A", popmax_af=1e-6, gnomad_ac=1), vctx) is not None
    assert c.pm2(make_variant(gene="SCN1A", popmax_af=2e-6, gnomad_ac=2), vctx) is None
    # DNAH5: on the overall frequency, not the popmax
    assert c.pm2(make_variant(gene="DNAH5", popmax_af=1e-3, gnomad_af=3e-5), vctx) is not None
    # genes without a VCEP PM2 rule keep the generic one
    assert c.pm2(make_variant(gene="PTPN11", popmax_af=5e-6), vctx) is not None
    assert c.pm2(make_variant(gene="PTPN11", popmax_af=5e-5), vctx) is None


def test_generic_rules_when_disabled():
    ctx = Context(vcep={})
    assert c.ba1(make_variant(gene="PTPN11", popmax_af=0.001, popmax_faf=0.0006), ctx) is None
    assert c.pm2(make_variant(gene="BRCA1", popmax_af=1e-6), ctx) is not None
