from wesinterp import trio as T
from wesinterp.acmg.classifier import Classification
from wesinterp.models import Evidence, Variant
from wesinterp.prioritize import inheritance_fit


def call(copies, dp=30, gq=60, alt=None):
    alt = (dp // 2 if copies == 1 else dp if copies == 2 else 0) if alt is None else alt
    return T.Call(copies, dp, gq, alt)


def site(p, f, m):
    return T.TrioSite(p, f, m)


def test_parental_origin():
    het = call(1)
    assert T.inheritance(site(het, call(1), call(0)))[0] == "paternal"
    assert T.inheritance(site(het, call(0), call(1)))[0] == "maternal"
    assert T.inheritance(site(het, call(1), call(1)))[0] == "both parents"
    assert T.inheritance(site(call(2), call(1), call(1)))[0] == "both parents"


def test_de_novo_needs_confident_parents_and_clean_reads():
    het = call(1)
    assert T.inheritance(site(het, call(0), call(0)))[0] == "de novo"
    assert T.inheritance(site(het, call(0, dp=6), call(0)))[0] == "unknown"           # thin parental coverage
    assert T.inheritance(site(het, call(0, gq=10), call(0)))[0] == "unknown"          # low parental GQ
    assert T.inheritance(site(het, call(0, alt=3), call(0)))[0] == "unknown"          # alt reads in a parent
    assert T.inheritance(site(call(1, alt=3), call(0), call(0)))[0] == "unknown"      # skewed proband allele balance
    assert T.inheritance(None)[0] == "unknown"


def test_homozygous_with_one_carrier_parent_is_mendelian_error():
    label, note = T.inheritance(site(call(2), call(1), call(0)))
    assert label == "Mendelian error" and "deletion" in note


def test_male_x_comes_from_mother():
    hemi = call(2)
    assert T.inheritance(site(hemi, call(0), call(1)), "chrX", "Male")[0] == "maternal"
    assert T.inheritance(site(hemi, call(2), call(0)), "chrX", "Male")[0] == "Mendelian error"


def result(gene, key_pos, cls, evidence=None, genotype="0/1"):
    v = Variant("chr1", key_pos, "A", "G", genotype, gene, hgvsp=f"p.X{key_pos}Y")
    ev = evidence or []
    return Classification(v, list(ev), sum(e.points for e in ev), cls, engine_classification=cls)


def test_pm6_only_when_phenotype_fits():
    sites = {"chr1-100-A-G": site(call(1), call(0), call(0))}
    base = [Evidence("PM2", "Supporting", "rare"), Evidence("PP3", "Strong", "REVEL")]  # 5 points: VUS
    r = result("GENE", 100, "Uncertain significance", base)
    T.apply_trio([r], sites, "", {}, phenotype_fits=None)                  # no phenotype: no PM6
    assert r.variant.inheritance == "de novo" and r.classification == "Uncertain significance"
    T.apply_trio([r], sites, "", {}, phenotype_fits=lambda g: True)
    assert any(e.code == "PM6" for e in r.evidence) and r.classification == "Likely pathogenic"


def test_common_or_clustered_de_novo_calls_are_artifacts():
    dn = site(call(1), call(0), call(0))
    common = result("G", 100, "Benign")
    common.variant.popmax_af = 0.36
    c1, c2, lone = result("H", 5000, "Uncertain significance"), result("H", 5010, "Uncertain significance"), \
        result("H", 9000, "Uncertain significance")
    sites = {r.variant.key: dn for r in (common, c1, c2, lone)}
    T.apply_trio([common, c1, c2, lone], sites, "", {})
    assert common.variant.inheritance == "unknown" and "common in gnomAD" in common.variant.inheritance_note
    assert c1.variant.inheritance == c2.variant.inheritance == "unknown" and "cluster" in c1.variant.inheritance_note
    assert lone.variant.inheritance == "de novo"


def test_pm3_in_trans_with_pathogenic_variant_in_recessive_gene():
    sites = {"chr1-100-A-G": site(call(1), call(1), call(0)), "chr1-200-A-G": site(call(1), call(0), call(1))}
    path = result("ARG", 100, "Pathogenic", [Evidence("PVS1", "VeryStrong", "LoF"), Evidence("PM2", "Supporting", "")])
    vus = result("ARG", 200, "Uncertain significance", [Evidence("PM2", "Supporting", "")])
    T.apply_trio([path, vus], sites, "", {"ARG": {"AR"}})
    pm3 = [e for e in vus.evidence if e.code == "PM3"]
    assert pm3 and pm3[0].strength == "Moderate" and "in trans" in pm3[0].reason
    assert not any(e.code == "PM3" for e in path.evidence)               # partner is only VUS: no PM3 back
    # dominant gene or same parent: no PM3
    vus2 = result("ADG", 200, "Uncertain significance", [Evidence("PM2", "Supporting", "")])
    path2 = result("ADG", 100, "Pathogenic", [Evidence("PVS1", "VeryStrong", "LoF")])
    T.apply_trio([path2, vus2], sites, "", {"ADG": {"AD"}})
    assert not any(e.code == "PM3" for e in vus2.evidence)


def test_inheritance_fit_uses_phase():
    a, b = result("ARG", 100, "Uncertain significance"), result("ARG", 200, "Uncertain significance")
    a.variant.inheritance, b.variant.inheritance = "paternal", "maternal"
    assert inheritance_fit({"AR"}, [a, b]) == ("fits AR (compound heterozygous, in trans)", 1.0)
    b.variant.inheritance = "paternal"
    assert inheritance_fit({"AR"}, [a, b])[1] == 0.3
    b.variant.inheritance = ""
    assert inheritance_fit({"AR"}, [a, b])[1] == 0.8                     # no trio: phase unknown


def test_mendelian_qc_counts_errors():
    sites = {"chr1-1-A-G": site(call(1), call(1), call(0)), "chr1-2-A-G": site(call(2), call(1), call(0)),
             "chrX-3-A-G": site(call(1), call(0), call(0))}
    qc = T.mendelian_qc(sites)
    assert qc["sites"] == 2 and qc["mendelian_errors"] == 1
