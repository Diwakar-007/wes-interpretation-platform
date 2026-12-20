from types import SimpleNamespace

import pytest

from wesinterp import cnv as C


def exons(gene, numbers, n, bp=100, tx="ENST1"):
    return [f"{gene}|{tx}|{i}|{n}|{bp}" for i in numbers]


def call(names, type_="deletion", ratio=0.5, chrom="chr1", start=1000, end=5000):
    return C.CNVCall(chrom, start, end, type_, len(names), 20.0, ratio, 100, 100 * ratio, names)


HI = {"HIGENE": "3", "ARGENE": "30"}
TS = {"TSGENE": "3"}


def classify(c, **kw):
    return C.classify_cnv(c, hi=kw.pop("hi", HI), ts=kw.pop("ts", TS), loeuf=kw.pop("loeuf", {}), **kw)


def test_complete_deletion_of_hi_gene_is_pathogenic():
    r = classify(call(exons("HIGENE", range(1, 6), 5)))
    assert r.genes[0].region == "complete"
    assert r.evidence[0][0] == "2A" and r.points == 1.0 and r.classification == "Pathogenic"


def test_five_prime_partial_deletion_of_hi_gene_is_likely_pathogenic():
    r = classify(call(exons("HIGENE", [1, 2], 5)))
    assert r.genes[0].region == "5' end" and r.points == 0.9 and r.classification == "Likely pathogenic"


def test_intragenic_out_of_frame_vs_in_frame():
    out = classify(call(exons("HIGENE", [2, 3], 5, bp=100)))          # 200 bp: frameshift
    assert out.genes[0].in_frame is False and out.points == 0.9
    inf = classify(call(exons("HIGENE", [2, 3], 5, bp=99)))           # 198 bp: in frame
    assert inf.genes[0].in_frame is True and inf.points == 0.45 and inf.classification == "Uncertain significance"


def test_small_in_frame_deletion_uses_gene_model_fraction():
    models = {"HIGENE": C.GeneModel("HIGENE", "ENST1", 20, 6000)}
    r = classify(call(exons("HIGENE", [5], 20, bp=99)), models=models)  # 99/6000 < 10%
    assert r.points == 0.3


def test_three_prime_and_last_exon_deletions():
    assert classify(call(exons("HIGENE", [4, 5], 5))).genes[0].region == "3' end"
    assert classify(call(exons("HIGENE", [4, 5], 5))).points == 0.45
    last = classify(call(exons("HIGENE", [5], 5)))
    assert last.genes[0].region == "last exon" and last.points == 0.3


def test_deletion_of_gene_without_dosage_evidence_is_vus():
    r = classify(call(exons("OTHER", range(1, 4), 3)))
    assert r.points == 0 and r.classification == "Uncertain significance" and r.evidence == []


def test_predicted_haploinsufficient_gene_gets_2h_only():
    r = classify(call(exons("LOFGENE", range(1, 4), 3)), loeuf={"LOFGENE": 0.2})
    assert [e[0] for e in r.evidence] == ["2H"] and r.points == 0.15


def test_gene_count_section_3():
    many = [n for g in range(36) for n in exons(f"G{g}", [1], 1)]
    assert classify(call(many)).points == 0.9                      # deletion of 36 genes
    assert classify(call(many, "duplication", 1.5)).points == 0.45  # duplications need more genes (35-49)


def test_gene_count_thresholds_for_duplications():
    dup = lambda k: classify(call([n for g in range(k) for n in exons(f"G{g}", [1], 1)], "duplication", 1.5))
    assert dup(34).points == 0 and dup(35).points == 0.45 and dup(50).points == 0.9


def test_strongest_section2_gene_counts_once():
    names = exons("HIGENE", range(1, 6), 5) + exons("LOFGENE", range(1, 3), 2)
    r = classify(call(names), loeuf={"LOFGENE": 0.1})
    assert r.points == 1.0 and len(r.evidence) == 1


def test_duplication_of_triplosensitive_gene():
    r = classify(call(exons("TSGENE", range(1, 4), 3), "duplication", 1.5))
    assert r.points == 1.0 and r.classification == "Pathogenic"
    # a duplication of an HI gene is not scored as loss
    assert classify(call(exons("HIGENE", range(1, 6), 5), "duplication", 1.5)).points == 0


def test_intragenic_duplication_in_hi_gene_is_flagged():
    r = classify(call(exons("HIGENE", [2, 3], 5), "duplication", 1.5))
    assert r.points == 0 and any("2I" in f for f in r.flags)


def test_homozygous_deletion_in_recessive_gene_is_flagged():
    r = classify(call(exons("ARGENE", [2, 3], 8), ratio=0.02))
    assert any("homozygous deletion of ARGENE" in f and "biallelic" in f for f in r.flags)
    r = classify(call(exons("RECGENE", [2, 3], 8), ratio=0.5), gene_modes={"RECGENE": {"AR"}})
    assert any("heterozygous deletion of RECGENE" in f for f in r.flags)
    r = classify(call(exons("HIGENE", [2, 3], 8), ratio=0.5), gene_modes={"HIGENE": {"AD", "AR"}})
    assert not any("recessive" in f for f in r.flags)              # mixed AD/AR: no recessive flag


def test_male_chrx_copy_number_and_hemizygous_flag():
    c = call(exons("XGENE", [1], 3), ratio=0.05, chrom="chrX")
    r = classify(c, gene_modes={"XGENE": {"XLR"}}, sex="Male")
    assert r.copy_number == "0 (expected 1)" and any("hemizygous deletion of XGENE" in f for f in r.flags)
    assert C.copy_number(call(exons("A", [1], 1), ratio=0.52)) == "1 (expected 2)"
    assert C.copy_number(call(exons("A", [1], 1), "duplication", 1.45)) == "3 (expected 2)"
    assert C.copy_number(call(exons("A", [1], 1), "duplication", 1.15)) == "3 (expected 2)"


def test_copy_number_agrees_with_homozygous_flag():
    # ratio 0.2 rounds to 0 copies, but is above the homozygous cut-off: one copy and a heterozygous flag
    r = classify(call(exons("RECGENE", [2], 8), ratio=0.2), gene_modes={"RECGENE": {"AR"}})
    assert r.copy_number == "1 (expected 2)" and any("heterozygous deletion" in f for f in r.flags)
    r = classify(call(exons("RECGENE", [2], 8), ratio=0.1), gene_modes={"RECGENE": {"AR"}})
    assert r.copy_number == "0 (expected 2)" and any("homozygous deletion" in f for f in r.flags)


def test_calls_without_bayes_factor_support_are_skipped(tmp_path):
    f = tmp_path / "c.tsv"
    head = "chrom\tstart\tend\ttype\tnexons\tBF\treads_expected\treads_observed\treads_ratio\texons\treferences\n"
    f.write_text(head + "chr1\t100\t500\tdeletion\t2\t12.5\t200\t100\t0.5\tA|T|1|3|99;A|T|2|3|99\tR1\n"
                        "chr19\t100\t900\tdeletion\t3\t-129\t300\t318\t1.06\tB|T|1|3|99\tR1\n")
    calls = C.read_calls(str(f))
    assert [c.chrom for c in calls] == ["chr1"]


def test_single_exon_call_flagged():
    assert any("single-exon" in f for f in classify(call(exons("OTHER", [2], 5))).flags)


def test_link_snvs_flags_second_hit():
    r = classify(call(exons("RECGENE", [2, 3], 8), start=1000, end=5000), gene_modes={"RECGENE": {"AR"}})
    v = SimpleNamespace(gene="RECGENE", chrom="chr1", pos=9000, hgvsp="p.Arg10Ter", hgvsc="", key="k",
                        genotype="0/1")
    C.link_snvs([r], [SimpleNamespace(variant=v, classification="Pathogenic"),
                      SimpleNamespace(variant=v, classification="Benign")])
    hits = [f for f in r.flags if "also carries" in f]
    assert len(hits) == 1 and "elsewhere in the gene" in hits[0]


def test_qc_status():
    ok, _ = C.qc_status([{"region": "autosomes", "correlation": "0.991", "n_references": "3"}])
    assert ok
    bad, msg = C.qc_status([{"region": "autosomes", "correlation": "0.95", "n_references": "3"}])
    assert not bad and "not reported" in msg
    assert C.qc_status([])[0] is False


def test_read_calls_and_gene_models(tmp_path):
    tsv = tmp_path / "calls.tsv"
    tsv.write_text("chrom\tstart\tend\ttype\tnexons\tBF\treads_expected\treads_observed\treads_ratio\texons\t"
                   "references\nchr17\t100\t900\tdeletion\t2\t18.6\t270\t143\t0.53\t"
                   "HIGENE|ENST1|2|5|100;HIGENE|ENST1|3|5|100\tR1,R2\n")
    calls = C.read_calls(str(tsv))
    assert calls[0].exons == exons("HIGENE", [2, 3], 5) and calls[0].ratio == 0.53
    bed = tmp_path / "t.bed"
    bed.write_text("".join(f"chr1\t{i * 100}\t{i * 100 + 50}\tHIGENE|ENST1|{i}|5|{30 + i}\n" for i in range(1, 6)))
    m = C.load_gene_models(str(bed))
    assert m["HIGENE"].cds_total == sum(30 + i for i in range(1, 6)) and m["HIGENE"].n_exons == 5
    d = C.to_dict(classify(calls[0], models=m))
    assert d["genes"][0]["exons"] == "coding exons 2-3" and d["key"] == "chr17:100-900:DEL"


@pytest.mark.parametrize("pts,cls", [(1.0, "Pathogenic"), (0.99, "Pathogenic"), (0.9, "Likely pathogenic"),
                                     (0.45, "Uncertain significance")])
def test_classify_points(pts, cls):
    assert C.classify_points(pts) == cls
