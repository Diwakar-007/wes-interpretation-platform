import json

from wesinterp.report import build_report, select_findings


def _variant(pos, gt, cls, gene="G"):
    return {"chrom": "chr1", "pos": pos, "ref": "A", "alt": "T", "genotype": gt, "gene": gene,
            "classification": cls, "transcript": "NM_1.1", "hgvsc": "c.1A>T", "hgvsp": "p.Met1Leu",
            "consequence": ["missense_variant"], "popmax_af": None, "revel": 0.9, "am_class": "",
            "clinvar_sig": "", "clinvar_review": "", "clinvar_concordance": "", "rsid": "",
            "points": 6, "evidence": [{"code": "PM2_Supporting", "points": 1, "reason": "absent"}]}


def _data():
    return {
        "patient_terms": [{"id": "HP:0001250", "name": "Seizure"}],
        "variants": [_variant(1, "0/1", "Likely pathogenic", "DOM"),
                     _variant(2, "0/1", "Pathogenic", "REC"),
                     _variant(3, "1/1", "Uncertain significance", "MATCH"),
                     _variant(4, "0/1", "Uncertain significance", "WEAK")],
        "candidates": [
            {"gene": "DOM", "variants": ["chr1-1-A-T"], "phenotype_score": 0.9, "fit_weight": 1.0,
             "inheritance": ["AD"], "inheritance_fit": "fits AD", "score": 0.8, "matched_phenotypes": []},
            {"gene": "REC", "variants": ["chr1-2-A-T"], "phenotype_score": 0.2, "fit_weight": 0.3,
             "inheritance": ["AR"], "inheritance_fit": "AR gene but single heterozygous variant (carrier?)",
             "score": 0.1, "matched_phenotypes": []},
            {"gene": "MATCH", "variants": ["chr1-3-A-T"], "phenotype_score": 0.8, "fit_weight": 1.0,
             "inheritance": ["AR"], "inheritance_fit": "fits AR (homozygous)", "score": 0.4, "matched_phenotypes": []},
            {"gene": "WEAK", "variants": ["chr1-4-A-T"], "phenotype_score": 0.1, "fit_weight": 1.0,
             "inheritance": ["AD"], "inheritance_fit": "fits AD", "score": 0.05, "matched_phenotypes": []},
        ],
    }


def test_select_findings_tiers():
    f = select_findings(_data())
    assert [(x["candidate"]["gene"], x["tier"]) for x in f["primary"]] == [("DOM", "Reportable"), ("MATCH", "VUS of interest")]
    assert [x["candidate"]["gene"] for x in f["carrier"]] == ["REC"]
    assert [x["candidate"]["gene"] for x in f["other"]] == ["WEAK"]


def test_plp_in_gene_not_matching_phenotype_is_not_primary():
    # Real HG002 + spiked SCN1A case: LP variants in poorly matching AD genes (e.g. KCNQ5 38%) were headlined
    data = _data()
    data["variants"].append(_variant(5, "0/1", "Likely pathogenic", "OFFTARGET"))
    data["candidates"].append({"gene": "OFFTARGET", "variants": ["chr1-5-A-T"], "phenotype_score": 0.38,
                               "fit_weight": 1.0, "inheritance": ["AD"], "inheritance_fit": "fits AD",
                               "score": 0.34, "matched_phenotypes": []})
    f = select_findings(data)
    assert "OFFTARGET" not in [x["candidate"]["gene"] for x in f["primary"]]
    assert [x["candidate"]["gene"] for x in f["unrelated"]] == ["OFFTARGET"]


def test_no_phenotype_lists_plp_but_no_vus_of_interest():
    data = _data()
    data["patient_terms"] = []
    for c in data["candidates"]:
        c["phenotype_score"] = 1.0                       # what the ranker gives every gene without terms
    f = select_findings(data)
    assert [(x["candidate"]["gene"], x["tier"]) for x in f["primary"]] == [("DOM", "Reportable")]


def test_same_position_different_genes_not_mixed_up():
    data = _data()
    # an antisense-gene record at the same position as DOM's variant
    data["variants"].append({**_variant(1, "0/1", "Benign", "DOM-AS1"), "transcript": "WRONG"})
    f = select_findings(data)
    assert f["primary"][0]["variant"]["transcript"] == "NM_1.1"


def test_build_report_html(tmp_path):
    path = tmp_path / "c.json"
    path.write_text(json.dumps(_data()))
    ctx = build_report(path, tmp_path / "r.html", sample_id="S1", indication="Epilepsy")
    html = (tmp_path / "r.html").read_text()
    assert "POSITIVE" in html and "DOM" in html and "Carrier findings" in html and "Seizure" in html
    assert ctx["sample_id"] == "S1"
    assert "Copy-number variants were not analysed" in html and "<h2>Copy-number variants</h2>" not in html


def _cnv(cls, pheno, flags=(), gene="HIG"):
    return {"key": f"chr2:1-9:{gene}", "chrom": "chr2", "start": 1000, "end": 9000, "type": "deletion", "nexons": 3,
            "size_bp": 8001, "bf": 20.1, "ratio": 0.5, "copy_number": "1 (expected 2)",
            "genes": [{"gene": gene, "transcript": "ENST1", "region": "complete", "exons": "all 3 coding exons",
                       "n_exons": 3, "cds_bp": 300, "in_frame": None}],
            "evidence": [{"code": "2A", "points": 1.0, "reason": "complete deletion"}] if cls == "Pathogenic" else [],
            "points": 1.0 if cls == "Pathogenic" else 0, "classification": cls, "flags": list(flags),
            "phenotype_score": pheno, "matched_genes": [gene]}


def test_cnv_section(tmp_path):
    data = _data()
    data["variants"] = [v for v in data["variants"] if v["gene"] != "DOM"]       # no SNV finding
    data["candidates"] = [c for c in data["candidates"] if c["gene"] != "DOM"]
    data["cnv"] = {"qc_passed": True, "qc_message": "ok", "qc": [], "method": "",
                   "calls": [_cnv("Pathogenic", 0.9), _cnv("Uncertain significance", 0.1, gene="COMMON"),
                             _cnv("Uncertain significance", 0.1, ["homozygous deletion of RG: biallelic loss"], "RG")]}
    path = tmp_path / "c.json"
    path.write_text(json.dumps(data))
    ctx = build_report(path, tmp_path / "r.html")
    html = (tmp_path / "r.html").read_text()
    assert [c["genes"][0]["gene"] for c in ctx["cnv"]["shown"]] == ["HIG", "RG"] and ctx["cnv"]["hidden"] == 1
    assert "POSITIVE: 1 pathogenic / likely pathogenic copy-number variant" in html and "biallelic loss" in html
    assert "COMMON" not in html

    data["cnv"] = {"qc_passed": False, "qc_message": "reference correlation below 0.97", "qc": [], "calls": []}
    path.write_text(json.dumps(data))
    build_report(path, tmp_path / "r.html")
    html = (tmp_path / "r.html").read_text()
    assert "CNV calling not reported" in html and "POSITIVE" not in html
