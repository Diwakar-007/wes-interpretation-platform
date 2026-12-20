from wesinterp.vcf_reader import shared_revel


def entry(feature, aa, revel="", allele="C", pick=""):
    return {"Feature": feature, "Amino_acids": aa, "REVEL": revel, "Allele": allele, "PICK": pick}


def test_revel_reused_from_transcript_with_same_amino_acid_change():
    # PPT1 p.Leu222Pro: REVEL 0.985 on older Ensembl transcripts, empty on the MANE Select transcript
    mane = entry("ENST00000642050", "L/P", pick="1")
    others = [entry("ENST00000433473", "L/P", "0.985"), entry("ENST00000372775", ""), mane]
    assert shared_revel(mane, others) == "0.985"


def test_revel_not_reused_across_different_changes_or_alleles():
    mane = entry("ENST1", "L/P", pick="1")
    assert shared_revel(mane, [mane, entry("ENST2", "L/R", "0.9")]) == ""          # different amino-acid change
    assert shared_revel(mane, [mane, entry("ENST2", "L/P", "0.9", allele="G")]) == ""  # other allele
    assert shared_revel(entry("ENST1", "", pick="1"), [entry("ENST2", "", "0.9")]) == ""  # not missense
