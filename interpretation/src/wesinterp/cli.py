"""Command line interface.

    wesinterp build-clinvar-index --variant-summary variant_summary.txt.gz --out clinvar_protein_index.tsv.gz
    wesinterp classify --vcf sample.vep.vcf.gz --loeuf constraint.tsv --clinvar-index idx.tsv.gz --out sample.acmg.tsv
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import json
import sys
from collections import Counter

from . import __version__
from .acmg import Context, classify_variant
from .clinvar_index import build_benign_missense_index, build_index, build_lof_index
from .resources import (load_clingen_dosage, load_clinvar_benign_missense, load_clinvar_lof_index,
                        load_clinvar_protein_index, load_loeuf)
from .vcf_reader import read_vep_vcf

TSV_COLUMNS = ["chrom", "pos", "ref", "alt", "genotype", "gene", "transcript", "consequence", "hgvsc", "hgvsp",
               "rsid", "popmax_af", "revel", "am_class", "clinvar_sig", "clinvar_review", "clinvar_disease",
               "criteria", "points", "classification", "clinvar_concordance", "evidence_detail",
               "engine_classification", "classification_basis", "spliceai", "inheritance"]


def _fmt(x) -> str:
    if x is None:
        return ""
    if isinstance(x, float):
        return f"{x:.4g}"
    return str(x)


def _load_hpo(hpo_dir: str):
    from pathlib import Path

    from .hpo import load_gene_annotations, load_ontology
    ontology = load_ontology(Path(hpo_dir) / "hp.obo")
    annotations = load_gene_annotations(Path(hpo_dir) / "genes_to_phenotype.txt", ontology,
                                        Path(hpo_dir) / "genes_to_disease.txt")
    return ontology, annotations


def _resource_versions(args: argparse.Namespace) -> dict[str, str]:
    """Versions of the databases used, read from the VERSION.txt files written at download time."""
    from pathlib import Path
    versions = {"wesinterp": __version__}
    for name, path in (("ClinVar", args.clinvar_index), ("HPO", args.hpo_dir)):
        if not path:
            continue
        folder = Path(path) if Path(path).is_dir() else Path(path).parent
        vfile = folder / "VERSION.txt"
        if vfile.exists():
            versions[name] = vfile.read_text().split("=", 1)[-1].split(":", 1)[-1].strip()
    if getattr(args, "spliceai", None):
        versions["SpliceAI"] = "1.3.1 (scored locally, rare non-null variants)"
    return versions


def _resolve_terms(raw: str, ontology) -> list[str]:
    terms = []
    for t in (x.strip() for x in raw.split(",") if x.strip()):
        resolved = ontology.resolve(t)
        if resolved:
            terms.append(resolved)
        else:
            print(f"  warning: unknown or obsolete HPO term {t}, ignored", file=sys.stderr)
    return terms


def _find_sibling(explicit: str | None, anchor: str | None, *candidates: str) -> str | None:
    """Use the explicit path, else look for a known file name next to (or beside the folder of) `anchor`.
    Lets the pipeline and web app pick up the PVS1 resources without new arguments."""
    from pathlib import Path
    if explicit:
        return explicit
    if not anchor:
        return None
    folder = Path(anchor).resolve().parent      # resolve: Nextflow stages inputs as symlinks
    for rel in candidates:
        p = folder / rel
        if p.exists():
            return str(p)
    return None


CNV_TSV_COLUMNS = ["chrom", "start", "end", "type", "nexons", "copy_number", "ratio", "bf", "genes", "points",
                   "classification", "evidence", "flags", "phenotype_score"]


def _classify_cnvs(args, ctx, dosage, snv_results, patient_terms, annotations, ontology) -> dict:
    """Classify the ExomeDepth calls in --cnv; returns the JSON block (QC status + calls) and writes --cnv-out."""
    from . import cnv as C
    qc = C.read_qc(args.cnv_qc) if args.cnv_qc else []
    passed, message = C.qc_status(qc)
    results: list = []
    if passed:
        ts = load_clingen_dosage(dosage, "Triplosensitivity Score") if dosage else {}
        models = C.load_gene_models(args.cnv_targets) if args.cnv_targets else None
        results = [C.classify_cnv(c, hi=ctx.clingen_hi, ts=ts, loeuf=ctx.loeuf, gene_modes=ctx.gene_modes,
                                  models=models, sex=args.sex or "") for c in C.read_calls(args.cnv)]
        C.link_snvs(results, snv_results)
        if annotations:
            C.add_phenotypes(results, patient_terms, annotations, ontology)
        results = C.sort_results(results)
        counts = Counter(r.classification for r in results)
        print(f"  CNVs: {len(results)} calls ({', '.join(f'{v} {k}' for k, v in counts.items()) or 'none'}); "
              f"QC {message}", file=sys.stderr)
    else:
        print(f"  CNVs not reported: {message}", file=sys.stderr)
    if args.cnv_out:
        with open(args.cnv_out, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(CNV_TSV_COLUMNS)
            for r in results:
                c = r.call
                w.writerow([c.chrom, c.start, c.end, c.type, c.nexons, r.copy_number, c.ratio, c.bf,
                            ";".join(f"{h.gene}:{h.region}" for h in r.genes), r.points, r.classification,
                            " | ".join(f"{code} ({p}): {why}" for code, p, why in r.evidence),
                            " | ".join(r.flags), _fmt(r.phenotype_score)])
    return {"qc_passed": passed, "qc_message": message, "qc": qc, "calls": [C.to_dict(r) for r in results],
            "method": "ExomeDepth 1.1.16 read-depth calls on MANE Select coding exons; ACMG/ClinGen CNV "
                      "standards (Riggs 2020) sections 2-3"}


def _apply_trio(args, results, ctx, patient_terms, annotations, ontology) -> dict:
    """Trio mode: parental origin of every variant, PM6 (de novo, phenotype fits) and PM3 (in trans)."""
    from . import trio as T
    if not (args.proband and args.father and args.mother):
        raise SystemExit("--trio needs --proband, --father and --mother")
    sites = T.load_trio(args.trio, args.proband, args.father, args.mother)
    fits = None
    if patient_terms and annotations:
        from .hpo import phenotype_score
        cache: dict[str, bool] = {}

        def fits(gene: str) -> bool:
            if gene not in cache:
                cache[gene] = phenotype_score(patient_terms, gene, annotations, ontology)[0] >= T.PHENOTYPE_FIT
            return cache[gene]
    counts = T.apply_trio(results, sites, args.sex or "", ctx.gene_modes, fits)
    qc = T.mendelian_qc(sites)
    pm6 = len({r.variant.key for r in results if any(e.code == "PM6" for e in r.evidence)})   # variant sites
    pm3 = len({r.variant.key for r in results if any(e.code == "PM3" for e in r.evidence)})
    print(f"  trio: {dict(counts)}; PM6 {pm6}, PM3 {pm3}; Mendelian errors {qc['mendelian_errors']} of "
          f"{qc['sites']} confident sites", file=sys.stderr)
    return {"proband": args.proband, "father": args.father, "mother": args.mother,
            "inheritance": dict(counts), "pm6": pm6, "pm3": pm3, **qc,
            "phenotype_used": fits is not None}


def cmd_classify(args: argparse.Namespace) -> int:
    ontology = annotations = None
    if args.hpo_dir:
        ontology, annotations = _load_hpo(args.hpo_dir)
    lof_index = _find_sibling(args.clinvar_lof_index, args.clinvar_index, "clinvar_lof_index.tsv.gz")
    dosage = _find_sibling(args.clingen_dosage, args.clinvar_index,
                           "../clingen/ClinGen_gene_curation_list_GRCh38.tsv")
    benign_index = _find_sibling(args.clinvar_benign_index, args.clinvar_index, "clinvar_missense_benign.tsv.gz")
    ctx = Context(
        clinvar_benign_missense=load_clinvar_benign_missense(benign_index) if benign_index else None,
        loeuf=load_loeuf(args.loeuf) if args.loeuf else {},
        clinvar_protein=load_clinvar_protein_index(args.clinvar_index) if args.clinvar_index else {},
        clinvar_lof=load_clinvar_lof_index(lof_index) if lof_index else {},
        clingen_hi=load_clingen_dosage(dosage) if dosage else {},
        gene_modes=annotations.gene_modes if annotations else {},
    )
    if getattr(args, "no_vcep", False):
        ctx.vcep = {}
        ctx.vcep_missense = {}
    predictor = getattr(args, "missense_predictor", "revel")
    if predictor != ctx.thresholds.missense_predictor:
        ctx.thresholds = dataclasses.replace(ctx.thresholds, missense_predictor=predictor)
    if not (lof_index and dosage):
        print("  note: ClinVar LoF index or ClinGen dosage list not found; PVS1 falls back to LOEUF only",
              file=sys.stderr)
    if not benign_index:
        print("  note: ClinVar benign missense index not found; PM1 (hotspot) is not applied", file=sys.stderr)
    variants = read_vep_vcf(args.vcf, pass_only=not args.all_filters)
    if args.spliceai:
        from .spliceai import annotate, load_scores
        scores = load_scores(args.spliceai)
        print(f"  SpliceAI scores for {len(scores)} sites", file=sys.stderr)
        variants = annotate(variants, scores)
    if args.fasta:
        from .repeats import annotate_repeats
        variants = annotate_repeats(variants, args.fasta)
        n_rep = sum(1 for v in variants if v.repeat)
        n_chk = sum(1 for v in variants if v.repeat is not None)
        print(f"  tandem-repeat check: {n_rep} of {n_chk} in-frame indel records in a repeat", file=sys.stderr)
    else:
        print("  note: no --fasta; PM4 is applied without the tandem-repeat check and BP3 is not applied",
              file=sys.stderr)
    results = [classify_variant(v, ctx) for v in variants]

    candidates = []
    patient_terms: list[str] = []
    if annotations:
        patient_terms = _resolve_terms(args.hpo_terms or "", ontology)
    trio = _apply_trio(args, results, ctx, patient_terms, annotations, ontology) if args.trio else None
    cnv = _classify_cnvs(args, ctx, dosage, results, patient_terms, annotations, ontology) if args.cnv else None
    if annotations:
        from .prioritize import prioritize
        candidates = prioritize(results, patient_terms, annotations, ontology)
        if args.candidates:
            with open(args.candidates, "w", newline="") as fh:
                w = csv.writer(fh, delimiter="\t")
                w.writerow(["rank", "gene", "score", "phenotype_score", "inheritance", "inheritance_fit",
                            "best_class", "variants", "matched_phenotypes"])
                for i, c in enumerate(candidates, 1):
                    w.writerow([i, c.gene, c.score, f"{c.phenotype_score:.3f}", "/".join(c.modes),
                                c.inheritance_fit, c.variants[0].classification,
                                "; ".join(f"{r.variant.hgvsp or r.variant.hgvsc} ({r.variant.genotype}, "
                                          f"{r.classification})" for r in c.variants),
                                "; ".join(f"{ontology.name(q)} ~ {ontology.name(m)}" for q, m, ic in c.matched_terms
                                          if m and ic > 0)])

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(TSV_COLUMNS)
        for r in results:
            v = r.variant
            w.writerow([_fmt(x) for x in (
                v.chrom, v.pos, v.ref, v.alt, v.genotype, v.gene, v.transcript, "&".join(v.consequence),
                v.hgvsc, v.hgvsp, v.rsid, v.popmax_af, v.revel, v.am_class, v.clinvar_sig, v.clinvar_review,
                v.clinvar_disease, r.criteria, r.points, r.classification, r.clinvar_concordance,
                " | ".join(f"{e.label}: {e.reason}" for e in r.evidence),
                r.engine_classification, r.classification_basis, v.spliceai, v.inheritance)])

    if args.json:
        with open(args.json, "w") as fh:
            json.dump({
                "patient_terms": [{"id": t, "name": ontology.name(t)} for t in patient_terms] if ontology else [],
                "resources": _resource_versions(args),
                "variants": [{
                    **{k: getattr(r.variant, k) for k in r.variant.__dataclass_fields__},
                    "evidence": [{"code": e.label, "points": e.points, "reason": e.reason} for e in r.evidence],
                    "points": r.points, "classification": r.classification,
                    "clinvar_concordance": r.clinvar_concordance,
                    "engine_classification": r.engine_classification,
                    "classification_basis": r.classification_basis,
                } for r in results],
                "candidates": [{
                    "gene": c.gene, "score": c.score, "phenotype_score": round(c.phenotype_score, 4),
                    "inheritance": c.modes, "inheritance_fit": c.inheritance_fit, "fit_weight": c.fit_weight,
                    "variants": [r.variant.key for r in c.variants],
                    "matched_phenotypes": [{"patient_term": q, "matched_term": m,
                                            "matched_name": ontology.name(m) if m else "", "ic": round(ic, 3)}
                                           for q, m, ic in c.matched_terms],
                } for c in candidates],
                **({"cnv": cnv} if cnv is not None else {}),
                **({"trio": trio} if trio is not None else {}),
            }, fh, indent=1)

    counts = Counter(r.classification for r in results)
    print(f"Classified {len(results)} variant-gene records -> {args.out}", file=sys.stderr)
    for label in ("Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign"):
        print(f"  {label:24s} {counts.get(label, 0)}", file=sys.stderr)
    discordant = sum(r.clinvar_concordance == "discordant" for r in results)
    if discordant:
        print(f"  ! {discordant} discordant with ClinVar (>=2 stars): review manually", file=sys.stderr)
    if candidates:
        print("Top candidate genes:", file=sys.stderr)
        for c in candidates[:5]:
            print(f"  {c.gene:10s} score={c.score:.3f} pheno={c.phenotype_score:.2f} "
                  f"[{'/'.join(c.modes) or '?'}] {c.inheritance_fit}", file=sys.stderr)
    return 0


def cmd_report(args: argparse.Namespace) -> int:
    from .report import build_report
    ctx = build_report(args.json, args.out_html, args.out_pdf, sample_id=args.sample_id, sex=args.sex,
                       indication=args.indication, sample_dir=args.sample_dir, qc_sample=args.qc_sample)
    f = ctx["findings"]
    print(f"Report {ctx['report_id']}: {len(f['primary'])} primary, {len(f['carrier'])} carrier, "
          f"{len(f['other'])} other candidates -> {args.out_pdf or args.out_html}", file=sys.stderr)
    return 0


def cmd_spliceai_select(args: argparse.Namespace) -> int:
    from .spliceai import select_variants
    n = select_variants(args.vcf, args.out, max_af=args.max_af, pass_only=not args.all_filters)
    print(f"{n} variants selected for SpliceAI -> {args.out}", file=sys.stderr)
    return 0


def cmd_hpo_search(args: argparse.Namespace) -> int:
    from pathlib import Path

    from .hpo import load_ontology
    ontology = load_ontology(Path(args.hpo_dir) / "hp.obo")
    for tid, name in ontology.search(args.query, limit=args.limit):
        print(f"{tid}\t{name}")
    return 0


def cmd_build_index(args: argparse.Namespace) -> int:
    from pathlib import Path
    n = build_index(args.variant_summary, args.out, min_stars=args.min_stars)
    print(f"Wrote {n} pathogenic missense records -> {args.out}", file=sys.stderr)
    lof_out = args.lof_out or str(Path(args.out).parent / "clinvar_lof_index.tsv.gz")
    n = build_lof_index(args.variant_summary, lof_out, min_stars=args.min_stars)
    print(f"Wrote {n} pathogenic truncating records -> {lof_out}", file=sys.stderr)
    benign_out = args.benign_out or str(Path(args.out).parent / "clinvar_missense_benign.tsv.gz")
    n = build_benign_missense_index(args.variant_summary, benign_out, min_stars=args.min_stars)
    print(f"Wrote {n} benign missense records -> {benign_out}", file=sys.stderr)
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="wesinterp", description="ACMG variant classification")
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="command", required=True)

    c = sub.add_parser("classify", help="classify variants in a VEP-annotated VCF")
    c.add_argument("--vcf", required=True)
    c.add_argument("--out", required=True, help="output TSV")
    c.add_argument("--json", help="optional JSON output (used by the web app)")
    c.add_argument("--loeuf", help="gnomAD constraint TSV (enables PVS1)")
    c.add_argument("--clinvar-index", help="ClinVar protein index (enables PS1/PM5)")
    c.add_argument("--clinvar-lof-index", help="ClinVar truncating-variant index for PVS1 "
                                               "(default: clinvar_lof_index.tsv.gz next to --clinvar-index)")
    c.add_argument("--clingen-dosage", help="ClinGen_gene_curation_list_GRCh38.tsv for PVS1 "
                                            "(default: ../clingen/ relative to --clinvar-index)")
    c.add_argument("--clinvar-benign-index", help="ClinVar benign missense index for PM1 "
                                                  "(default: clinvar_missense_benign.tsv.gz next to --clinvar-index)")
    c.add_argument("--spliceai", help="SpliceAI output VCF for the variants from `spliceai-select` (enables splice "
                                      "PP3/BP4 and SpliceAI-aware BP7)")
    c.add_argument("--fasta", help="GRCh38 reference FASTA (plain or bgzip, indexed): enables the tandem-repeat "
                                   "check for PM4/BP3")
    c.add_argument("--no-vcep", action="store_true",
                   help="use the generic rules for all genes, not the ClinGen VCEP gene-specific ones "
                        "(frequency cut-offs, and which PM5/PP2 strengths are allowed)")
    c.add_argument("--missense-predictor", choices=["revel", "alphamissense", "revel_am"], default="revel",
                   help="calibrated score for missense PP3/BP4: REVEL (default), AlphaMissense, or REVEL with "
                        "AlphaMissense where REVEL has no score")
    c.add_argument("--cnv", help="ExomeDepth calls from cnv/exomedepth_call.R (enables CNV classification)")
    c.add_argument("--cnv-qc", help="QC table from cnv/exomedepth_call.R (calls are not reported if it fails)")
    c.add_argument("--cnv-targets", help="CNV target BED (gene models: in-frame fraction of intragenic deletions)")
    c.add_argument("--cnv-out", help="output TSV of classified CNVs")
    c.add_argument("--sex", default="", help="Male/Female: copy-number baseline on chrX; X inheritance in trio mode")
    c.add_argument("--trio", help="joint-genotyped trio VCF from scripts/trio_genotype.sh (enables inheritance, "
                                  "de novo PM6 and in-trans PM3); needs --proband, --father and --mother")
    c.add_argument("--proband", help="proband sample name in --trio")
    c.add_argument("--father", help="father sample name in --trio")
    c.add_argument("--mother", help="mother sample name in --trio")
    c.add_argument("--all-filters", action="store_true", help="include non-PASS variants")
    c.add_argument("--hpo-dir", help="HPO folder (hp.obo, genes_to_phenotype.txt): enables inheritance-aware "
                                     "BS1 and gene ranking")
    c.add_argument("--hpo-terms", help="patient phenotypes, comma-separated, e.g. HP:0001250,HP:0001263")
    c.add_argument("--candidates", help="output TSV of ranked candidate genes")
    c.set_defaults(func=cmd_classify)

    r = sub.add_parser("report", help="generate an HTML/PDF report from classify --json output")
    r.add_argument("--json", required=True, help="classification JSON from `classify --json`")
    r.add_argument("--out-html", required=True)
    r.add_argument("--out-pdf")
    r.add_argument("--sample-id", default="SAMPLE")
    r.add_argument("--sex", default="Not provided")
    r.add_argument("--indication", default="")
    r.add_argument("--sample-dir", help="pipeline output folder for the sample (adds QC metrics)")
    r.add_argument("--qc-sample", help="sample name used in the QC file names, if different from --sample-id")
    r.set_defaults(func=cmd_report)

    sp = sub.add_parser("spliceai-select", help="write the variants worth scoring with SpliceAI as a sites-only VCF")
    sp.add_argument("--vcf", required=True, help="VEP-annotated VCF")
    sp.add_argument("--out", required=True, help="output VCF (input for `spliceai -I`)")
    sp.add_argument("--max-af", type=float, default=0.01, help="skip variants with gnomAD popmax AF >= this")
    sp.add_argument("--all-filters", action="store_true", help="include non-PASS variants")
    sp.set_defaults(func=cmd_spliceai_select)

    s = sub.add_parser("hpo-search", help="search HPO terms by name (autocomplete)")
    s.add_argument("query")
    s.add_argument("--hpo-dir", required=True)
    s.add_argument("--limit", type=int, default=15)
    s.set_defaults(func=cmd_hpo_search)

    b = sub.add_parser("build-clinvar-index", help="build the PS1/PM5 index from ClinVar variant_summary")
    b.add_argument("--variant-summary", required=True)
    b.add_argument("--out", required=True)
    b.add_argument("--lof-out", help="truncating-variant index (default: clinvar_lof_index.tsv.gz beside --out)")
    b.add_argument("--benign-out", help="benign missense index for PM1 "
                                        "(default: clinvar_missense_benign.tsv.gz beside --out)")
    b.add_argument("--min-stars", type=int, default=1)
    b.set_defaults(func=cmd_build_index)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
