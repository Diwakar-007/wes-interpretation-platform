"""Build an HTML + PDF report from the classification JSON (output of `wesinterp classify --json`).

Which variants go where:
  Primary findings   P/LP variants in a gene that matches the phenotype (>= 0.6) and whose inheritance fits
                     (not a lone het in an AR gene), plus VUS in such genes with a fitting inheritance
                     ("VUS of interest": these need expert review before any clinical use).
                     Without phenotype terms every gene scores 1.0: all P/LP variants are listed here and
                     no VUS is promoted.
  Unrelated P/LP     P/LP variants (not carrier) in genes that do not match the phenotype: they do not
                     explain the referral but are listed, as labs do for incidental findings.
  Carrier findings   P/LP heterozygous variants in autosomal recessive genes.
  Other candidates   the next highest-ranked genes, for the analyst.
"""

from __future__ import annotations

import json
import uuid
from datetime import datetime
from pathlib import Path

from jinja2 import Environment, PackageLoader, select_autoescape

from .. import __version__
from ..config import DEFAULT_THRESHOLDS
from .qc import read_qc

PLP = ("Pathogenic", "Likely pathogenic")
CLASS_CSS = {"Pathogenic": "p", "Likely pathogenic": "lp", "Uncertain significance": "vus",
             "Likely benign": "lb", "Benign": "b"}


def zygosity(gt: str) -> str:
    alleles = gt.replace("|", "/").split("/")
    alt = [a for a in alleles if a not in ("0", ".")]
    if len(alleles) == 1:
        return "Hemizygous" if alt else "Reference"
    return "Homozygous" if len(alt) == 2 else "Heterozygous"


def select_findings(data: dict, max_other: int = 10, min_phenotype: float = 0.6) -> dict[str, list[dict]]:
    # one variant position can have records for several genes (e.g. CFTR and CFTR-AS1),
    # so look records up by position AND gene
    variants = {(f"{v['chrom']}-{v['pos']}-{v['ref']}-{v['alt']}", v["gene"]): v for v in data["variants"]}
    primary, unrelated, carrier, other = [], [], [], []
    has_terms = bool(data.get("patient_terms"))      # without a phenotype, a VUS is never "of interest"
    for rank, cand in enumerate(data.get("candidates", []), 1):
        matches = cand["phenotype_score"] >= min_phenotype
        for key in cand["variants"]:
            v = variants[(key, cand["gene"])]
            row = {"rank": rank, "candidate": cand, "variant": v, "zygosity": zygosity(v["genotype"])}
            is_carrier = "carrier" in cand["inheritance_fit"]
            if v["classification"] in PLP and is_carrier:
                carrier.append(row)
            elif v["classification"] in PLP and matches:
                primary.append({**row, "tier": "Reportable"})
            elif v["classification"] in PLP:
                unrelated.append(row)
            elif has_terms and matches and cand.get("fit_weight", 0) >= 0.8:
                primary.append({**row, "tier": "VUS of interest"})
            elif len(other) < max_other:
                other.append(row)
    return {"primary": primary, "unrelated": unrelated, "carrier": carrier, "other": other}


def select_cnvs(data: dict, min_phenotype: float = 0.6, max_rows: int = 15) -> dict | None:
    """CNVs worth an analyst's attention: P/LP, recessive-gene flags (biallelic loss, second variant), and VUS
    in phenotype-matched genes. The rest are only counted (most exome CNVs are common and benign)."""
    cnv = data.get("cnv")
    if cnv is None:
        return None
    has_terms = bool(data.get("patient_terms"))
    shown, hidden = [], 0
    for c in cnv.get("calls", []):
        key = (c["classification"] in ("Pathogenic", "Likely pathogenic")
               or any("biallelic" in f or "also carries" in f for f in c["flags"])
               or (has_terms and (c.get("phenotype_score") or 0) >= min_phenotype))
        if key and len(shown) < max_rows:
            shown.append(c)
        else:
            hidden += 1
    return {**cnv, "shown": shown, "hidden": hidden,
            "reportable": [c for c in shown if c["classification"] in ("Pathogenic", "Likely pathogenic")]}


def build_report(classification_json: str | Path, out_html: str | Path, out_pdf: str | Path | None = None,
                 sample_id: str = "SAMPLE", sex: str = "Not provided", indication: str = "",
                 sample_dir: str | Path | None = None, qc_sample: str | None = None) -> dict:
    data = json.loads(Path(classification_json).read_text())
    findings = select_findings(data)
    env = Environment(loader=PackageLoader("wesinterp.report", "templates"),
                      autoescape=select_autoescape(["html", "j2"]))
    env.filters["af"] = lambda x: "absent" if x is None else (f"{x:.2e}" if x < 0.001 else f"{x:.4f}")
    env.filters["num"] = lambda x, d=1: f"{x:,.{d}f}" if isinstance(x, (int, float)) else "-"

    context = {
        "report_id": uuid.uuid4().hex[:10].upper(),
        "generated": datetime.now().strftime("%d %b %Y, %H:%M"),
        "sample_id": sample_id, "sex": sex, "indication": indication,
        "patient_terms": data.get("patient_terms", []),
        "resources": {**data.get("resources", {}), "wesinterp": __version__},
        "findings": findings,
        "cnv": select_cnvs(data),
        "n_variants": len(data["variants"]),
        "n_candidates": len(data.get("candidates", [])),
        "qc": read_qc(sample_dir, qc_sample or sample_id),
        "thresholds": DEFAULT_THRESHOLDS,
        "class_css": CLASS_CSS,
    }
    html = env.get_template("report.html.j2").render(**context)
    Path(out_html).write_text(html)
    if out_pdf:
        from weasyprint import HTML
        HTML(string=html, base_url=str(Path(out_html).parent)).write_pdf(out_pdf)
    return context
