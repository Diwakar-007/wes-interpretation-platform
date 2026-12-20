/* ExomeLens frontend: hash router + three views (new analysis, analyses list, job/results). No build step. */
"use strict";

const $ = (sel, root = document) => root.querySelector(sel);
const view = $("#view");
const CLASS_CSS = { "Pathogenic": "p", "Likely pathogenic": "lp", "Uncertain significance": "vus", "Likely benign": "lb", "Benign": "b" };
const CLASS_ORDER = ["Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign"];
const SHORT = { "Pathogenic": "P", "Likely pathogenic": "LP", "Uncertain significance": "VUS", "Likely benign": "LB", "Benign": "B" };
let pollTimer = null;
let CONFIG = { public: false, modes: ["vcf", "fastq"] };

/* Hosted mode: each browser keeps the IDs of the jobs it created; the server lists only those. */
const MY_JOBS = "exomelens.jobs";
const myJobs = () => { try { return JSON.parse(localStorage.getItem(MY_JOBS) || "[]"); } catch (_) { return []; } };
const rememberJob = id => {
  try { localStorage.setItem(MY_JOBS, JSON.stringify([id, ...myJobs().filter(x => x !== id)].slice(0, 50))); }
  catch (_) { /* private browsing: the job link still works */ }
};

function esc(s) {
  return String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
}
const badge = cls => `<span class="badge ${CLASS_CSS[cls] || ""}">${esc(cls)}</span>`;
const fmtAF = x => x == null ? '<span class="muted">absent</span>' : (x < 0.001 ? x.toExponential(1) : x.toFixed(4));
const fmtTime = t => t ? new Date(t * 1000).toLocaleString([], { dateStyle: "medium", timeStyle: "short" }) : "";
const zygosity = gt => {
  const a = String(gt).split(/[\/|]/); const alt = a.filter(x => x !== "0" && x !== ".");
  if (a.length === 1) return alt.length ? "Hemizygous" : "Ref";
  return alt.length === 2 ? "Homozygous" : alt.length ? "Heterozygous" : "Ref";
};
const vkey = v => `${v.chrom}-${v.pos}-${v.ref}-${v.alt}`;

/* Static showcase (no server): index.html sets window.EXOMELENS_STATIC and pre-computed JSON files are laid out
   under api/ exactly like the API paths (api/jobs/<id>/job.json, results.json, report.pdf, ...). */
const STATIC = !!window.EXOMELENS_STATIC;
const DEMO_ID = "cf0000000001";
function staticPath(path) {
  const p = path.split("?")[0];
  if (p === "api/config" || p === "api/jobs") return `${p}.json`;
  if (p === "api/demo") return `api/jobs/${DEMO_ID}/job.json`;
  if (/^api\/jobs\/[0-9a-f]{12}$/.test(p)) return `${p}/job.json`;
  if (/^api\/jobs\/[0-9a-f]{12}\/results$/.test(p)) return `${p}.json`;
  return p;
}

async function api(path, opts = {}) {
  const r = await fetch(STATIC ? staticPath(path) : path, STATIC ? {} : opts);
  if (!r.ok) {
    let msg = `${r.status} ${r.statusText}`;
    try { msg = (await r.json()).detail || msg; } catch (_) { /* not JSON */ }
    throw new Error(msg);
  }
  return r.json();
}

/* ------------------------------------------------------------------ router */
function route() {
  clearInterval(pollTimer);
  closeDrawer(false);
  const hash = location.hash || "#/";
  document.querySelectorAll("[data-nav]").forEach(a => a.classList.toggle("active",
    (a.dataset.nav === "new" && hash === "#/") || (a.dataset.nav === "jobs" && hash.startsWith("#/jobs"))));
  // #/job/<id> or #/job/<id>/v/<chrom-pos-ref-alt|gene> (deep link to one variant's evidence panel)
  const m = hash.match(/^#\/job\/([0-9a-f]{12})(?:\/v\/(.+))?$/);
  if (m) return renderJob(m[1], m[2] ? decodeURIComponent(m[2]) : null);
  if (hash.startsWith("#/jobs")) return renderJobs();
  return renderNew();
}
window.addEventListener("hashchange", route);

/* ------------------------------------------------------------------ new analysis */
function renderShowcase() {
  const ex = CONFIG.examples || [];
  view.innerHTML = `
  <div class="page-head"><div>
    <h1>Exome interpretation, end to end</h1>
    <div class="muted">ExomeLens turns sequencing data and a patient's phenotype into ACMG/AMP-classified, phenotype-ranked
      variants and a PDF report. These are real results from the pipeline, pre-computed so they open instantly.</div>
  </div></div>
  <div class="grid-2">
    <div class="stack">
      ${ex.map(e => `<a class="card showcase" href="#/job/${e.id}">
        <div class="muted" style="font-size:12px;text-transform:uppercase;letter-spacing:.04em">${esc(e.kicker)}</div>
        <h2 style="margin:4px 0 6px">${esc(e.title)}</h2>
        <div class="muted">${esc(e.text)}</div>
        <div style="margin-top:10px;font-weight:600">Open results →</div></a>`).join("")}
    </div>
    <div class="stack">
      <div class="card">
        <h2>Validation</h2>
        <ul class="steps" style="padding-left:18px">${(CONFIG.validation || []).map(v => `<li>${esc(v)}</li>`).join("")}</ul>
        <a href="https://github.com/Diwakar-007/wes-interpretation-platform#validation" target="_blank" rel="noopener">Methods and full results →</a>
      </div>
      <div class="card">
        <h2>Run it on your own data</h2>
        <p class="muted" style="margin-top:0">The full platform (FASTQ or VCF upload, live analysis) runs on a 16 GB laptop.
          This showcase is a static copy of its results.</p>
        <a class="btn btn-primary" href="https://github.com/Diwakar-007/wes-interpretation-platform#quick-start" target="_blank" rel="noopener">Install from GitHub</a>
      </div>
      <div class="card">
        <h2>What happens</h2>
        <ol class="steps">
          <li><b>FASTQ:</b> fastp → BWA-MEM → MarkDuplicates → BQSR → HaplotypeCaller → hard filters (GATK, GRCh38)</li>
          <li><b>Annotation:</b> Ensembl VEP 116, MANE transcripts, gnomAD v4.1, ClinVar, REVEL, AlphaMissense, SpliceAI</li>
          <li><b>ACMG/AMP:</b> PVS1, PS1, PM1, PM5, PM2, PM4, PP2, PP3/BP4, BA1, BS1, BP3, BP7 with the Bayesian points system; ClinVar expert-panel classifications reused</li>
          <li><b>Ranking:</b> HPO semantic similarity × variant class × inheritance/zygosity fit</li>
          <li><b>Report:</b> PDF with evidence, QC, methods and limitations</li>
        </ol>
      </div>
    </div>
  </div>`;
}

function renderNew() {
  if (STATIC) return renderShowcase();
  const state = { mode: "vcf", terms: [] };
  view.innerHTML = `
  <div class="page-head"><div>
    <h1>New analysis</h1>
    <div class="muted">${CONFIG.public
      ? "Upload a GRCh38 VCF, describe the patient's phenotype, and get ACMG-classified, phenotype-ranked variants with a PDF report in a few minutes."
      : "Upload a VCF (minutes) or paired FASTQ files (hours), describe the patient's phenotype, and get ACMG-classified, phenotype-ranked variants with a PDF report."}</div>
  </div></div>
  ${CONFIG.public ? `<div class="alert vus" style="margin-bottom:16px;font-size:13px"><b>Public demo server.</b>
    Do not upload identifiable patient data. Use public test data such as GIAB or 1000 Genomes samples.
    Uploads and results are deleted automatically after ${CONFIG.job_ttl_hours} hours. Only this browser can see its analyses.
    Limits: ${CONFIG.max_vcf_mb} MB and ${CONFIG.max_variants.toLocaleString()} variants per VCF; FASTQ analysis needs a
    <a href="https://github.com/Diwakar-007/wes-interpretation-platform#quick-start" target="_blank" rel="noopener">local install</a>.
    ${CONFIG.annotation_note ? `<div style="margin-top:6px">${esc(CONFIG.annotation_note)}</div>` : ""}</div>` : ""}
  <div class="grid-2">
    <form id="form" class="card stack" novalidate>
      <div ${CONFIG.modes.length < 2 ? "hidden" : ""}>
        <span class="field-label">Input type</span>
        <div class="seg" role="group" aria-label="Input type">
          <button type="button" data-mode="vcf" aria-pressed="true">VCF</button>
          <button type="button" data-mode="fastq" aria-pressed="false">FASTQ</button>
        </div>
      </div>
      <div id="files"></div>
      <div class="row">
        <label class="field"><span>Sample ID</span><input type="text" name="sample_id" value="PATIENT01" maxlength="40" required></label>
        <label class="field"><span>Sex</span>
          <select name="sex"><option>Not provided</option><option>Female</option><option>Male</option></select></label>
      </div>
      <label class="field"><span>Clinical indication</span>
        <textarea name="indication" maxlength="500" placeholder="e.g. Global developmental delay and seizures from 6 months"></textarea></label>
      <div class="hpo">
        <label class="field"><span>Phenotype (HPO terms)</span>
          <input type="text" id="hpo-input" placeholder="Type a symptom, e.g. seizure, hypotonia, cardiomyopathy…" autocomplete="off"
                 role="combobox" aria-expanded="false" aria-controls="hpo-suggest"></label>
        <div id="hpo-suggest" class="suggest" role="listbox" hidden></div>
        <div id="chips" class="chips"></div>
        <div class="hint">Specific terms rank genes better than broad ones ("Focal seizure" beats "Abnormality of the nervous system").</div>
      </div>
      <div id="form-error" class="alert error" hidden></div>
      <div class="row" style="align-items:center">
        <button class="btn btn-primary" type="submit" id="submit" style="flex:0 0 auto">Start analysis</button>
        <span id="upload-status" class="muted" style="flex:1 1 auto"></span>
      </div>
    </form>
    <div class="stack">
      <div class="card">
        <h2>Try it in one click</h2>
        <p class="muted" style="margin-top:0">Runs a simulated cystic fibrosis case (homozygous CFTR p.Phe508del plus three well-known variants) through annotation, ACMG classification, phenotype ranking and report generation.</p>
        <button class="btn btn-ghost" id="demo">▶ Run demo case</button>
      </div>
      <div class="card">
        <h2>What happens</h2>
        <ol class="steps">
          <li><b>FASTQ only:</b> fastp → BWA-MEM → MarkDuplicates → BQSR → HaplotypeCaller → hard filters (GATK best practices, GRCh38)</li>
          <li><b>Annotation:</b> Ensembl VEP 116, MANE transcripts, gnomAD v4.1, ClinVar, REVEL, AlphaMissense${CONFIG.spliceai ? ", SpliceAI (rare variants, scored locally: adds minutes per exome-sized VCF)" : ""}</li>
          ${CONFIG.cnv ? `<li><b>CNVs (FASTQ only):</b> exon deletions/duplications with ExomeDepth against an Agilent SureSelect v5 reference panel, classified with the ACMG/ClinGen CNV standards; reported only if the sample's depth profile matches the panel (other capture kits fail this check)</li>` : ""}
          <li><b>ACMG/AMP:</b> PVS1, PS1, PM1, PM5, PM2, PM4, PP2, PP3/BP4, BA1, BS1, BP3, BP7 combined with the Bayesian points system; ClinVar expert-panel classifications reused</li>
          <li><b>Ranking:</b> HPO semantic similarity × variant class × inheritance/zygosity fit</li>
          <li><b>Report:</b> PDF with evidence, QC, methods and limitations</li>
        </ol>
      </div>
    </div>
  </div>`;

  const files = $("#files");
  const drop = (name, title, accept, sub) => `
    <label class="drop" data-drop="${name}">
      <input type="file" name="${name}" accept="${accept}">
      <span class="title">${title}</span><span class="sub">${sub}</span>
    </label>`;
  function renderFiles() {
    files.innerHTML = state.mode === "vcf"
      ? `<span class="field-label">VCF file</span>${drop("vcf", "Drop a VCF here or click to browse", ".vcf,.gz,.bgz", "GRCh38 · .vcf or .vcf.gz · single sample, or a joint trio VCF")}
         <details style="margin-top:10px">
           <summary>Trio analysis (optional)</summary>
           <div class="row" style="margin-top:8px">
             <label class="field"><span>Father sample ID</span><input type="text" name="father_id" maxlength="40" autocomplete="off" placeholder="as in the VCF header"></label>
             <label class="field"><span>Mother sample ID</span><input type="text" name="mother_id" maxlength="40" autocomplete="off" placeholder="as in the VCF header"></label>
           </div>
           <div class="hint">Upload one jointly genotyped VCF holding all three people. The Sample ID below must be the child's sample name in that VCF. Leave both blank for a single-sample analysis.</div>
         </details>`
      : `<span class="field-label">Paired-end FASTQ</span>
         <div class="row">${drop("fastq_1", "Read 1 (R1)", ".gz,.fastq,.fq", ".fastq.gz")}${drop("fastq_2", "Read 2 (R2)", ".gz,.fastq,.fq", ".fastq.gz")}</div>
         <div style="margin-top:10px">${drop("bed", "Capture targets BED (optional)", ".bed", "Exome kit target regions. Without it, the chr21 demo region is used.")}</div>
         <div class="hint">FASTQ analysis runs the full GATK pipeline: expect several hours for a whole exome on a laptop.</div>`;
    files.querySelectorAll(".drop").forEach(wireDrop);
  }
  function wireDrop(el) {
    const input = $("input", el);
    const show = () => {
      const f = input.files[0];
      el.classList.toggle("has-file", !!f);
      if (f) $(".sub", el).textContent = `${f.name} · ${(f.size / 1e6).toFixed(1)} MB`;
    };
    input.addEventListener("change", show);
    ["dragenter", "dragover"].forEach(e => el.addEventListener(e, ev => { ev.preventDefault(); el.classList.add("over"); }));
    ["dragleave", "drop"].forEach(e => el.addEventListener(e, ev => { ev.preventDefault(); el.classList.remove("over"); }));
    el.addEventListener("drop", ev => { if (ev.dataTransfer.files.length) { input.files = ev.dataTransfer.files; show(); } });
  }
  view.querySelectorAll("[data-mode]").forEach(b => b.addEventListener("click", () => {
    state.mode = b.dataset.mode;
    view.querySelectorAll("[data-mode]").forEach(x => x.setAttribute("aria-pressed", x === b));
    renderFiles();
  }));
  renderFiles();

  /* HPO autocomplete */
  const input = $("#hpo-input"), box = $("#hpo-suggest"), chips = $("#chips");
  let results = [], active = -1, timer = null, seq = 0;
  const renderChips = () => {
    chips.innerHTML = state.terms.map((t, i) =>
      `<span class="chip">${esc(t.name)} <span class="mono">${esc(t.id)}</span><button type="button" data-rm="${i}" aria-label="Remove ${esc(t.name)}">×</button></span>`).join("");
  };
  chips.addEventListener("click", e => { const i = e.target.dataset.rm; if (i !== undefined) { state.terms.splice(+i, 1); renderChips(); } });
  const closeBox = () => { box.hidden = true; input.setAttribute("aria-expanded", "false"); active = -1; };
  const pick = i => {
    const t = results[i]; if (!t) return;
    if (!state.terms.some(x => x.id === t.id)) state.terms.push(t);
    renderChips(); input.value = ""; closeBox(); input.focus();
  };
  const renderBox = () => {
    if (!results.length) { box.innerHTML = `<div class="muted">No matching phenotype terms</div>`; }
    else box.innerHTML = results.map((t, i) => `<div role="option" data-i="${i}" aria-selected="${i === active}"><span>${esc(t.name)}</span><span class="mono muted">${esc(t.id)}</span></div>`).join("");
    box.hidden = false; input.setAttribute("aria-expanded", "true");
  };
  input.addEventListener("input", () => {
    clearTimeout(timer);
    const q = input.value.trim();
    if (q.length < 2) return closeBox();
    timer = setTimeout(async () => {
      const my = ++seq;
      try { const r = await api(`api/hpo/search?q=${encodeURIComponent(q)}`); if (my === seq) { results = r; active = r.length ? 0 : -1; renderBox(); } }
      catch (e) { box.innerHTML = `<div class="muted">Search failed: ${esc(e.message)}</div>`; box.hidden = false; }
    }, 220);
  });
  input.addEventListener("keydown", e => {
    if (box.hidden) return;
    if (e.key === "ArrowDown") { active = Math.min(active + 1, results.length - 1); renderBox(); e.preventDefault(); }
    else if (e.key === "ArrowUp") { active = Math.max(active - 1, 0); renderBox(); e.preventDefault(); }
    else if (e.key === "Enter") { e.preventDefault(); pick(active); }
    else if (e.key === "Escape") closeBox();
  });
  box.addEventListener("mousedown", e => { const el = e.target.closest("[data-i]"); if (el) { e.preventDefault(); pick(+el.dataset.i); } });
  input.addEventListener("blur", () => setTimeout(closeBox, 120));

  /* submit with upload progress (FASTQ files can be GBs) */
  $("#form").addEventListener("submit", e => {
    e.preventDefault();
    const form = e.target, err = $("#form-error"), btn = $("#submit"), status = $("#upload-status");
    err.hidden = true;
    const fd = new FormData();
    fd.append("mode", state.mode);
    ["sample_id", "sex", "indication"].forEach(n => fd.append(n, form.elements[n].value.trim()));
    fd.append("hpo_terms", state.terms.map(t => t.id).join(","));
    if (state.mode === "vcf") ["father_id", "mother_id"].forEach(n => { const el = form.elements[n]; if (el && el.value.trim()) fd.append(n, el.value.trim()); });
    const names = state.mode === "vcf" ? ["vcf"] : ["fastq_1", "fastq_2", "bed"];
    names.forEach(n => { const f = form.querySelector(`input[name=${n}]`)?.files[0]; if (f) fd.append(n, f); });
    btn.disabled = true;
    const xhr = new XMLHttpRequest();
    xhr.open("POST", "api/jobs");
    xhr.upload.onprogress = ev => { if (ev.lengthComputable) status.textContent = `Uploading… ${Math.round(100 * ev.loaded / ev.total)}%`; };
    xhr.onload = () => {
      btn.disabled = false; status.textContent = "";
      let body = {}; try { body = JSON.parse(xhr.responseText); } catch (_) { /* ignore */ }
      if (xhr.status === 201) { rememberJob(body.id); location.hash = `#/job/${body.id}`; }
      else { err.textContent = body.detail || `Upload failed (${xhr.status})`; err.hidden = false; }
    };
    xhr.onerror = () => { btn.disabled = false; status.textContent = ""; err.textContent = "Network error during upload"; err.hidden = false; };
    xhr.send(fd);
  });

  $("#demo").addEventListener("click", async ev => {
    ev.target.disabled = true;
    try { const j = await api("api/demo", { method: "POST" }); rememberJob(j.id); location.hash = `#/job/${j.id}`; }
    catch (e) { ev.target.disabled = false; alertError(e.message); }
  });
}

function alertError(msg) {
  const el = $("#form-error"); if (el) { el.textContent = msg; el.hidden = false; }
}

/* ------------------------------------------------------------------ analyses list */
async function renderJobs() {
  view.innerHTML = `<div class="page-head"><div><h1>Analyses</h1><div class="muted">${STATIC ? "Pre-computed example analyses." : "Jobs run one at a time, in order."}${CONFIG.public ? " Only analyses started from this browser are listed." : ""}</div></div>
    ${STATIC ? "" : `<a class="btn btn-primary" href="#/">New analysis</a>`}</div><div class="card" id="jobs"><span class="spinner"></span></div>`;
  const draw = async () => {
    try {
      const jobs = await api(CONFIG.public ? `api/jobs?ids=${myJobs().join(",")}` : "api/jobs");
      $("#jobs").innerHTML = !jobs.length ? `<div class="empty">No analyses yet. <a href="#/">Start one</a> or run the demo.</div>` : `
        <div class="table-wrap"><table><thead><tr><th>Sample</th><th>Input</th><th>Status</th><th>Step</th><th>Phenotypes</th><th>Submitted</th><th></th></tr></thead><tbody>
        ${jobs.map(j => `<tr class="click" data-id="${j.id}">
          <td><b>${esc(j.sample_id)}</b></td><td>${j.mode.toUpperCase()}</td>
          <td><span class="status ${j.status}">${j.status}</span></td>
          <td class="muted">${esc(j.status === "failed" ? j.error : j.step)}</td>
          <td>${j.hpo_terms.length}</td><td class="muted">${fmtTime(j.created)}</td>
          <td>${j.has_report ? `<a href="api/jobs/${j.id}/report.pdf" target="_blank" onclick="event.stopPropagation()">PDF</a>` : ""}</td></tr>`).join("")}
        </tbody></table></div>`;
      $("#jobs").querySelectorAll("tr[data-id]").forEach(tr => tr.addEventListener("click", () => location.hash = `#/job/${tr.dataset.id}`));
    } catch (e) { $("#jobs").innerHTML = `<div class="alert error">${esc(e.message)}</div>`; }
  };
  await draw();
  if (!STATIC) pollTimer = setInterval(draw, 5000);
}

/* ------------------------------------------------------------------ job page */
async function renderJob(id, variantRef = null) {
  view.innerHTML = `<div class="card"><span class="spinner"></span> Loading…</div>`;
  let job;
  try { job = await api(`api/jobs/${id}`); }
  catch (e) { view.innerHTML = `<div class="alert error">${esc(e.message)}</div>`; return; }

  const header = j => `
    <div class="page-head">
      <div>
        <div class="muted" style="font-size:12px">${STATIC ? `<a href="#/">← Examples</a>` : `<a href="#/jobs">← Analyses</a>`}</div>
        <h1>${esc(j.sample_id)} <span class="status ${j.status}" style="font-size:13px;vertical-align:middle">${j.status}</span></h1>
        <div class="meta-line"><span>${j.mode.toUpperCase()} input</span><span>Sex: ${esc(j.sex || "Not provided")}</span>
          <span>${STATIC ? "Computed" : "Submitted"} ${fmtTime(j.created)}</span></div>
      </div>
      <div class="actions">
        ${j.has_report ? `<a class="btn btn-primary" href="api/jobs/${j.id}/report.pdf" target="_blank">Download PDF report</a>
          <a class="btn btn-ghost" href="api/jobs/${j.id}/report.html" target="_blank">HTML report</a>
          <a class="btn btn-ghost" href="api/jobs/${j.id}/variants.tsv" download>All variants (TSV)</a>` : ""}
      </div>
    </div>
    ${j.indication ? `<p class="indication"><b>Indication</b>${esc(j.indication)}</p>` : ""}`;

  if (job.status !== "done") {
    const drawProgress = j => {
      view.innerHTML = header(j) + `<div class="card stack">
        ${j.status === "failed"
          ? `<div class="alert error"><div class="headline">Analysis failed</div>${esc(j.error)}</div>`
          : `<div><div class="row" style="justify-content:space-between;align-items:center"><b>${esc(j.step)}</b>
              <span class="muted">${Math.round(j.progress * 100)}%</span></div>
              <div class="progress" style="margin-top:8px"><i style="width:${Math.max(2, j.progress * 100)}%"></i></div>
              <div class="hint">${j.status === "queued" ? "Waiting for earlier jobs to finish." : "This page updates automatically."}</div></div>`}
        <details ${j.status === "failed" ? "open" : ""}><summary class="muted" style="cursor:pointer">Pipeline log</summary>
          <div class="log">${esc(j.log_tail || "No output yet.")}</div></details>
      </div>`;
      const log = $(".log"); if (log) log.scrollTop = log.scrollHeight;
    };
    drawProgress(job);
    if (job.status === "failed") return;
    pollTimer = setInterval(async () => {
      try {
        const j = await api(`api/jobs/${id}`);
        const det = $("details"); const open = det && det.open;
        if (j.status === "done") { clearInterval(pollTimer); renderJob(id); return; }
        drawProgress(j); if (open) $("details").open = true;
        if (j.status === "failed") clearInterval(pollTimer);
      } catch (_) { /* keep polling */ }
    }, 3000);
    return;
  }

  let data;
  try { data = await api(`api/jobs/${id}/results`); }
  catch (e) { view.innerHTML = header(job) + `<div class="alert error">${esc(e.message)}</div>`; return; }
  renderResults(job, data, header(job));
  if (variantRef) {
    const v = data.variants.find(x => `${vkey(x)}|${x.gene}` === variantRef)
           || data.variants.find(x => vkey(x) === variantRef.split("|")[0]);
    if (v) openVariant(v, data);
  }
}

/* ------------------------------------------------------------------ results */
/* Same tiers as the PDF report (wesinterp/report/builder.py: select_findings). */
const MIN_PHENOTYPE = 0.6;
const PLP = ["Pathogenic", "Likely pathogenic"];
const SHORT_CLASS = { "Pathogenic": "P", "Likely pathogenic": "LP", "Uncertain significance": "VUS", "Likely benign": "LB", "Benign": "B" };
const shortClass = c => SHORT_CLASS[c] || c;
const PAR_X = [[10001, 2781479], [155701383, 156030895]];      // GRCh38 pseudoautosomal regions

/* A heterozygous call on chrX outside the PARs is impossible in a male: usually mis-mapped reads (e.g. from a Y homolog). */
function xHetInMale(v, job) {
  if (!job || job.sex !== "Male" || !/^(chr)?X$/.test(v.chrom)) return false;
  if (PAR_X.some(([a, b]) => v.pos >= a && v.pos <= b)) return false;
  return zygosity(v.genotype) === "Heterozygous";
}
/* Classification reused from a ClinVar expert panel / practice guideline (3-4 stars) instead of the points. */
const expertReused = v => !!v.classification_basis && v.classification_basis !== "ACMG criteria";
const engineDiffers = v => expertReused(v) && v.engine_classification && v.engine_classification !== v.classification;
const clinvarDisagrees = v => v.clinvar_concordance === "discordant" && !expertReused(v);
const variantName = v => `${v.gene} ${v.hgvsp || v.hgvsc || vkey(v)}`;

function variantNotes(v, job) {
  let html = "";
  if (expertReused(v)) {
    const auto = engineDiffers(v) ? `; automated ACMG alone: ${v.engine_classification}` : "";
    html += `<span class="chip-note expert" title="Classification taken from ${esc(v.classification_basis)}${esc(auto)}">${engineDiffers(v) ? `Expert call · rules: ${esc(shortClass(v.engine_classification))}` : "Expert-confirmed"}</span>`;
  }
  if (clinvarDisagrees(v)) {
    const sig = v.clinvar_sig || "";
    const tone = /conflicting/i.test(sig) ? "other" : /pathogenic/i.test(sig) ? "" : /benign/i.test(sig) ? "benign" : "other";
    html += `<span class="chip-note clinvar ${tone}" title="ClinVar (≥2 stars) classifies this variant differently">ClinVar: ${esc(sig.replaceAll("_", " "))}</span>`;
  }
  if (xHetInMale(v, job)) html += `<span class="chip-note qc" title="Heterozygous chrX call in a male outside the pseudoautosomal regions">QC: chrX het in male</span>`;
  return html;
}

function summarize(data, job) {
  const byKey = new Map(data.variants.map(v => [`${vkey(v)}|${v.gene}`, v]));
  const hasTerms = (data.patient_terms || []).length > 0;
  const reportable = [], unrelated = [], vusInterest = [], disagree = [], expertNotes = [];
  for (const c of data.candidates || []) {
    for (const k of c.variants) {
      const v = byKey.get(`${k}|${c.gene}`); if (!v) continue;
      const carrier = c.inheritance_fit.includes("carrier");
      const matches = !hasTerms || c.phenotype_score >= MIN_PHENOTYPE;
      if (PLP.includes(v.classification) && !carrier) (matches ? reportable : unrelated).push(c.gene);
      if (PLP.includes(v.classification) && !carrier && matches && engineDiffers(v) && !expertNotes.includes(v)) expertNotes.push(v);
      else if (v.classification === "Uncertain significance" && matches && (c.fit_weight ?? 0) >= 0.8) vusInterest.push(c.gene);
      if (clinvarDisagrees(v) && /pathogenic/i.test(v.clinvar_sig) && !/conflicting/i.test(v.clinvar_sig)
          && !PLP.includes(v.classification) && matches) disagree.push(v);
    }
  }
  const uniq = a => [...new Set(a)];
  const notes = [];
  if (hasTerms && unrelated.length)
    notes.push(`Also found: pathogenic/likely pathogenic variant(s) in ${uniq(unrelated).map(g => `<i>${esc(g)}</i>`).join(", ")}, genes that match this phenotype poorly (&lt; ${MIN_PHENOTYPE * 100}%). Unlikely to explain the referral.`);
  for (const v of expertNotes)
    notes.push(`<b>${esc(variantName(v))}</b> is classified ${esc(v.classification.toLowerCase())} by a ${esc(v.classification_basis.replace(/^ClinVar /, "ClinVar "))}. The automated rules alone give ${esc(v.engine_classification.toLowerCase())}: the decisive evidence (functional studies, affected families) is not in a VCF.`);
  for (const v of disagree)
    notes.push(`ClinVar classifies <b>${esc(variantName(v))}</b> as <b>${esc(v.clinvar_sig.replaceAll("_", " "))}</b>. The automated rules call it ${esc(v.classification.toLowerCase())}: the decisive evidence for it (functional studies, affected families) is not in a VCF.`);
  const cnvs = data.cnv && data.cnv.qc_passed ? data.cnv.calls : [];
  const cnvPlp = cnvs.filter(c => PLP.includes(c.classification) && (!hasTerms || (c.phenotype_score ?? 0) >= MIN_PHENOTYPE));
  if (cnvPlp.length)
    notes.push(`<b>Copy-number variant${cnvPlp.length > 1 ? "s" : ""}:</b> ${cnvPlp.map(c => `${esc(c.type)} of ${c.genes.map(g => `<i>${esc(g.gene)}</i>`).join(", ")} (${esc(c.classification.toLowerCase())})`).join("; ")}. See the CNV tab; confirm with an orthogonal method (MLPA, qPCR, microarray).`);
  const biallelic = cnvs.filter(c => c.flags.some(f => f.includes("biallelic")));
  if (biallelic.length)
    notes.push(`Biallelic CNV loss of a recessive gene: ${biallelic.map(c => c.genes.map(g => `<i>${esc(g.gene)}</i>`).join(", ")).join("; ")}. See the CNV tab.`);
  if (data.cnv && !data.cnv.qc_passed) notes.push(`CNVs not reported: ${esc(data.cnv.qc_message)}.`);
  const flagged = data.variants.filter(v => PLP.includes(v.classification) && xHetInMale(v, job));
  if (flagged.length)
    notes.push(`QC: ${flagged.map(v => `<b>${esc(variantName(v))}</b>`).join(", ")} ${flagged.length > 1 ? "are" : "is a"} heterozygous chrX call${flagged.length > 1 ? "s" : ""} in a male, which is biologically implausible outside the pseudoautosomal regions. Likely mis-mapped reads; confirm before reporting.`);

  if (!hasTerms) {
    const plp = uniq(reportable);
    return { cls: plp.length ? "vus" : "negative", genes: plp, notes,
             head: plp.length ? `No phenotype provided: ${plp.length} gene(s) with P/LP variants listed for review, not interpreted against a clinical picture`
                              : "No phenotype provided and no P/LP variants" };
  }
  if (reportable.length) return { cls: "positive", head: "Positive: pathogenic / likely pathogenic variant(s) in phenotype-relevant gene(s)", genes: uniq(reportable), notes };
  if (cnvPlp.length) return { cls: "positive", head: "Positive: pathogenic / likely pathogenic copy-number variant(s)", genes: uniq(cnvPlp.flatMap(c => c.genes.map(g => g.gene))), notes };
  if (vusInterest.length) return { cls: "vus", head: "Uncertain: variant(s) of uncertain significance in strongly phenotype-matched gene(s)", genes: uniq(vusInterest), notes };
  return { cls: "negative", head: "Negative: no reportable variants identified", genes: [], notes };
}

function renderResults(job, data, headerHtml) {
  data._job = job;
  const sum = summarize(data, job);
  const counts = data.class_counts || Object.fromEntries(CLASS_ORDER.map(c => [c, data.variants.filter(v => v.classification === c).length]));
  view.innerHTML = headerHtml + `
    <div class="alert ${sum.cls}"><div class="headline">${esc(sum.head)}</div>
      ${sum.genes.length ? `Gene(s): <b><i>${sum.genes.map(esc).join(", ")}</i></b>. ` : ""}
      ${sum.cls === "negative" ? "No variant met the reporting criteria. This does not exclude a genetic cause." : "Review the evidence below before any interpretation."}
      ${sum.notes.length ? `<ul class="summary-notes">${sum.notes.map(n => `<li>${n}</li>`).join("")}</ul>` : ""}</div>
    <div class="row" style="margin-top:14px">
      ${CLASS_ORDER.map(c => `<div class="card" style="padding:12px 14px"><div style="font-size:1.5rem;font-weight:700">${(counts[c] || 0).toLocaleString()}</div>${badge(c)}</div>`).join("")}
    </div>
    ${data.trio ? trioCard(data.trio) : ""}
    ${(data.patient_terms || []).length ? `<div class="chips" style="margin-top:14px">${data.patient_terms.map(t => `<span class="chip" style="padding-right:10px">${esc(t.name)} <span class="mono">${esc(t.id)}</span></span>`).join("")}</div>` : ""}
    <div class="tabs" role="tablist">
      <button role="tab" data-tab="cand" aria-selected="true">Candidate genes (${(data.candidates || []).length})</button>
      <button role="tab" data-tab="var" aria-selected="false">Variants (${data.variants.length})</button>
      ${data.cnv ? `<button role="tab" data-tab="cnv" aria-selected="false">CNVs (${data.cnv.qc_passed ? data.cnv.calls.length : "QC failed"})</button>` : ""}
    </div>
    <div id="tab"></div>
    <p class="hint">Showing ${data.benign_hidden ? "non-benign coding/splice and candidate-gene" : "coding, splice and candidate-gene"} variants (${data.variants.length.toLocaleString()} of ${data.total_records.toLocaleString()} annotated records). The full table is in the TSV download.</p>`;

  const tab = $("#tab");
  const show = which => {
    view.querySelectorAll("[data-tab]").forEach(b => b.setAttribute("aria-selected", b.dataset.tab === which));
    if (which === "cand") renderCandidates(tab, data);
    else if (which === "cnv") renderCnvs(tab, data);
    else renderVariantTable(tab, data);
  };
  view.querySelectorAll("[data-tab]").forEach(b => b.addEventListener("click", () => show(b.dataset.tab)));
  show("cand");
}

const INH_ORDER = ["de novo", "paternal", "maternal", "both parents", "Mendelian error", "unknown"];
function trioCard(t) {
  const inh = t.inheritance || {};
  const rate = t.mendelian_error_rate;
  const qcBad = rate != null && rate > 0.02;
  return `<div class="card" style="margin-top:14px;padding:12px 14px">
    <b>Trio analysis</b> <span class="muted">· proband ${esc(t.proband)}, father ${esc(t.father)}, mother ${esc(t.mother)}</span>
    <div class="muted" style="font-size:12px;margin-top:4px">Inheritance of the child's variant sites:</div>
    <div style="margin-top:2px;display:flex;gap:6px 22px;flex-wrap:wrap">
      ${INH_ORDER.filter(k => inh[k]).map(k => `<span><b>${inh[k].toLocaleString()}</b> ${esc(k)}</span>`).join("")}
    </div>
    <div class="muted" style="font-size:12px;margin-top:6px">
      PM6 (assumed de novo) added to ${t.pm6} variant(s), PM3 (in trans with a pathogenic variant) to ${t.pm3}.
      ${rate != null ? `Mendelian errors: ${t.mendelian_errors.toLocaleString()} of ${t.sites.toLocaleString()} confident sites (${(100 * rate).toFixed(2)}%)` : "Mendelian error rate not available"}${qcBad ? ` <b style="color:var(--p)">⚠ above 2%: check the sample IDs and that this is a real trio.</b>` : "."}
      ${t.phenotype_used ? "" : " No phenotype given: PM6 needs a phenotype that fits the gene, so it was not applied."}
    </div></div>`;
}
const inhTag = v => v.inheritance ? `<span class="muted" style="font-size:11px" title="${esc(v.inheritance_note || "")}">${v.inheritance === "de novo" ? "<b>de novo</b>" : esc(v.inheritance)}</span>` : "";

function renderCandidates(el, data) {
  const cands = data.candidates || [];
  const byKey = new Map(data.variants.map(v => [`${vkey(v)}|${v.gene}`, v]));
  const hasTerms = (data.patient_terms || []).length > 0;
  if (!cands.length) { el.innerHTML = `<div class="card empty">No candidate genes: no rare coding/splice variant that is not benign.</div>`; return; }
  el.innerHTML = `<div class="card" style="padding:0"><div class="table-wrap"><table>
    <thead><tr><th>#</th><th>Gene</th><th>Score</th><th>Phenotype match</th><th>Inheritance</th><th>Fit</th><th>Variants</th></tr></thead><tbody>
    ${cands.slice(0, 100).map((c, i) => {
      const vs = c.variants.map(k => byKey.get(`${k}|${c.gene}`)).filter(Boolean);
      return `<tr>
        <td class="muted">${i + 1}</td><td class="gene">${esc(c.gene)}</td>
        <td><div class="bar" title="${c.score}"><i style="width:${Math.min(100, c.score * 100)}%"></i></div><span class="muted" style="font-size:11px">${c.score.toFixed(3)}</span></td>
        <td>${hasTerms ? `${Math.round(c.phenotype_score * 100)}%<div class="muted" style="font-size:11px;max-width:260px">${esc([...new Set((c.matched_phenotypes || []).filter(m => m.ic > 0).map(m => m.matched_name))].slice(0, 3).join(", "))}</div>`
                        : `<span class="muted" title="No phenotype terms were given">n/a</span>`}</td>
        <td>${esc((c.inheritance || []).join("/") || "?")}</td>
        <td class="muted" style="max-width:200px">${esc(c.inheritance_fit)}</td>
        <td>${vs.map(v => `<div><a href="#" data-v="${esc(vkey(v))}|${esc(v.gene)}">${esc(v.hgvsp || v.hgvsc || vkey(v))}</a> ${badge(v.classification)} <span class="muted">${zygosity(v.genotype)}</span> ${inhTag(v)}${variantNotes(v, data._job)}</div>`).join("")}</td>
      </tr>`;
    }).join("")}</tbody></table></div></div>`;
  el.querySelectorAll("a[data-v]").forEach(a => a.addEventListener("click", e => { e.preventDefault(); openVariant(byKey.get(a.dataset.v), data); }));
}

function renderCnvs(el, data) {
  const cnv = data.cnv;
  if (!cnv.qc_passed) { el.innerHTML = `<div class="alert vus">CNVs not reported: ${esc(cnv.qc_message)}.</div>`; return; }
  const hasTerms = (data.patient_terms || []).length > 0;
  const head = `<p class="hint" style="margin-top:0">Exon-level read-depth calls (ExomeDepth), classified with the ACMG/ClinGen CNV standards using gene content and dosage sensitivity only: without a population CNV database, common benign CNVs stay "uncertain". QC: ${esc(cnv.qc_message)}. Confirm any CNV with MLPA, qPCR or a microarray.</p>`;
  if (!cnv.calls.length) { el.innerHTML = head + `<div class="card empty">No CNVs called.</div>`; return; }
  const loc = c => `${c.chrom}:${c.start.toLocaleString()}-${c.end.toLocaleString()}`;
  el.innerHTML = head + `<div class="card" style="padding:0"><div class="table-wrap"><table>
    <thead><tr><th>CNV</th><th>Genes</th><th>Copy number</th><th>Class</th>${hasTerms ? "<th>Phenotype</th>" : ""}<th>Evidence</th></tr></thead><tbody>
    ${cnv.calls.map(c => `<tr>
      <td><b>${esc(c.type)}</b><div class="mono" style="font-size:11px">${esc(loc(c))}</div><div class="muted" style="font-size:11px">${c.nexons} exon${c.nexons === 1 ? "" : "s"} · BF ${c.bf}</div></td>
      <td>${c.genes.slice(0, 6).map(g => `<div><span class="gene">${esc(g.gene)}</span> <span class="muted" style="font-size:11px">${esc(g.exons)}</span></div>`).join("")}${c.genes.length > 6 ? `<div class="muted">+${c.genes.length - 6} more</div>` : ""}</td>
      <td>${esc(c.copy_number)}<div class="muted" style="font-size:11px">ratio ${c.ratio}</div></td>
      <td>${badge(c.classification)}<div class="muted" style="font-size:11px">${c.points} points</div></td>
      ${hasTerms ? `<td>${c.phenotype_score != null ? Math.round(c.phenotype_score * 100) + "%" : "-"}</td>` : ""}
      <td style="max-width:380px">${c.evidence.map(e => `<div><b>${esc(e.code)}</b> (${e.points}) ${esc(e.reason)}</div>`).join("") || `<span class="muted">No dosage evidence scored</span>`}
        ${c.flags.map(f => `<div class="muted" style="font-size:11px">⚑ ${esc(f)}</div>`).join("")}</td>
    </tr>`).join("")}</tbody></table></div></div>`;
}

function renderVariantTable(el, data) {
  const st = { classes: new Set(["Pathogenic", "Likely pathogenic", "Uncertain significance"]), q: "", sort: "class", dir: 1, page: 0 };
  const PAGE = 50;
  el.innerHTML = `
    <div class="toolbar">
      <input type="text" id="vq" placeholder="Search gene, HGVS, rsID${data.trio ? ", inheritance (e.g. de novo)" : ""}…">
      ${CLASS_ORDER.map(c => `<button class="filter-chip" data-cls="${c}" aria-pressed="${st.classes.has(c)}">${SHORT[c]}</button>`).join("")}
    </div>
    <div class="card" style="padding:0"><div class="table-wrap"><table>
      <thead><tr>
        <th class="sortable" data-sort="gene">Gene</th><th>Variant</th><th>Consequence</th><th>Zygosity</th>${data.trio ? `<th class="sortable" data-sort="inh">Inheritance</th>` : ""}
        <th class="sortable" data-sort="af">gnomAD AF</th><th class="sortable" data-sort="revel">REVEL</th><th>ClinVar</th>
        <th>ACMG criteria</th><th class="sortable" data-sort="class">Class</th></tr></thead>
      <tbody id="vbody"></tbody></table></div></div>
    <div class="pager"><span id="vcount"></span><span><button class="btn btn-ghost btn-sm" id="prev">‹ Prev</button> <button class="btn btn-ghost btn-sm" id="next">Next ›</button></span></div>`;

  const sorters = {
    gene: (a, b) => a.gene.localeCompare(b.gene),
    af: (a, b) => (a.popmax_af ?? -1) - (b.popmax_af ?? -1),
    revel: (a, b) => (b.revel ?? -1) - (a.revel ?? -1),
    class: (a, b) => CLASS_ORDER.indexOf(a.classification) - CLASS_ORDER.indexOf(b.classification) || b.points - a.points,
    inh: (a, b) => (INH_ORDER.indexOf(a.inheritance) >>> 0) - (INH_ORDER.indexOf(b.inheritance) >>> 0),
  };
  const ncol = data.trio ? 10 : 9;
  const draw = () => {
    const q = st.q.toLowerCase();
    let rows = data.variants.filter(v => st.classes.has(v.classification) &&
      (!q || [v.gene, v.hgvsc, v.hgvsp, v.rsid, vkey(v), v.inheritance].some(x => String(x || "").toLowerCase().includes(q))));
    rows.sort((a, b) => st.dir * sorters[st.sort](a, b));
    const pages = Math.max(1, Math.ceil(rows.length / PAGE)); st.page = Math.min(st.page, pages - 1);
    const slice = rows.slice(st.page * PAGE, st.page * PAGE + PAGE);
    $("#vbody").innerHTML = slice.length ? slice.map((v, i) => `<tr class="click" data-i="${st.page * PAGE + i}">
      <td class="gene">${esc(v.gene || "-")}</td>
      <td><div>${esc(v.hgvsp || v.hgvsc || "")}</div><div class="muted mono" style="font-size:11px">${esc(vkey(v))}</div></td>
      <td>${esc((v.consequence || []).join(", ").replaceAll("_", " "))}</td>
      <td>${zygosity(v.genotype)}${xHetInMale(v, data._job) ? variantNotes({ ...v, clinvar_concordance: "" }, data._job) : ""}</td>${data.trio ? `<td>${inhTag(v) || '<span class="muted">-</span>'}</td>` : ""}<td>${fmtAF(v.popmax_af)}</td><td>${v.revel ?? "-"}</td>
      <td style="max-width:150px">${esc((v.clinvar_sig || "").replaceAll("_", " ")) || '<span class="muted">-</span>'}</td>
      <td>${(v.evidence || []).map(e => `<span class="crit ${e.points < 0 ? "ben" : "path"}">${esc(e.code)}</span>`).join("") || '<span class="muted">none</span>'}</td>
      <td>${badge(v.classification)}</td></tr>`).join("")
      : `<tr><td colspan="${ncol}" class="empty">No variants match these filters.</td></tr>`;
    $("#vcount").textContent = `${rows.length} variants · page ${st.page + 1} of ${pages}`;
    $("#prev").disabled = st.page === 0; $("#next").disabled = st.page >= pages - 1;
    $("#vbody").querySelectorAll("tr[data-i]").forEach(tr => tr.addEventListener("click", () => openVariant(rows[+tr.dataset.i], data)));
  };
  $("#vq").addEventListener("input", e => { st.q = e.target.value; st.page = 0; draw(); });
  el.querySelectorAll("[data-cls]").forEach(b => b.addEventListener("click", () => {
    st.classes.has(b.dataset.cls) ? st.classes.delete(b.dataset.cls) : st.classes.add(b.dataset.cls);
    b.setAttribute("aria-pressed", st.classes.has(b.dataset.cls)); st.page = 0; draw();
  }));
  el.querySelectorAll("[data-sort]").forEach(th => th.addEventListener("click", () => {
    st.dir = st.sort === th.dataset.sort ? -st.dir : 1; st.sort = th.dataset.sort; draw();
  }));
  $("#prev").addEventListener("click", () => { st.page--; draw(); });
  $("#next").addEventListener("click", () => { st.page++; draw(); });
  draw();
}

/* ------------------------------------------------------------------ variant drawer */
/* ClinVar CLNDN after VEP: VEP turns every ',' and '|' into '&'. In ClinVar a comma inside a condition name is
   always followed by '_' (its space), so '&_' is a comma within a name and a bare '&' separates conditions. */
function diseaseList(raw, shown = 4) {
  const skip = /^(not provided|not specified|see cases)$/i;
  const names = [...new Set(String(raw || "").replaceAll("&_", ",_").split(/[&|]/).map(s => s.replaceAll("_", " ").trim())
    .filter(s => s && !skip.test(s)))];
  if (!names.length) return "";
  const more = names.length - shown;
  return `<ul class="disease-list">${names.slice(0, shown).map(n => `<li>${esc(n)}</li>`).join("")}</ul>`
    + (more > 0 ? `<details class="muted" style="font-size:12px"><summary>+${more} more condition${more > 1 ? "s" : ""}</summary>
         <ul class="disease-list">${names.slice(shown).map(n => `<li>${esc(n)}</li>`).join("")}</ul></details>` : "");
}

function openVariant(v, data) {
  if (!v) return;
  const cand = (data.candidates || []).find(c => c.gene === v.gene);
  const link = data._job ? `#/job/${data._job.id}/v/${encodeURIComponent(`${vkey(v)}|${v.gene}`)}` : "#";
  $("#drawer-body").innerHTML = `
    <h2 id="drawer-title" style="margin-right:30px"><span class="gene">${esc(v.gene)}</span> ${esc(v.hgvsp || v.hgvsc)}</h2>
    <div>${badge(v.classification)} <span class="muted">${expertReused(v) ? `from ${esc(v.classification_basis)} · automated rules: ${esc(v.engine_classification || v.classification)}, ` : ""}${v.points >= 0 ? "+" : ""}${v.points} points</span></div>
    ${engineDiffers(v) ? `<div class="alert" style="margin-top:12px;font-size:13px;background:#eef2ff;border-color:#c7d2fe"><b>Expert classification reused.</b> ClinVar holds a ${esc(v.classification_basis.replace(/^ClinVar /, ""))} classification for this exact variant, so it is reported instead of the automated call (${esc(v.engine_classification)}). Expert curations include functional, segregation and case data that a VCF cannot provide. The automated evidence is shown below.</div>` : ""}
    ${xHetInMale(v, data._job) ? `<div class="alert vus" style="margin-top:12px;font-size:13px"><b>QC warning.</b> Heterozygous call on chrX in a male, outside the pseudoautosomal regions. A male has one X, so this usually means reads from a similar sequence elsewhere (for example a Y-chromosome homolog) mis-mapped here. Confirm with an orthogonal method before reporting.</div>` : ""}
    ${clinvarDisagrees(v) ? `<div class="alert vus" style="margin-top:12px;font-size:13px"><b>Discordant with ClinVar.</b> ClinVar (≥2★) says <b>${esc(v.clinvar_sig.replaceAll("_", " "))}</b>. Automated criteria cannot use functional, segregation or case data, so this needs expert review.</div>` : ""}
    <dl class="kv">
      <dt>Position (GRCh38)</dt><dd class="mono">${esc(v.chrom)}:${v.pos} ${esc(v.ref)}&gt;${esc(v.alt)}</dd>
      <dt>Transcript</dt><dd class="mono">${esc(v.transcript)}</dd>
      <dt>cDNA / protein</dt><dd>${esc(v.hgvsc)} ${esc(v.hgvsp)}</dd>
      <dt>Consequence</dt><dd>${esc((v.consequence || []).join(", ").replaceAll("_", " "))}</dd>
      <dt>Genotype</dt><dd>${esc(v.genotype)} (${zygosity(v.genotype)})</dd>
      <dt>dbSNP</dt><dd>${v.rsid ? v.rsid.split("&").map(r => `<a href="https://www.ncbi.nlm.nih.gov/snp/${encodeURIComponent(r)}" target="_blank" rel="noopener">${esc(r)}</a>`).join(", ") : "-"}</dd>
      <dt>gnomAD popmax AF</dt><dd>${fmtAF(v.popmax_af)}</dd>
      <dt>REVEL / AlphaMissense</dt><dd>${v.revel ?? "-"} / ${esc((v.am_class || "-").replaceAll("_", " "))}</dd>
      ${v.spliceai != null ? `<dt>SpliceAI</dt><dd>${esc(v.spliceai_note || String(v.spliceai))}</dd>` : ""}
      <dt>ClinVar</dt><dd>${esc((v.clinvar_sig || "not reported").replaceAll("_", " "))} ${v.clinvar_review ? `<span class="muted">(${esc(v.clinvar_review.replaceAll("_", " ").replaceAll("&", ""))})</span>` : ""}
        ${diseaseList(v.clinvar_disease)}</dd>
      ${cand ? `<dt>Gene inheritance</dt><dd>${esc((cand.inheritance || []).join("/") || "unknown")} · ${esc(cand.inheritance_fit)}</dd>
               <dt>Phenotype match</dt><dd>${(data.patient_terms || []).length ? `${Math.round(cand.phenotype_score * 100)}%` : `<span class="muted">n/a (no phenotype given)</span>`}</dd>` : ""}
    </dl>
    <h2>ACMG evidence</h2>
    <table><thead><tr><th>Criterion</th><th>Evidence</th><th style="text-align:right">Pts</th></tr></thead><tbody>
      ${(v.evidence || []).map(e => `<tr><td class="mono"><b>${esc(e.code)}</b></td><td>${esc(e.reason)}</td><td class="${e.points < 0 ? "pts-neg" : "pts-pos"}">${e.points > 0 ? "+" : ""}${e.points}</td></tr>`).join("")
        || `<tr><td colspan="3" class="muted">No automated criteria met.</td></tr>`}
      <tr><td></td><td style="text-align:right"><b>Total</b></td><td style="text-align:right"><b>${v.points >= 0 ? "+" : ""}${v.points}</b></td></tr>
    </tbody></table>
    <p class="hint">Points: Pathogenic ≥10 · Likely pathogenic 6–9 · VUS 0–5 · Likely benign −1 to −6 · Benign ≤−7 (Tavtigian 2020). BA1 is stand-alone benign.</p>
    <p style="font-size:13px"><a href="https://gnomad.broadinstitute.org/variant/${encodeURIComponent(`${v.chrom.replace("chr", "")}-${v.pos}-${v.ref}-${v.alt}`)}?dataset=gnomad_r4" target="_blank" rel="noopener">gnomAD</a> ·
       <a href="https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(v.rsid ? v.rsid.split("&")[0] : v.gene)}" target="_blank" rel="noopener">ClinVar</a> ·
       <a href="https://www.omim.org/search?search=${encodeURIComponent(v.gene)}" target="_blank" rel="noopener">OMIM</a> ·
       <a href="${esc(link)}" title="Link to this variant's evidence">Link to this variant</a></p>`;
  $("#drawer").hidden = false;
  if (data._job) history.replaceState(null, "", link);
  $(".drawer-close").focus();
}
function closeDrawer(updateHash = true) {
  $("#drawer").hidden = true;
  if (updateHash) {
    const m = location.hash.match(/^#\/job\/([0-9a-f]{12})\/v\//);
    if (m) history.replaceState(null, "", `#/job/${m[1]}`);
  }
}
document.addEventListener("click", e => { if (e.target.closest("[data-close]")) closeDrawer(); });
document.addEventListener("keydown", e => { if (e.key === "Escape") closeDrawer(); });

(async () => {
  try { CONFIG = await api("api/config"); } catch (_) { /* older server: keep defaults */ }
  route();
})();
