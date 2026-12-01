"use strict";

const get = (id) => document.getElementById(id);
const titles = {
  blood: "Blood", fibroblasts: "Fibroblasts", k562: "K562", hepg2: "HepG2", hek293t: "HEK293T",
  reporter_cells: "Reporter cells", targeted_rna: "Targeted RNA", bulk_rnaseq: "Bulk RNA sequencing",
  reporter: "Reporter assay", ranked: "Ranked", direct_review: "Direct review", manual_review: "Manual review",
  rejected: "Rejected", no_effect_detected: "No effect detected", effect: "Effect observed",
  observed: "Observed", measured: "Measurement available", unsupported_allele: "Only single-base substitutions are supported",
  duplicate_allele: "Duplicate allele", outside_reference_checked_published_catalogue: "Outside the published catalogue",
  unmapped_observed_GRCh37_variant: "No verified GRCh37 mapping in this release",
  research_ranking: "Research ranking", published_target_assay_observation: "A relevant published observation is available",
  target_assay_observations_disagree: "Observations for this assay disagree",
  bulk_assay_coverage_unknown: "The reference coverage is unknown", bulk_assay_coverage_low: "Reference coverage is low",
  bulk_assay_coverage_reference_only: "Per-sample junction coverage is unavailable",
  reference_counts_unavailable: "Reference junction counts unavailable",
  bulk_reference_coverage_does_not_validate_this_assay: "Bulk RNA-seq coverage cannot establish suitability for this assay",
  blood_RNA_logistic_ranking: "Blood RNA logistic model", distance_based: "Splice-site distance ranking",
  reporter_large_inclusion_loss_ranking: "Reporter exon-inclusion ranking", assay_transfer: "SpliceGraph assay transfer",
  SpliceAI: "SpliceAI (published)", Pangolin_exploratory: "Pangolin (exploratory)", pooled: "Pooled endpoints",
  blood_only: "Blood-only model", distance: "Splice-site distance",
};
const nameOf = (value) => value == null ? "Unavailable" : titles[value] || value.replaceAll("_", " ");
const fmt = (value, digits = 2) => typeof value === "number" ? value.toFixed(digits) : "—";
const state = {job: null, detail: null, wait: null, offset: 0, count: 0, perPage: 25, bench: null, mode: null};
const SAVED_BATCHES = "splicegraph.hosted-batches";
let hostedBatches = [];

function restoreHostedBatches() {
  try {
    const entries = JSON.parse(sessionStorage.getItem(SAVED_BATCHES) || "[]");
    if (Array.isArray(entries)) {
      hostedBatches = entries.filter((item) => item?.job?.id && Array.isArray(item.results)).slice(0, 6);
    }
  } catch {
    // Analysis remains usable when storage is disabled.
  }
}

function rememberHostedBatch(batch) {
  hostedBatches = [batch, ...hostedBatches].slice(0, 6);
  for (let recent = hostedBatches.length; recent > 0; recent--) {
    try {
      sessionStorage.setItem(SAVED_BATCHES, JSON.stringify(hostedBatches.slice(0, recent)));
      return;
    } catch {
      // Try fewer saved batches if a large batch exceeds the quota.
    }
  }
}

function variantColumns(vcf) {
  const output = ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"];
  let header = false;
  for (const row of vcf.split(/\r?\n/)) {
    if (!row.trim() || row.startsWith("##")) continue;
    const fields = row.split("\t");
    if (fields[0] === "#CHROM" && fields.length >= 8) {
      header = true;
      continue;
    }
    if (!header || fields.length < 8) throw new Error("Check the tab-delimited VCF header and variant columns.");
    output.push([fields[0], fields[1], ".", fields[3], fields[4], ".", ".", "."].join("\t"));
  }
  return output.join("\n");
}

function node(tag, value, cls) {
  const el = document.createElement(tag);
  if (value !== undefined && value !== null) el.textContent = value;
  if (cls) el.className = cls;
  return el;
}

function pill(value) {
  return node("span", nameOf(value), "status " + value);
}

function tokenHeaders() {
  const token = get("key").value.trim();
  return state.mode === "lab" && token ? {Authorization: "Bearer " + token} : {};
}

async function api(path, options = {}) {
  const response = await fetch(path, {
    ...options,
    headers: {...tokenHeaders(), ...options.headers},
    credentials: "same-origin",
  });
  if (!response.ok) {
    const body = await response.json().catch(() => ({}));
    const detail = body.detail;
    const note = Array.isArray(detail) ? "Check the file, genome build, and specimen settings" : nameOf(detail);
    throw new Error(note === "Unavailable" ? "Request failed (" + response.status + ")" : note);
  }
  return response.json();
}

function formMessage(value, error = false) {
  const message = get("form-message");
  message.textContent = value;
  message.classList.toggle("error", error);
}

function chosenAssay() {
  const bulk = get("assay").value !== "reporter";
  const select = get("tissue");
  for (const option of select.options) option.hidden = bulk !== ["blood", "fibroblasts"].includes(option.value);
  if (select.selectedOptions[0]?.hidden) select.value = bulk ? "blood" : "k562";
}

async function examples() {
  try {
    const payload = await api("/v1/examples?limit=9");
    get("variants").value = payload.examples.map((item) => item.variant).join("\n");
    get("build").value = "GRCh38";
    formMessage(payload.examples.length + " published variants loaded.");
    get("variants").focus();
  } catch (error) {
    formMessage(error.message, true);
  }
}

async function search(event) {
  event.preventDefault();
  const target = get("search-results"), query = get("search").value.trim();
  target.replaceChildren();
  if (!query) return;
  try {
    const found = await api("/v1/examples?q=" + encodeURIComponent(query) + "&limit=7");
    if (found.examples.length === 0) target.append(node("p", "No matching published variants.", "quiet"));
    for (const row of found.examples) {
      const action = node("button", null, "search-hit");
      action.type = "button";
      action.append(node("strong", row.gene), node("code", row.variant));
      action.addEventListener("click", () => {
        const input = get("variants");
        if (input.value.trim().startsWith("#")) {
          formMessage("Clear the VCF before adding an individual variant.", true);
          return;
        }
        if (get("build").value === "GRCh37" && input.value.trim()) {
          formMessage("Clear the GRCh37 list before adding this GRCh38 variant.", true);
          return;
        }
        const rows = new Set(input.value.split(/\s+/).filter(Boolean));
        rows.add(row.variant);
        input.value = [...rows].join("\n");
        get("build").value = "GRCh38";
        formMessage(row.variant + " added.");
      });
      target.append(action);
    }
  } catch (error) {
    target.append(node("p", error.message, "quiet"));
  }
}

async function submit(event) {
  event.preventDefault();
  const raw = get("variants").value.trim();
  if (!raw) {
    formMessage("Enter a published variant or load the examples.", true);
    return;
  }
  const body = {genome_build: get("build").value, tissue: get("tissue").value, assay: get("assay").value};
  get("submit").disabled = true;
  formMessage("Submitting batch.");
  try {
    if (raw.startsWith("#")) body.vcf = state.mode === "hosted" ? variantColumns(raw) : raw;
    else body.variants = raw.split(/\r?\n/).map((line) => line.trim()).filter(Boolean);
    if (state.mode === "hosted") {
      const batch = await api("/v1/analysis", {
        method: "POST",
        body: JSON.stringify(body),
        headers: {"Content-Type": "application/json"},
      });
      rememberHostedBatch(batch);
      await openJob(batch.job.id);
      formMessage("Analysis completed.");
      return;
    }
    const job = await api("/v1/jobs", {
      method: "POST",
      body: JSON.stringify(body),
      headers: {"Content-Type": "application/json", "Idempotency-Key": crypto.randomUUID()},
    });
    formMessage("Analysis submitted.");
    await openJob(job.id);
  } catch (error) {
    formMessage(error.message, true);
  } finally {
    get("submit").disabled = false;
  }
}

function jobStatus(job) {
  get("job-meta").textContent = [
    nameOf(job.tissue), nameOf(job.assay), job.release_id, job.complete + " / " + job.total + " processed",
  ].join(" · ");
  const finished = job.state === "completed" || job.state === "failed";
  const progress = get("progress");
  progress.hidden = job.state === "completed";
  progress.textContent = job.state === "failed" ? "Analysis failed. " + nameOf(job.error) : nameOf(job.state) + "…";
  get("download").hidden = job.state !== "completed";
  get("empty").hidden = true;
  get("result-list").hidden = !finished || job.complete === 0;
}

async function openJob(id) {
  if (state.wait) clearTimeout(state.wait);
  state.job = id;
  state.offset = 0;
  get("filter").value = "";
  get("detail").hidden = true;
  state.detail = null;
  if (state.mode === "hosted") {
    const batch = hostedBatches.find((item) => item.job.id === id);
    if (!batch) return;
    jobStatus(batch.job);
    await loadRows();
    await history();
    return;
  }
  await poll(id);
}

async function poll(id) {
  try {
    const job = await api("/v1/jobs/" + id);
    if (state.job !== id) return;
    jobStatus(job);
    if (["completed", "failed"].includes(job.state)) {
      if (job.complete) await loadRows();
      await history();
    } else {
      state.wait = setTimeout(() => poll(id), 400);
    }
  } catch (error) {
    if (state.job !== id) return;
    get("progress").hidden = false;
    get("progress").textContent = error.message;
  }
}

async function loadRows() {
  if (!state.job) return;
  const id = state.job, page = state.offset, filter = get("filter").value;
  const query = new URLSearchParams({offset: page, limit: state.perPage});
  if (filter) query.set("status", filter);
  let payload;
  try {
    if (state.mode === "hosted") {
      const batch = hostedBatches.find((item) => item.job.id === id);
      if (!batch) return;
      const rows = filter ? batch.results.filter((row) => row.status === filter) : batch.results;
      payload = {total: rows.length, results: rows.slice(page, page + state.perPage)};
    } else {
      payload = await api("/v1/jobs/" + id + "/results?" + query);
    }
  } catch (error) {
    formMessage(error.message, true);
    return;
  }
  if (state.job !== id || state.offset !== page || get("filter").value !== filter) return;
  state.count = payload.total;
  const target = get("rows");
  target.replaceChildren();
  for (const row of payload.results) {
    const tr = node("tr");
    const action = node("button", row.variant || row.input_variant || "Input " + row.ordinal, "row-button");
    action.type = "button";
    action.addEventListener("click", () => {
      for (const sibling of target.children) sibling.classList.toggle("current", sibling === tr);
      showDetail(row, action);
    });
    const variant = node("td");
    variant.append(action);
    const summary = node("td");
    summary.append(pill(row.status));
    tr.append(node("td", row.rank ?? "—"), variant, node("td", row.gene || "—"), summary, node("td", row.evidence.length || "—"));
    target.append(tr);
  }
  if (!payload.results.length) {
    const tr = node("tr"), td = node("td", "No results in this view.", "quiet");
    td.colSpan = 5;
    tr.append(td);
    target.append(tr);
  }
  get("page-label").textContent = state.count
    ? [state.offset + 1, Math.min(state.offset + state.perPage, state.count)].join("–") + " of " + state.count
    : "0 results";
  get("previous").disabled = state.offset === 0;
  get("next").disabled = state.offset + state.perPage >= state.count;
}

function drawJunction() {
  const row = state.detail;
  if (!row) return;
  const index = Number(get("transcripts").value);
  const hit = row.transcripts[index], visual = get("junction-visual"), note = get("junction-note");
  const ctx = visual.getContext("2d");
  const width = Math.max(228, visual.getBoundingClientRect().width);
  const scale = window.devicePixelRatio || 1;
  visual.width = width * scale;
  visual.height = 140 * scale;
  ctx.scale(scale, scale);
  if (!hit) {
    note.textContent = "Transcript information unavailable.";
    return;
  }
  const pos = Number(row.variant.split(":")[1]);
  const left = hit.junction_left_exon_end, right = hit.junction_right_exon_start;
  const x1 = 73, x2 = width - 73;
  const variantX = Math.max(26, Math.min(width - 26, x1 + (pos - left) * (x2 - x1) / (right - left)));
  ctx.strokeStyle = "#75968b";
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.moveTo(x1, 81);
  ctx.quadraticCurveTo(width / 2, 31, x2, 81);
  ctx.stroke();
  ctx.fillStyle = "#115c52";
  ctx.fillRect(24, 76, 49, 19);
  ctx.fillRect(x2, 76, 49, 19);
  ctx.fillStyle = "#a34a1b";
  ctx.fillRect(variantX - 1, 29, 2, 44);
  ctx.font = "12px monospace";
  ctx.textAlign = "center";
  ctx.fillText("Position " + pos, width / 2, 21);
  ctx.fillStyle = "#334d47";
  ctx.fillText(String(left), x1, 115);
  ctx.fillText(String(right), x2, 115);
  ctx.font = "11px sans-serif";
  ctx.fillText("Nearest annotated exon join", width / 2, 133);
  const candidate = row.candidate_event, line = [hit.status, "strand " + hit.strand, hit.distance + " bases to " + hit.nearest_site];
  if (candidate) line.push("Candidate from " + candidate.provider + " " + candidate.left + "–" + candidate.right);
  note.textContent = line.join(" · ");
  visual.setAttribute("aria-label", "Variant at " + pos + ". Closest annotated junction " + left + " to " + right + ".");
}

function showDetail(row, from) {
  state.detail = row;
  state.previousFocus = from;
  get("detail").hidden = false;
  get("detail-title").textContent = [row.gene, row.variant || row.input_variant || "Input " + row.ordinal].filter(Boolean).join(" · ");
  get("detail-meta").textContent = nameOf(row.status) + " · " + nameOf(row.reason);
  const select = get("transcripts");
  select.replaceChildren();
  row.transcripts.forEach((tx, i) => {
    const option = node("option", tx.transcript + " · " + tx.gene);
    option.value = i;
    select.append(option);
  });
  select.disabled = row.transcripts.length === 0;
  get("disagreement").hidden = !row.evidence_disagreement;
  const coverage = row.tissue_support;
  get("coverage").textContent = coverage.status === "reference_only"
    ? "GTEx reference PSI " + fmt(coverage.reference_psi, 3) + " · median site reads " +
      fmt(coverage.median_site_reads, 1) + " · per-sample coverage unavailable."
    : coverage.fraction == null
    ? nameOf(coverage.reason || coverage.status)
    : nameOf(coverage.status) + " · " + coverage.samples_covered + "/" + coverage.samples +
      " reference samples reached " + coverage.min_reads + " reads at the annotated junction.";
  get("ranking").textContent = row.score_scope
    ? nameOf(row.score_scope) + (row.ranking_score == null ? "" : " · rank score " + fmt(row.ranking_score)) +
      (row.probability == null ? "" : " · calibrated estimate " + fmt(row.probability * 100, 1) + "%")
    : "Ranking unavailable.";
  const evidence = get("evidence");
  evidence.replaceChildren();
  if (!row.evidence.length) evidence.append(node("p", "No observations for this input.", "quiet"));
  for (const obs of row.evidence) {
    const article = node("article", null, "evidence-item");
    article.append(node("strong", nameOf(obs.outcome)));
    article.append(node("p", [nameOf(obs.assay), nameOf(obs.tissue), obs.event && nameOf(obs.event)].filter(Boolean).join(" · ")));
    if (obs.measurement != null) article.append(node("p", fmt(obs.measurement, 3) + " " + obs.unit));
    if (obs.caveat) article.append(node("p", obs.caveat));
    const references = obs.source_records || [obs];
    for (const source of references) {
      const link = node("a", source.title + " · " + source.source_row);
      link.href = source.url;
      link.target = "_blank";
      link.rel = "noopener noreferrer";
      const line = node("p");
      line.append(link);
      article.append(line);
    }
    evidence.append(article);
  }
  if (row.predictors.length) {
    const external = node("section", null, "evidence-item");
    external.append(node("strong", "Imported predictor outputs"));
    for (const item of row.predictors) {
      const link = node("a", item.provider + " " + item.version + " · " + fmt(item.score, 3));
      link.href = item.source;
      link.target = "_blank";
      link.rel = "noopener noreferrer";
      const line = node("p");
      line.append(link);
      external.append(line);
    }
    evidence.append(external);
  }
  drawJunction();
  get("detail-title").focus();
}

async function history() {
  if (state.mode === "lab" && !get("key").value.trim()) {
    get("history").replaceChildren();
    get("history-note").textContent = "Enter a workspace API key to view analyses.";
    return;
  }
  try {
    const jobs = state.mode === "hosted"
      ? hostedBatches.map((item) => item.job)
      : (await api("/v1/jobs?limit=6")).jobs;
    const area = get("history");
    area.replaceChildren();
    get("history-note").textContent = state.mode === "hosted"
      ? "History is kept in this browser tab. Export a batch to save it."
      : jobs.length ? "Select a batch to reopen it." : "No batches in this workspace.";
    for (const job of jobs) {
      const row = node("button", null, "history-row");
      row.append(node("span", [new Date(job.created_at).toLocaleString(), nameOf(job.tissue), job.total + " variants"].join(" · ")), pill(job.state));
      row.addEventListener("click", () => openJob(job.id));
      area.append(row);
    }
  } catch (error) {
    get("history-note").textContent = error.message;
  }
}

async function download() {
  try {
    let content;
    if (state.mode === "hosted") {
      const batch = hostedBatches.find((item) => item.job.id === state.job);
      if (!batch) return;
      content = new Blob([batch.csv], {type: "text/csv;charset=utf-8"});
    } else {
      const response = await fetch("/v1/jobs/" + state.job + "/export", {headers: tokenHeaders()});
      if (!response.ok) throw new Error("CSV export is unavailable.");
      content = await response.blob();
    }
    const url = URL.createObjectURL(content);
    const link = node("a");
    link.href = url;
    link.download = "splicegraph-results.csv";
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  } catch (error) {
    formMessage(error.message, true);
  }
}

function benchmarkTable(scores) {
  const table = node("table"), head = node("thead"), header = node("tr"), body = node("tbody");
  for (const label of ["Policy", "Confirmed in slots", "Scored", "Average precision", "Missed positives"]) {
    const cell = node("th", label);
    cell.scope = "col";
    header.append(cell);
  }
  head.append(header);
  for (const [key, metric] of Object.entries(scores)) {
    const tr = node("tr");
    for (const value of [nameOf(key), metric.confirmed_in_slots + " / " + metric.slot_budget,
                        metric.scored + " / " + metric.eligible, fmt(metric.average_precision_on_scored, 3), metric.missed_positives]) {
      tr.append(node("td", value));
    }
    body.append(tr);
  }
  table.append(head, body);
  return table;
}

async function renderBenchmark() {
  const target = get("benchmark-content");
  try {
    state.bench ||= await api("/v1/benchmark");
    const report = state.bench, cohort = report.external_blood_cohort;
    target.replaceChildren();
    const result = node("section", null, "card benchmark-card");
    const full = report.metrics_full_denominator;
    result.append(node("h2", "Confirmed RNA effects per review budget"));
    result.append(node("p", cohort.used + " eligible variants · " + cohort.positives + " with a reported effect · " + cohort.genes + " genes", "quiet"));
    const scroll = node("div", null, "scroll-table");
    scroll.append(benchmarkTable(full));
    result.append(scroll);
    const comparison = node("section", null, "card benchmark-card");
    comparison.append(node("h2", "Matched comparison with SpliceAI"));
    const matched = node("div", null, "scroll-table");
    matched.append(benchmarkTable(report.spliceai_common_denominator));
    comparison.append(matched);
    const interval = report.gene_cluster_bootstrap_95_interval;
    const difference = report.assay_transfer_minus_spliceai_at_budget;
    comparison.append(node("p", "SpliceGraph minus SpliceAI " + (difference > 0 ? "+" : "") + difference +
      " confirmed effects" + (interval ? " · gene-bootstrap interval " + interval.map((x) => fmt(x, 1)).join(" to ") : ""), "quiet"));
    const sources = node("section", null, "card benchmark-card");
    sources.append(node("h2", "Evaluation scope"));
    for (const note of report.limitations) sources.append(node("p", note, "quiet"));
    target.append(result, comparison, sources);
  } catch (error) {
    target.replaceChildren(node("p", error.message, "quiet"));
  }
}

function navigate(benchmark) {
  get("workbench").hidden = benchmark;
  get("benchmark").hidden = !benchmark;
  get("show-workbench").classList.toggle("active", !benchmark);
  get("show-benchmark").classList.toggle("active", benchmark);
  for (const [id, active] of [["show-benchmark", benchmark], ["show-workbench", !benchmark]]) {
    if (active) get(id).setAttribute("aria-current", "page");
    else get(id).removeAttribute("aria-current");
  }
  if (benchmark) renderBenchmark();
}

async function start() {
  get("show-workbench").addEventListener("click", () => navigate(false));
  get("show-benchmark").addEventListener("click", () => navigate(true));
  get("analysis-form").addEventListener("submit", submit);
  get("search-form").addEventListener("submit", search);
  get("assay").addEventListener("change", chosenAssay);
  get("key").addEventListener("change", history);
  get("samples").addEventListener("click", examples);
  get("empty-examples").addEventListener("click", examples);
  get("download").addEventListener("click", download);
  get("transcripts").addEventListener("change", drawJunction);
  window.addEventListener("resize", () => { if (!get("detail").hidden) drawJunction(); });
  get("close-details").addEventListener("click", () => {
    get("detail").hidden = true;
    state.previousFocus?.focus();
  });
  get("filter").addEventListener("change", () => { state.offset = 0; loadRows(); });
  get("previous").addEventListener("click", () => { state.offset = Math.max(0, state.offset - state.perPage); loadRows(); });
  get("next").addEventListener("click", () => { state.offset += state.perPage; loadRows(); });
  get("file").addEventListener("change", async () => {
    const file = get("file").files[0];
    if (!file) return;
    if (file.size > 500000) {
      formMessage("Choose a VCF under 500 KB.", true);
      return;
    }
    get("variants").value = await file.text();
    formMessage("VCF loaded.");
  });
  chosenAssay();
  try {
    const info = await api("/v1/release");
    state.mode = info.mode;
    get("lab-key").hidden = state.mode !== "lab";
    get("edition").textContent = state.mode === "lab" ? "Research workspace" : "Research demo";
    get("release-id").textContent = info.release_id;
    get("release-count").textContent = info.observed_catalog_alleles.toLocaleString() + " published variants";
    if (state.mode === "hosted") {
      get("input-help").textContent = "One published human allele per line. Up to " + info.max_batch_variants + " variants per batch.";
      restoreHostedBatches();
    }
    get("submit").disabled = false;
    await history();
  } catch (error) {
    get("edition").textContent = "Offline";
    formMessage(error.message, true);
  }
}

start();
