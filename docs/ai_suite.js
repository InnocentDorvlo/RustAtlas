/* ==========================================================================
   RustAtlas / RustOmics Atlas — AI / ML Suite (Stage 2 & Stage 3 of
   Dorvlo, Ni & Wang, Trends in Plant Science 2025, doi:10.1016/j.tplants.2025.08.018)
   1. Real Random Forest (30 trees) + Neural Network (MLP 8->16->8->1) Inference
   2. Interactive 4-Layer Host–Pathogen Interaction Network SVG & Hub Inspector
   3. Grounded Bilingual (EN / 中文) RustAtlas AI Copilot (Backend + Client RAG)
   4. GO/PO Ontological Standardization & MIAME/MSI Omics QC Checker
   ========================================================================== */

const AI_STATE = {
  models: null,
  network: null,
  ontology: null,
  selectedNetNode: null,
  netFilter: 'all',
  lastRanked: [],
};

/* ---------- 1. Exact Client-Side RF + MLP Forward Inference (matches Python bit-for-bit) ---------- */
function predictRfSingle(x, trees) {
  let sum = 0;
  for (let t = 0; t < trees.length; t++) {
    const tr = trees[t];
    let node = 0;
    while (tr.left[node] !== -1) {
      node = x[tr.feature[node]] <= tr.threshold[node] ? tr.left[node] : tr.right[node];
    }
    sum += tr.prob[node];
  }
  return sum / Math.max(1, trees.length);
}

function predictNnSingle(x, nn) {
  let h = x.map((v, i) => (v - nn.scaler_mean[i]) / (nn.scaler_scale[i] || 1));
  for (let l = 0; l < nn.coefs.length; l++) {
    const W = nn.coefs[l];
    const b = nn.intercepts[l];
    const out = new Array(b.length);
    for (let j = 0; j < b.length; j++) {
      let s = b[j];
      for (let i = 0; i < h.length; i++) s += h[i] * W[i][j];
      if (l < nn.coefs.length - 1) {
        out[j] = s > 0 ? s : 0; // ReLU
      } else {
        out[j] = s >= 0 ? 1 / (1 + Math.exp(-s)) : Math.exp(s) / (1 + Math.exp(s)); // Sigmoid
      }
    }
    h = out;
  }
  return h[0];
}

function scoreCandidatesClient(candidates, model) {
  const fnames = model.features;
  const fmeta = model.feature_meta;
  const trees = model.random_forest.trees;
  const nn = model.neural_network;
  const negMean = model.feature_baselines.negative_mean;
  const imps = model.feature_importances;

  const ranked = candidates.map((row, idx) => {
    const x = [
      Math.max(0, Math.min(10, Number(row.ems_mutants) || 0)),
      Math.max(0, Math.min(1, Number(row.ems_canonical_ratio) || 0)),
      Math.max(0, Math.min(1, Number(row.variant_severity) || 0)),
      Math.max(0, Math.min(1, Number(row.immunity_domain) || 0)),
      Math.max(0, Math.min(8, Number(row.rna_log2fc) || 0)),
      Math.max(0, Math.min(1, Number(row.metabolomics_signal) || 0)),
      Math.max(0, Math.min(1, Number(row.go_po_support) || 0)),
      Math.max(0, Math.min(1, Number(row.mapping_interval) || 0)),
    ];
    const rf_prob = predictRfSingle(x, trees);
    const nn_prob = predictNnSingle(x, nn);
    const ensemble_prob = 0.5 * rf_prob + 0.5 * nn_prob;

    const contribs = fnames.map((fn, fi) => {
      const xb = x.slice();
      xb[fi] = negMean[fi];
      const pb = 0.5 * predictRfSingle(xb, trees) + 0.5 * predictNnSingle(xb, nn);
      return {
        feature: fn,
        label: fmeta[fn].label,
        label_zh: fmeta[fn].label_zh,
        value: Number(x[fi].toFixed(3)),
        delta: Number((ensemble_prob - pb).toFixed(4)),
        importance: imps[fn],
      };
    }).sort((a, b) => Math.abs(b.delta) - Math.abs(a.delta));

    let tier = 'Tier 3 — Background / Passenger Mutation';
    let tier_code = 'tier3';
    if (ensemble_prob >= 0.72) {
      tier = 'Tier 1 — High-Confidence Causal R-Gene';
      tier_code = 'tier1';
    } else if (ensemble_prob >= 0.38) {
      tier = 'Tier 2 — Secondary Multi-Omics Candidate';
      tier_code = 'tier2';
    }

    return {
      gene_id: String(row.gene_id || `Candidate_${idx + 1}`),
      annotation: String(row.annotation || ''),
      rf_prob: Number(rf_prob.toFixed(4)),
      nn_prob: Number(nn_prob.toFixed(4)),
      ensemble_prob: Number(ensemble_prob.toFixed(4)),
      ensemble_pct: Number((ensemble_prob * 100).toFixed(1)),
      priority_tier: tier,
      tier_code,
      top_drivers: contribs.slice(0, 4),
    };
  });

  ranked.sort((a, b) => b.ensemble_prob - a.ensemble_prob);
  ranked.forEach((r, i) => { r.rank = i + 1; });
  return {
    model_version: model.model_version,
    paper_doi: model.paper_doi,
    training_summary: model.training_summary,
    feature_importances: imps,
    ranked_candidates: ranked,
  };
}

async function initAiSuite() {
  try {
    const [models, network, ontology] = await Promise.all([
      apiGet('/api/ai/models').catch(() => null),
      apiGet('/api/ai/network').catch(() => null),
      apiGet('/api/ai/ontology').catch(() => null),
    ]);
    AI_STATE.models = models;
    AI_STATE.network = network;
    AI_STATE.ontology = ontology;

    if (models) {
      renderMlModelSummary(models);
      loadModpDemo('yrnam_stam');
    }
    if (network) {
      renderHostPathogenNetwork();
    }
    if (ontology) {
      renderOntologyPanel();
    }
  } catch (err) {
    console.warn('AI Suite init warning:', err);
  }
}

function renderMlModelSummary(m) {
  const box = document.getElementById('ai-ml-summary-strip');
  const impBox = document.getElementById('ai-feature-importance-bars');
  if (!box || !m) return;
  const ts = m.training_summary;
  const isZh = typeof window.getCurrentLanguage === 'function' && window.getCurrentLanguage() === 'zh';

  box.innerHTML = `
    <div class="grid-4">
      <div class="metric-card" style="padding:0.75rem 0.9rem;">
        <div class="metric-value" style="font-size:1.35rem;">${ts.positive_cloned_rgenes} vs ${ts.negative_ems_background}</div>
        <div class="metric-label">${isZh ? '训练样本 (克隆 R 基因 vs EMS 背景)' : 'Training Set (Cloned R vs EMS Bg)'}</div>
      </div>
      <div class="metric-card" style="padding:0.75rem 0.9rem;">
        <div class="metric-value" style="font-size:1.35rem;">${(ts.rf_roc_auc * 100).toFixed(1)}%</div>
        <div class="metric-label">${isZh ? '随机森林 5 折 CV ROC-AUC (30 树)' : 'Random Forest 5-Fold ROC-AUC (30 Trees)'}</div>
      </div>
      <div class="metric-card" style="padding:0.75rem 0.9rem;">
        <div class="metric-value" style="font-size:1.35rem;">${(ts.nn_roc_auc * 100).toFixed(1)}%</div>
        <div class="metric-label">${isZh ? '神经网络 MLP 5 折 ROC-AUC (8→16→8→1)' : 'Neural Network MLP ROC-AUC (8→16→8→1)'}</div>
      </div>
      <div class="metric-card" style="padding:0.75rem 0.9rem;">
        <div class="metric-value" style="font-size:1.35rem;">${(ts.ensemble_f1 * 100).toFixed(1)}%</div>
        <div class="metric-label">${isZh ? 'RF + NN 集成模型 F1 得分' : 'RF + NN Ensemble 5-Fold F1'}</div>
      </div>
    </div>
  `;

  if (impBox) {
    const entries = Object.entries(m.feature_importances).sort((a, b) => b[1] - a[1]);
    const maxV = Math.max(...entries.map((e) => e[1]), 0.01);
    impBox.innerHTML = entries.map(([k, v]) => {
      const meta = m.feature_meta[k] || { label: k, label_zh: k };
      const pct = (v * 100).toFixed(1);
      const w = Math.max(4, Math.round((v / maxV) * 100));
      return `<div style="margin-bottom:0.42rem;">
        <div class="flex-between xs" style="margin-bottom:0.15rem;">
          <span><strong>${esc(isZh ? meta.label_zh : meta.label)}</strong></span>
          <span class="mono" style="color:var(--primary-dark);font-weight:700;">${pct}%</span>
        </div>
        <div style="height:7px;background:#e6efea;border-radius:999px;overflow:hidden;">
          <div style="height:100%;width:${w}%;background:linear-gradient(90deg,var(--primary),var(--accent-gold));border-radius:999px;"></div>
        </div>
      </div>`;
    }).join('');
  }
}

function loadModpDemo(demoKey) {
  const m = AI_STATE.models;
  if (!m || !m.benchmark_demos || !m.benchmark_demos[demoKey]) return;
  const demo = m.benchmark_demos[demoKey];
  const header = 'gene_id\tems_mutants\tems_canonical_ratio\tvariant_severity\timmunity_domain\trna_log2fc\tmetabolomics_signal\tgo_po_support\tmapping_interval\tannotation';
  const rows = demo.candidates.map((c) => [
    c.gene_id, c.ems_mutants, c.ems_canonical_ratio, c.variant_severity,
    c.immunity_domain, c.rna_log2fc, c.metabolomics_signal, c.go_po_support,
    c.mapping_interval, c.annotation,
  ].join('\t'));
  const ta = document.getElementById('ai-modp-tsv');
  if (ta) ta.value = [header, ...rows].join('\n');
  runModpPrioritization();
}

function parseModpTsv(raw) {
  const lines = String(raw || '').trim().split(/\r?\n/).filter((l) => l.trim());
  if (lines.length < 2) return [];
  const sep = lines[0].includes('\t') ? '\t' : ',';
  const cols = lines[0].split(sep).map((c) => c.trim().toLowerCase());
  const out = [];
  for (let i = 1; i < lines.length; i++) {
    const vals = lines[i].split(sep);
    const obj = {};
    cols.forEach((c, ci) => { obj[c] = (vals[ci] || '').trim(); });
    if (obj.gene_id) out.push(obj);
  }
  return out;
}

async function runModpPrioritization() {
  const ta = document.getElementById('ai-modp-tsv');
  const outEl = document.getElementById('ai-modp-results');
  if (!ta || !outEl) return;
  const cands = parseModpTsv(ta.value);
  if (!cands.length) {
    showToast('Please paste a valid TSV/CSV candidate table with header.');
    return;
  }
  let res = null;
  try {
    if (!IS_STATIC_PAGES) {
      res = await apiPost('/api/ai/prioritize', { candidates: cands });
    } else if (AI_STATE.models) {
      res = scoreCandidatesClient(cands, AI_STATE.models);
    }
  } catch (e) {
    if (AI_STATE.models) {
      res = scoreCandidatesClient(cands, AI_STATE.models);
    } else {
      outEl.innerHTML = `<div class="alert-box alert-danger">${esc(e.message)}</div>`;
      return;
    }
  }
  if (!res) return;
  AI_STATE.lastRanked = res.ranked_candidates || [];
  renderModpResults(res);
}

function runSingleCandidateMl() {
  const getN = (id) => Number(document.getElementById(id)?.value || 0);
  const cand = [{
    gene_id: document.getElementById('ai-s-gene')?.value.trim() || 'Candidate_R_Gene',
    annotation: 'Interactive Single-Gene MODP Evaluation',
    ems_mutants: getN('ai-s-ems'),
    ems_canonical_ratio: getN('ai-s-canon'),
    variant_severity: getN('ai-s-sev'),
    immunity_domain: getN('ai-s-dom'),
    rna_log2fc: getN('ai-s-rna'),
    metabolomics_signal: getN('ai-s-metab'),
    go_po_support: getN('ai-s-gopo'),
    mapping_interval: getN('ai-s-int'),
  }];
  if (!AI_STATE.models) return;
  const res = scoreCandidatesClient(cand, AI_STATE.models);
  const r = res.ranked_candidates[0];
  const box = document.getElementById('ai-single-result');
  if (!box || !r) return;
  const badgeCls = r.tier_code === 'tier1' ? 'badge-teal' : (r.tier_code === 'tier2' ? 'badge-amber' : 'badge-rose');
  box.innerHTML = `
    <div class="card-subtle" style="border-color:var(--primary);">
      <div class="flex-between mb-1">
        <strong>${esc(r.gene_id)}</strong>
        <span class="badge ${badgeCls}">${esc(r.priority_tier)}</span>
      </div>
      <div class="grid-3 mb-1">
        <div><span class="xs muted">Random Forest:</span> <strong class="mono">${(r.rf_prob * 100).toFixed(1)}%</strong></div>
        <div><span class="xs muted">Neural Network (MLP):</span> <strong class="mono">${(r.nn_prob * 100).toFixed(1)}%</strong></div>
        <div><span class="xs muted">Ensemble Consensus:</span> <strong class="mono" style="color:var(--primary-dark);">${r.ensemble_pct}%</strong></div>
      </div>
      <div class="xs muted">Top Drivers: ${r.top_drivers.map((d) => `<span class="modifier-pill"><code>${d.delta >= 0 ? '+' : ''}${(d.delta * 100).toFixed(1)}%</code> ${esc(d.label)}</span>`).join(' ')}</div>
    </div>
  `;
}

function renderModpResults(res) {
  const outEl = document.getElementById('ai-modp-results');
  if (!outEl) return;
  const rows = res.ranked_candidates || [];
  const trs = rows.map((r) => {
    const badgeCls = r.tier_code === 'tier1' ? 'badge-teal' : (r.tier_code === 'tier2' ? 'badge-amber' : 'badge-rose');
    const barColor = r.tier_code === 'tier1' ? '#1b5e43' : (r.tier_code === 'tier2' ? '#c98a1d' : '#94a3b8');
    const drivers = (r.top_drivers || []).slice(0, 3).map((d) => {
      const sign = d.delta >= 0 ? '+' : '';
      return `<span class="modifier-pill" style="font-size:0.68rem;"><code>${sign}${(d.delta * 100).toFixed(0)}%</code> ${esc(d.feature)}</span>`;
    }).join(' ');
    return `<tr>
      <td class="mono"><strong>#${r.rank}</strong></td>
      <td><strong>${esc(r.gene_id)}</strong><div class="xs muted">${esc(r.annotation)}</div></td>
      <td class="mono">${(r.rf_prob * 100).toFixed(1)}%</td>
      <td class="mono">${(r.nn_prob * 100).toFixed(1)}%</td>
      <td style="min-width:130px;">
        <div class="flex-between xs"><strong class="mono">${r.ensemble_pct}%</strong></div>
        <div style="height:8px;background:#e5ede8;border-radius:999px;overflow:hidden;margin-top:2px;">
          <div style="height:100%;width:${Math.max(3, r.ensemble_pct)}%;background:${barColor};"></div>
        </div>
      </td>
      <td><span class="badge ${badgeCls}">${esc(r.priority_tier)}</span></td>
      <td>${drivers}</td>
    </tr>`;
  }).join('');

  outEl.innerHTML = `
    <div class="table-wrap">
      <table class="data-table">
        <thead>
          <tr>
            <th>Rank</th>
            <th>Candidate Gene &amp; Multi-Omics Annotation</th>
            <th>RF Prob</th>
            <th>NN (MLP)</th>
            <th>Ensemble Score</th>
            <th>Priority Tier</th>
            <th>Top AI Feature Drivers</th>
          </tr>
        </thead>
        <tbody>${trs}</tbody>
      </table>
    </div>
  `;
}

function exportPrioritizedCsv() {
  if (!AI_STATE.lastRanked.length) {
    showToast('Run AI prioritization first.');
    return;
  }
  const hdr = 'rank,gene_id,rf_prob,nn_prob,ensemble_pct,priority_tier,annotation';
  const lines = AI_STATE.lastRanked.map((r) => [
    r.rank, `"${String(r.gene_id).replace(/"/g, '""')}"`, r.rf_prob, r.nn_prob,
    r.ensemble_pct, `"${r.priority_tier}"`, `"${String(r.annotation).replace(/"/g, '""')}"`,
  ].join(','));
  downloadBlob([hdr, ...lines].join('\n'), 'RustAtlas_MODP_AI_Prioritized_Candidates.csv', 'text/csv');
}

/* ---------- 2. Interactive 4-Layer Host–Pathogen Interaction Network SVG ---------- */
function setNetworkFilter(flt) {
  AI_STATE.netFilter = flt;
  AI_STATE.selectedNetNode = null;
  renderHostPathogenNetwork();
}

function renderHostPathogenNetwork() {
  const wrap = document.getElementById('ai-network-svg-wrap');
  const net = AI_STATE.network;
  if (!wrap || !net) return;

  const flt = AI_STATE.netFilter || 'all';
  const allNodes = net.nodes;
  const allEdges = net.edges;

  // Filter nodes cleanly by rust disease when selected
  let visNodes = allNodes;
  if (flt !== 'all') {
    const keepIds = new Set();
    allNodes.forEach((n) => {
      if (n.layer === 'pathway') keepIds.add(n.id);
      if (n.group.toLowerCase().includes(flt) || (n.layer === 'rgene' && n.group.toLowerCase().includes('multi'))) {
        keepIds.add(n.id);
      }
    });
    // Include directly connected pathogen/effector nodes
    allEdges.forEach((e) => {
      if (keepIds.has(e.source) || keepIds.has(e.target)) {
        keepIds.add(e.source);
        keepIds.add(e.target);
      }
    });
    visNodes = allNodes.filter((n) => keepIds.has(n.id));
  }
  const visIdSet = new Set(visNodes.map((n) => n.id));
  const visEdges = allEdges.filter((e) => visIdSet.has(e.source) && visIdSet.has(e.target));

  // Assign deterministic 4-column layered coordinates
  const layers = ['pathogen', 'effector', 'rgene', 'pathway'];
  const colX = { pathogen: 120, effector: 335, rgene: 585, pathway: 855 };
  const colTitles = {
    pathogen: '1. Rust Pathogens & Races',
    effector: '2. Cognate Avr Effectors',
    rgene: '3. Cloned Wheat R-Genes',
    pathway: '4. Immunity Classes & GO',
  };
  const byLayer = { pathogen: [], effector: [], rgene: [], pathway: [] };
  visNodes.forEach((n) => { if (byLayer[n.layer]) byLayer[n.layer].push(n); });

  const maxRows = Math.max(6, byLayer.rgene.length);
  const svgH = Math.max(460, maxRows * 28 + 80);
  const svgW = 1020;
  const pos = {};

  layers.forEach((lyr) => {
    const arr = byLayer[lyr];
    const step = (svgH - 85) / Math.max(1, arr.length);
    arr.forEach((n, idx) => {
      pos[n.id] = { x: colX[lyr], y: 58 + step * idx + step * 0.5 };
    });
  });

  const sel = AI_STATE.selectedNetNode;
  const connected = new Set();
  if (sel) {
    connected.add(sel);
    visEdges.forEach((e) => {
      if (e.source === sel) connected.add(e.target);
      if (e.target === sel) connected.add(e.source);
    });
  }

  const colorFor = (n) => {
    if (n.layer === 'pathogen') return '#b91c1c';
    if (n.layer === 'effector') return '#c98a1d';
    if (n.layer === 'pathway') return '#1e40af';
    const g = (n.group || '').toLowerCase();
    if (g.includes('multi')) return '#0f766e';
    if (g.includes('stem')) return '#991b1b';
    if (g.includes('stripe')) return '#a16207';
    return '#1b5e43';
  };

  let svg = `<svg viewBox="0 0 ${svgW} ${svgH}" style="width:100%;height:auto;background:#fbfdfb;border:1px solid var(--border-color);border-radius:10px;display:block;">`;
  // Column headers
  layers.forEach((lyr) => {
    svg += `<text x="${colX[lyr]}" y="24" text-anchor="middle" font-size="11.5" font-weight="800" fill="#113e2c">${colTitles[lyr]}</text>`;
    svg += `<line x1="${colX[lyr]}" y1="32" x2="${colX[lyr]}" y2="${svgH - 14}" stroke="#e2ebe6" stroke-dasharray="3 4" />`;
  });

  // Edges (curved cubic beziers)
  visEdges.forEach((e) => {
    const a = pos[e.source];
    const b = pos[e.target];
    if (!a || !b) return;
    const isHi = !sel || (e.source === sel || e.target === sel);
    const stroke = e.type === 'recognized_by' ? '#c98a1d' : (e.type === 'secretes_effector' ? '#dc2626' : '#64748b');
    const sw = sel && isHi ? 2.6 : (e.type === 'recognized_by' ? 2.0 : 1.15);
    const op = isHi ? (e.type === 'recognized_by' ? 0.92 : 0.65) : 0.12;
    const mx = (a.x + b.x) / 2;
    svg += `<path d="M ${a.x} ${a.y} C ${mx} ${a.y}, ${mx} ${b.y}, ${b.x} ${b.y}" fill="none" stroke="${stroke}" stroke-width="${sw}" opacity="${op}" />`;
  });

  // Nodes
  visNodes.forEach((n) => {
    const p = pos[n.id];
    if (!p) return;
    const isHi = !sel || connected.has(n.id);
    const col = colorFor(n);
    const r = n.layer === 'pathogen' || n.layer === 'pathway' ? 11 : (n.layer === 'effector' ? 9 : 7.5);
    const isSel = sel === n.id;
    const op = isHi ? 1 : 0.22;
    const lblX = n.layer === 'pathway' ? p.x + 14 : (n.layer === 'pathogen' ? p.x - 14 : p.x + 12);
    const anchor = n.layer === 'pathogen' ? 'end' : 'start';
    const shortLbl = n.label.length > 26 ? n.label.slice(0, 25) + '…' : n.label;
    svg += `<g style="cursor:pointer;" opacity="${op}" onclick="selectNetworkNode('${esc(n.id)}')">`;
    if (isSel) {
      svg += `<circle cx="${p.x}" cy="${p.y}" r="${r + 5}" fill="none" stroke="#c98a1d" stroke-width="2.5" />`;
    }
    svg += `<circle cx="${p.x}" cy="${p.y}" r="${r}" fill="${col}" stroke="#ffffff" stroke-width="1.8" />`;
    svg += `<text x="${lblX}" y="${p.y + 3.5}" text-anchor="${anchor}" font-size="${n.layer === 'rgene' ? '10.5' : '11'}" font-weight="${isSel || n.layer !== 'rgene' ? '700' : '600'}" fill="#0f291e">${esc(shortLbl)}</text>`;
    svg += `</g>`;
  });
  svg += `</svg>`;
  wrap.innerHTML = svg;

  // Update summary badge
  const sumEl = document.getElementById('ai-network-stats');
  if (sumEl) {
    sumEl.textContent = `${visNodes.length} nodes · ${visEdges.length} directed host–pathogen / pathway interactions`;
  }
  renderSelectedNetworkInspector();
}

function selectNetworkNode(nodeId) {
  AI_STATE.selectedNetNode = AI_STATE.selectedNetNode === nodeId ? null : nodeId;
  renderHostPathogenNetwork();
}

function renderSelectedNetworkInspector() {
  const box = document.getElementById('ai-network-inspector');
  const net = AI_STATE.network;
  if (!box || !net) return;
  if (!AI_STATE.selectedNetNode) {
    // Show top hubs by degree centrality
    const topHubs = [...net.nodes].sort((a, b) => b.degree - a.degree).slice(0, 6);
    box.innerHTML = `
      <h4 class="card-title mb-1" style="font-size:0.88rem;">Network Hub Centrality (Click Any Node to Inspect)</h4>
      <p class="xs muted mb-2">Nodes ranked by degree centrality across rust pathogens, Avr effectors, cloned wheat R-genes, and GO/PO defense pathways.</p>
      <div class="table-wrap"><table class="data-table">
        <thead><tr><th>Node</th><th>Layer</th><th>Degree</th><th>Hub Score</th></tr></thead>
        <tbody>${topHubs.map((n) => `<tr style="cursor:pointer;" onclick="selectNetworkNode('${esc(n.id)}')">
          <td><strong>${esc(n.label)}</strong></td>
          <td><span class="badge badge-teal">${esc(n.layer)}</span></td>
          <td class="mono">${n.degree}</td>
          <td class="mono">${(n.hub_score * 100).toFixed(0)}%</td>
        </tr>`).join('')}</tbody>
      </table></div>`;
    return;
  }
  const n = net.nodes.find((x) => x.id === AI_STATE.selectedNetNode);
  if (!n) return;
  const relEdges = net.edges.filter((e) => e.source === n.id || e.target === n.id);
  const neighbors = relEdges.map((e) => {
    const otherId = e.source === n.id ? e.target : e.source;
    const other = net.nodes.find((x) => x.id === otherId);
    return other ? `<button class="tag-pill" style="margin:0.15rem;" onclick="selectNetworkNode('${esc(other.id)}')">${esc(other.label)} (${esc(e.label)})</button>` : '';
  }).join('');

  const m = n.meta || {};
  const metaRows = Object.entries(m).filter(([, v]) => v && (!Array.isArray(v) || v.length)).map(([k, v]) =>
    `<tr><td class="mono xs"><strong>${esc(k)}</strong></td><td class="xs">${esc(Array.isArray(v) ? v.join(', ') : v)}</td></tr>`
  ).join('');

  box.innerHTML = `
    <div class="flex-between mb-1">
      <h4 class="card-title" style="margin:0;font-size:0.95rem;">${esc(n.label)}</h4>
      <div class="flex-row" style="gap:0.3rem;">
        ${n.layer === 'rgene' ? `<button class="btn btn-primary btn-xs" onclick="openGeneModal('${esc(n.label)}')">Open Gene Modal</button>` : ''}
        <button class="btn btn-outline btn-xs" onclick="selectNetworkNode('${esc(n.id)}')">Reset</button>
      </div>
    </div>
    <div class="flex-row mb-2" style="gap:0.4rem;">
      <span class="badge badge-teal">Layer: ${esc(n.layer)}</span>
      <span class="badge badge-amber">Degree: ${n.degree}</span>
      <span class="badge badge-indigo">Hub Score: ${(n.hub_score * 100).toFixed(0)}%</span>
    </div>
    <div class="table-wrap mb-2"><table class="data-table"><tbody>${metaRows}</tbody></table></div>
    <div class="xs muted mb-1"><strong>Connected Nodes (${relEdges.length}):</strong></div>
    <div>${neighbors}</div>
  `;
}

/* ---------- 3. Grounded Bilingual RustAtlas AI Copilot (Backend + Client RAG Fallback) ---------- */
function setCopilotPrompt(text) {
  const inp = document.getElementById('ai-copilot-input');
  if (inp) {
    inp.value = text;
    runAiCopilot();
  }
}

function answerCopilotClientSide(query, lang) {
  const ql = query.toLowerCase();
  const tokens = (ql.match(/[a-z0-9_/-]+|[\u4e00-\u9fff]{2,}/g) || []).filter((t) => t.length >= 2);
  const genes = STATE.genes || [];
  const uncloned = STATE.uncloned || [];
  const lit = STATE.literature || [];

  const matchedGenes = genes.map((g) => {
    const base = String(g.gene_symbol || '').toLowerCase().split('/')[0];
    const blob = `${g.gene_symbol} ${g.disease} ${g.structural_class} ${g.chromosome_arm} ${g.origin_taxon} ${g.cloning_method} ${g.diagnostic_marker} ${g.domain_architecture}`.toLowerCase();
    let sc = ql.includes(base) ? 10 : 0;
    tokens.forEach((t) => { if (blob.includes(t)) sc += 1; });
    return [sc, g];
  }).filter((x) => x[0] > 0).sort((a, b) => b[0] - a[0]).slice(0, 4).map((x) => x[1]);

  const matchedUncloned = uncloned.map((u) => {
    const sym = String(u.gene_symbol || u.locus_symbol || '').toLowerCase();
    const blob = `${u.gene_symbol} ${u.disease} ${u.chromosome_arm} ${u.origin_taxon} ${u.diagnostic_markers} ${u.recommended_cloning_strategy}`.toLowerCase();
    let sc = sym && ql.includes(sym) ? 10 : 0;
    tokens.forEach((t) => { if (blob.includes(t)) sc += 1; });
    return [sc, u];
  }).filter((x) => x[0] > 0).sort((a, b) => b[0] - a[0]).slice(0, 3).map((x) => x[1]);

  const matchedLit = lit.map((p) => {
    const blob = `${p.title} ${p.authors} ${p.genes} ${p.journal} ${p.year}`.toLowerCase();
    let sc = 0;
    tokens.forEach((t) => { if (blob.includes(t)) sc += 1; });
    return [sc, p];
  }).filter((x) => x[0] > 0).sort((a, b) => b[0] - a[0]).slice(0, 4).map((x) => x[1]);

  const actions = [];
  if (/vigs|sifi|si-fi|沉默|bsmv/.test(ql)) actions.push({ label: 'Open si-Fi21 VIGS Designer', label_zh: '打开 si-Fi21 VIGS 设计器', group: 'tools', sub: 'vigs' });
  if (/primer|kasp|pcr|引物|标记/.test(ql)) actions.push({ label: 'Open Primer-BLAST & KASP', label_zh: '打开 Primer-BLAST 与 KASP', group: 'tools', sub: 'primerblast' });
  if (/pyramid|stack|durable|聚合|持久|2bs|conflict/.test(ql)) actions.push({ label: 'Open Pyramiding & 20-Season Simulator', label_zh: '打开基因聚合与 20 季模拟器', group: 'breeding', sub: 'pyramid' });
  if (/ems|mutrenseq|mutchromseq|stam|priorit|random forest|neural|诱变|排序|候选|yrnam/.test(ql)) actions.push({ label: 'Open AI Gene Prioritizer (RF + NN)', label_zh: '打开 AI 候选基因排序 (RF + NN)', group: 'tools', sub: 'aiprioritize' });
  if (/avr|network|pdb|resistosome|互作|网络|抗病小体|7xe0/.test(ql)) actions.push({ label: 'Open Host–Pathogen AI Network', label_zh: '打开寄主–病原互作网络', group: 'tools', sub: 'network' });

  const parts = [];
  if (matchedGenes.length) {
    parts.push(lang === 'zh' ? '从 RustAtlas 核验数据库检索到的已克隆抗病基因：' : 'Verified Cloned R-Genes Retrieved from RustAtlas:');
    matchedGenes.forEach((g) => {
      parts.push(`• ${g.gene_symbol} (${g.disease}, ${g.resistance_type}, Chr ${g.chromosome_arm}): ${g.structural_class} | NCBI ${g.ncbi_accession || 'N/A'} | Marker: ${g.diagnostic_marker || 'See registry'} | Method: ${g.cloning_method || 'Curated'}.`);
    });
  }
  if (matchedUncloned.length) {
    parts.push(lang === 'zh' ? '\n严格分离的未克隆定位位点：' : '\nStrictly Separated Uncloned Mapped Loci:');
    matchedUncloned.forEach((u) => {
      parts.push(`• ${u.gene_symbol} (${u.disease}, ${u.resistance_type}, Chr ${u.chromosome_arm}): Markers: ${u.diagnostic_markers} | Recommended cloning strategy: ${u.recommended_cloning_strategy}.`);
    });
  }
  if (/pyramid|stack|durable|聚合|持久|2bs/.test(ql)) {
    parts.push(lang === 'zh'
      ? '\n三锈持久抗性基因聚合建议：采用成株期广谱骨架 Lr34 (7DS, ABCG) 或 Lr67 (4DL, STP13) + 机制正交的主效受体 Yr15/WTK1 (1BS) + Sr62/WTK5 (1DS) + Lr21 (1DS)，注意规避 2BS 染色体臂上的 Yr27 / Lr13 等位冲突。'
      : '\nDurable 3-Rust Pyramid Recommendation: Pair a broad-spectrum APR backbone (Lr34 on 7DS or Lr67 on 4DL) with mechanistically orthogonal ASR receptors (Yr15/WTK1 on 1BS + Sr62/WTK5 on 1DS + Lr21 on 1DS), avoiding the Yr27 / Lr13 allelic conflict on 2BS.');
  }
  if (matchedLit.length) {
    parts.push(lang === 'zh' ? '\n核验支撑文献：' : '\nVerified Supporting Literature:');
    matchedLit.forEach((p) => parts.push(`• ${p.authors} (${p.year}) ${p.title} (${p.journal}, doi:${p.doi})`));
  }
  if (!parts.length) {
    parts.push(lang === 'zh'
      ? '未匹配到特定基因。可尝试检索 YrNAM、Lr47、Lr28、Sr35、三锈持久聚合方案或 EMS 候选基因排序。'
      : 'No exact gene matched. Try asking about YrNAM, Lr47, Lr28, Sr35, 3-rust gene pyramiding, or MODP EMS candidate prioritization.');
  }

  return {
    mode: 'Client-Side RustAtlas Grounded RAG (Zero-Hallucination Local Engine)',
    query,
    answer: parts.join('\n'),
    matched_genes: matchedGenes,
    matched_uncloned: matchedUncloned,
    citations: matchedLit,
    actions: actions.slice(0, 3),
  };
}

async function runAiCopilot() {
  const inp = document.getElementById('ai-copilot-input');
  const feed = document.getElementById('ai-copilot-feed');
  if (!inp || !feed) return;
  const q = inp.value.trim();
  if (!q) return;
  const lang = typeof window.getCurrentLanguage === 'function' ? window.getCurrentLanguage() : 'en';

  const placeholderId = `ai-msg-${Date.now()}`;
  feed.insertAdjacentHTML('beforeend', `
    <div class="ai-chat-user"><strong>${lang === 'zh' ? '提问：' : 'You:'}</strong> ${esc(q)}</div>
    <div class="ai-chat-bot" id="${placeholderId}"><span class="xs muted">${lang === 'zh' ? '正在检索 RustAtlas 核验数据库与 62 篇文献...' : 'Querying verified RustAtlas database & 62 publications...'}</span></div>
  `);
  feed.scrollTop = feed.scrollHeight;
  inp.value = '';

  let res = null;
  try {
    if (!IS_STATIC_PAGES) {
      res = await apiPost('/api/ai/copilot', { query: q, lang });
    } else {
      res = answerCopilotClientSide(q, lang);
    }
  } catch (_) {
    res = answerCopilotClientSide(q, lang);
  }

  const target = document.getElementById(placeholderId);
  if (!target || !res) return;
  const geneBtns = (res.matched_genes || []).map((g) =>
    `<button class="tag-pill" onclick="openGeneModal('${esc(g.gene_symbol)}')">${esc(g.gene_symbol)} (${esc(g.chromosome_arm)})</button>`
  ).join(' ');
  const actBtns = (res.actions || []).map((a) =>
    `<button class="btn btn-primary btn-xs" onclick="navigateTo('${esc(a.group)}','${esc(a.sub)}')">${esc(lang === 'zh' ? (a.label_zh || a.label) : a.label)} →</button>`
  ).join(' ');
  const citeLinks = (res.citations || []).slice(0, 3).map((c) =>
    `<a class="ext-pill ext-pill-ncbi" href="https://doi.org/${encodeURIComponent(c.doi)}" target="_blank" rel="noopener">${esc((c.authors || '').split(',')[0])} (${esc(c.year)}) ↗</a>`
  ).join(' ');

  target.innerHTML = `
    <div class="flex-between mb-1">
      <span class="badge badge-teal">${esc(res.mode)}</span>
    </div>
    <div style="white-space:pre-line;line-height:1.58;font-size:0.84rem;">${esc(res.answer)}</div>
    ${geneBtns ? `<div class="mt-2"><span class="xs muted">${lang === 'zh' ? '直达基因卡片：' : 'Inspect Gene:'}</span> ${geneBtns}</div>` : ''}
    ${actBtns ? `<div class="flex-row mt-2" style="gap:0.4rem;">${actBtns}</div>` : ''}
    ${citeLinks ? `<div class="flex-row mt-2" style="gap:0.35rem;flex-wrap:wrap;">${citeLinks}</div>` : ''}
  `;
  feed.scrollTop = feed.scrollHeight;
}

/* ---------- 4. Stage 2 GO / PO Ontology Standardization & MIAME/MSI QC Validator ---------- */
function renderOntologyPanel() {
  const ont = AI_STATE.ontology;
  const goBox = document.getElementById('ont-go-pills');
  const poBox = document.getElementById('ont-po-pills');
  const tbl = document.getElementById('ont-table-body');
  if (!ont || !tbl) return;

  if (goBox) {
    goBox.innerHTML = ont.go_vocabulary.filter((t) => t.count > 0).map((t) =>
      `<span class="modifier-pill"><code>${esc(t.id)}</code> ${esc(t.label)} <strong>(${t.count})</strong></span>`
    ).join('');
  }
  if (poBox) {
    poBox.innerHTML = ont.po_vocabulary.filter((t) => t.count > 0).map((t) =>
      `<span class="modifier-pill"><code>${esc(t.id)}</code> ${esc(t.label)} <strong>(${t.count})</strong></span>`
    ).join('');
  }
  const q = (document.getElementById('ont-filter')?.value || '').trim().toLowerCase();
  const rows = ont.records.filter((r) => {
    if (!q) return true;
    const blob = `${r.gene_symbol} ${r.disease} ${r.structural_class} ${r.go_terms.map((t) => t.id + ' ' + t.label).join(' ')} ${r.po_terms.map((t) => t.id + ' ' + t.label).join(' ')}`.toLowerCase();
    return blob.includes(q);
  });
  tbl.innerHTML = rows.slice(0, 20).map((r) => `<tr>
    <td><strong style="cursor:pointer;color:var(--primary);" onclick="openGeneModal('${esc(r.gene_symbol)}')">${esc(r.gene_symbol)}</strong></td>
    <td class="mono xs">${esc(r.chromosome_arm)}</td>
    <td class="xs">${r.go_terms.map((t) => `<span class="badge badge-teal" style="margin:1px;" title="${esc(t.label)}">${esc(t.id)}</span>`).join(' ')}</td>
    <td class="xs">${r.po_terms.map((t) => `<span class="badge badge-amber" style="margin:1px;" title="${esc(t.label)}">${esc(t.id)}</span>`).join(' ')}</td>
  </tr>`).join('');
}

function runMiameMsiQc() {
  const fmt = document.getElementById('qc-format')?.value || 'FASTA';
  const emsN = Number(document.getElementById('qc-ems-n')?.value || 0);
  const std = document.getElementById('qc-standard')?.value || 'MIAME';
  const hasOnt = document.getElementById('qc-has-ont')?.checked;
  const hasRaw = document.getElementById('qc-has-raw')?.checked;
  const out = document.getElementById('qc-result-box');
  if (!out) return;

  const checks = [
    { ok: ['FASTA', 'BAM', 'VCF', 'JSON-LD'].includes(fmt), text: `Harmonized data format (${fmt}) complies with RustOmics Atlas Stage 2 schema.` },
    { ok: emsN >= 2, text: emsN >= 2 ? `Independent EMS mutant replication (${emsN} alleles) meets MODP causal confidence threshold (≥2).` : `Only ${emsN} EMS mutant(s): recommend ≥2 independent M2 susceptible mutants to filter background point mutations.` },
    { ok: Boolean(hasOnt), text: hasOnt ? 'Controlled vocabulary GO & PO ontological tags attached.' : 'Missing GO / PO controlled vocabulary — auto-annotate via RustAtlas Ontology tool before submission.' },
    { ok: Boolean(hasRaw), text: hasRaw ? `${std} metadata & raw read accession (SRA/CNCB) verified.` : `Incomplete ${std} metadata — include inoculation race, dpi, temperature & BioProject accession.` },
  ];
  const passed = checks.filter((c) => c.ok).length;
  out.innerHTML = `
    <div class="card-subtle" style="border-color:${passed === 4 ? 'var(--primary)' : 'var(--accent-gold)'};">
      <div class="flex-between mb-1">
        <strong>Stage 2 Quality Control Score: ${passed} / 4</strong>
        <span class="badge ${passed === 4 ? 'badge-teal' : 'badge-amber'}">${passed === 4 ? 'MODP / MIAME-MSI Ready' : 'Action Recommended'}</span>
      </div>
      <ul style="margin:0;padding-left:1.1rem;font-size:0.78rem;line-height:1.55;">
        ${checks.map((c) => `<li>${c.ok ? '✅' : '⚠️'} ${esc(c.text)}</li>`).join('')}
      </ul>
    </div>
  `;
}

document.addEventListener('DOMContentLoaded', () => {
  setTimeout(initAiSuite, 350);
});
