/* ==========================================================================
   RustAtlas v2.5 — Interactive Frontend Controller (100% Live API Wired)
   ========================================================================== */

const STATE = {
  overview: null,
  genes: [],
  uncloned: [],
  pangenome: null,
  ems: [],
  avr: [],
  literature: [],
  blastInfo: null,
  genomes: [],
  selectedArm: '2BS',
  exprMode: 'tpm',
  selectedStack: new Set(['Lr21', 'Yr15/WTK1', 'Sr62/WTK5', 'Lr34']),
  lastBlastTsv: '',
  lastPbTsv: '',
  lastSifiTsv: '',
  lastLicTsv: '',
  lastLicFile: 'FullLength_LIC.tsv',
  blastEngine: 'local',
  ncbiBlastTimer: null,
  ncbiSearchMode: 'nuccore',
  copyStore: {},
  iprPollTimer: null,
};

// Representative literature time-course expression baselines (log2(TPM+1)) for Pangenome & Expression tab
const EXPRESSION_DATA = [
  { gene: 'Yr15/WTK1', pathogen: 'Pst', type: 'WTK (ASR)', values: [1.8, 3.6, 5.2, 5.9, 5.4, 4.7], note: 'Rapid early Pst-induced tandem kinase activation (12–48 hpi)' },
  { gene: 'Yr36/WKS1', pathogen: 'Pst', type: 'Kinase-START (HTAP)', values: [1.2, 2.4, 4.1, 5.3, 5.8, 5.5], note: 'High-temperature adult-plant induction peaking 48–72 hpi' },
  { gene: 'Yr5a', pathogen: 'Pst', type: 'NLR-ID (BED)', values: [3.1, 3.8, 4.3, 4.5, 4.0, 3.7], note: 'Constitutive surveillance with moderate haustorial boost' },
  { gene: 'Lr34', pathogen: 'Pt', type: 'ABCG Transporter (APR)', values: [2.9, 3.4, 4.2, 5.1, 5.9, 6.4], note: 'Flag-leaf adult-plant accumulation rising strongly post-48 hpi' },
  { gene: 'Lr67', pathogen: 'Pt', type: 'STP13 Hexose (APR)', values: [2.2, 2.8, 3.9, 4.9, 5.6, 6.1], note: 'Late-stage sugar-starvation response peaking at 72–120 hpi' },
  { gene: 'Lr21', pathogen: 'Pt', type: 'CC-NLR (ASR)', values: [2.7, 3.9, 4.8, 4.6, 4.1, 3.5], note: 'Early hypersensitive burst during appressorium penetration' },
  { gene: 'Lr13/Ne2', pathogen: 'Pt', type: 'CC-NLR (ASR/APR)', values: [2.4, 3.5, 4.4, 5.0, 4.7, 4.2], note: 'Sustained expression across leaf rust colonization window' },
  { gene: 'Sr35', pathogen: 'Pgt', type: 'CC-NLR (ASR)', values: [3.0, 4.5, 5.6, 5.1, 4.3, 3.8], note: 'Rapid AvrSr35-triggered pentameric resistosome signaling' },
  { gene: 'Sr50', pathogen: 'Pgt', type: 'CC-NLR (ASR)', values: [2.8, 4.1, 5.1, 4.8, 4.0, 3.6], note: 'Early HR induction in stem/leaf tissue at 12–24 hpi' },
  { gene: 'Sr62/WTK5', pathogen: 'Pgt', type: 'WTK (ASR)', values: [1.9, 3.7, 5.0, 5.5, 4.9, 4.3], note: 'Strong Pgt-inducible tandem kinase expression' },
  { gene: 'Sr22', pathogen: 'Pgt', type: 'CC-NLR (ASR)', values: [2.5, 3.3, 4.2, 4.7, 4.4, 4.0], note: 'Broad-spectrum Ug99 resistance surveillance profile' },
  { gene: 'Lr14a', pathogen: 'Pt', type: 'Ankyrin-TM (ASR)', values: [1.5, 3.2, 4.9, 5.7, 5.2, 4.4], note: 'Pathogen-induced membrane-localized ankyrin repeat receptor' },
];
const EXPR_TIMEPOINTS = ['0 hpi', '12 hpi', '24 hpi', '48 hpi', '72 hpi', '120 hpi'];

// Literature records are loaded live from /api/literature (61 CrossRef-verified publications)

// Standard genetic code for live EMS Variant Impact Checker
const CODON_TABLE = {
  TTT:'F', TTC:'F', TTA:'L', TTG:'L', TCT:'S', TCC:'S', TCA:'S', TCG:'S',
  TAT:'Y', TAC:'Y', TAA:'*', TAG:'*', TGT:'C', TGC:'C', TGA:'*', TGG:'W',
  CTT:'L', CTC:'L', CTA:'L', CTG:'L', CCT:'P', CCC:'P', CCA:'P', CCG:'P',
  CAT:'H', CAC:'H', CAA:'Q', CAG:'Q', CGT:'R', CGC:'R', CGA:'R', CGG:'R',
  ATT:'I', ATC:'I', ATA:'I', ATG:'M', ACT:'T', ACC:'T', ACA:'T', ACG:'T',
  AAT:'N', AAC:'N', AAA:'K', AAG:'K', AGT:'S', AGC:'S', AGA:'R', AGG:'R',
  GTT:'V', GTC:'V', GTA:'V', GTG:'V', GCT:'A', GCC:'A', GCA:'A', GCG:'A',
  GAT:'D', GAC:'D', GAA:'E', GAG:'E', GGT:'G', GGC:'G', GGA:'G', GGG:'G',
};

// LIC Full-Length Cloning Vector Presets
const FULL_LIC_VECTORS = {
  pcambia: {
    name: 'pCAMBIA-LIC (Plant Binary Expression — 35S/Ubi)',
    fwd: 'TACTTCCAATCCAATGCA',
    rev: 'TTATCCACTTCCAATGTTATTA',
    note: 'T4 DNA Polymerase + dCTP (linearized vector) / dGTP (PCR product); anneal 65°C → 22°C.',
  },
  pbsmv: {
    name: 'pCa-γbLIC / pBSMV-γ-LIC (Cereal Expression / VIGS)',
    fwd: 'AAGGAAGTTTAA',
    rev: 'AACCACCACCACCGT',
    note: 'ApaI linearized vector + T4 DNA Polymerase + dTTP (vector) / dATP (insert).',
  },
  pet: {
    name: 'pET-LIC / pET28a-LIC (E. coli His-Tag Protein Expression)',
    fwd: 'TACTTCCAATCCAATGCA',
    rev: 'TTATCCACTTCCAATGCTATTA',
    note: 'SspI linearized vector + T4 DNA Polymerase + dGTP (vector) / dCTP (insert); TEV-cleavable N-His tag.',
  },
  custom: {
    name: 'Custom LIC Overhangs',
    fwd: '',
    rev: '',
    note: 'User-defined 5′ LIC overhangs.',
  },
};

/* ==========================================================================
   UTILITY HELPERS
   ========================================================================== */
function esc(val) {
  return String(val ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

function showToast(msg) {
  const el = document.getElementById('toast');
  if (!el) return;
  el.textContent = msg;
  el.classList.remove('hidden');
  clearTimeout(window.__toastTimer);
  window.__toastTimer = setTimeout(() => el.classList.add('hidden'), 3200);
}

function copyText(text, label = 'Copied to clipboard') {
  if (!text) return;
  if (navigator.clipboard && navigator.clipboard.writeText) {
    navigator.clipboard.writeText(text).then(() => showToast(label)).catch(() => fallbackCopy(text, label));
  } else {
    fallbackCopy(text, label);
  }
}

function fallbackCopy(text, label) {
  const ta = document.createElement('textarea');
  ta.value = text;
  document.body.appendChild(ta);
  ta.select();
  document.execCommand('copy');
  document.body.removeChild(ta);
  showToast(label);
}

function copyFromStore(key, label = 'Copied to clipboard') {
  if (STATE.copyStore[key]) copyText(STATE.copyStore[key], label);
}

function downloadLicTsv() {
  if (STATE.lastLicTsv) downloadBlob(STATE.lastLicTsv, STATE.lastLicFile);
}

function downloadBlob(content, filename, mime = 'text/tab-separated-values') {
  const blob = new Blob([content], { type: mime });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}

function revcomp(seq) {
  const map = { A:'T', T:'A', C:'G', G:'C', N:'N', a:'t', t:'a', c:'g', g:'c', n:'n' };
  return seq.split('').reverse().map(c => map[c] || 'N').join('');
}

function estimateTm(seq) {
  const s = seq.toUpperCase().replace(/[^ACGT]/g, '');
  const n = s.length;
  if (!n) return 0;
  const gc = (s.match(/[GC]/g) || []).length;
  const at = n - gc;
  if (n < 14) return +(2 * at + 4 * gc).toFixed(1);
  return +(64.9 + 41 * (gc - 16.4) / n).toFixed(1);
}

function gcPct(seq) {
  const s = seq.toUpperCase().replace(/[^ACGT]/g, '');
  if (!s.length) return 0;
  const gc = (s.match(/[GC]/g) || []).length;
  return +(100 * gc / s.length).toFixed(1);
}

function loadFastaIntoTextarea(evt, targetId) {
  const f = evt.target.files && evt.target.files[0];
  if (!f) return;
  const reader = new FileReader();
  reader.onload = () => {
    document.getElementById(targetId).value = String(reader.result || '').trim();
    showToast(`Loaded ${f.name}`);
  };
  reader.readAsText(f);
}

// Runtime API Base & Static GitHub Pages Mode Support
const _urlParams = new URLSearchParams(window.location.search);
if (_urlParams.get('api')) {
  localStorage.setItem('rustatlas_api_base', _urlParams.get('api').replace(/\/+$/, ''));
} else if (_urlParams.get('api') === '') {
  localStorage.removeItem('rustatlas_api_base');
}
const API_BASE = (window.RUSTATLAS_API_BASE || localStorage.getItem('rustatlas_api_base') || '').replace(/\/+$/, '');
const IS_STATIC_PAGES = !API_BASE && (window.location.hostname.endsWith('github.io') || window.location.protocol === 'file:');
const STATIC_CACHE = {};

async function _loadStaticBundle(path) {
  if (!STATIC_CACHE[path]) {
    const r = await fetch(path);
    if (!r.ok) throw new Error(`Static data not found: ${path} (HTTP ${r.status})`);
    STATIC_CACHE[path] = await r.json();
  }
  return STATIC_CACHE[path];
}

function _resolveApiUrl(url) {
  if (!url.startsWith('/api/')) return url;
  return API_BASE ? `${API_BASE}${url}` : url;
}

async function apiGet(url) {
  if (IS_STATIC_PAGES && url.startsWith('/api/')) {
    const [pathOnly, qs] = url.split('?');
    const directMap = {
      '/api/overview': 'api/overview.json',
      '/api/genes': 'api/genes.json',
      '/api/uncloned': 'api/uncloned.json',
      '/api/pangenome': 'api/pangenome.json',
      '/api/ems': 'api/ems.json',
      '/api/avr': 'api/avr.json',
      '/api/blast/info': 'api/blast/info.json',
      '/api/blast/databases': 'api/blast/databases.json',
      '/api/literature': 'api/literature.json',
      '/api/ai/models': 'api/ai/models.json',
      '/api/ai/network': 'api/ai/network.json',
      '/api/ai/ontology': 'api/ai/ontology.json',
    };
    if (directMap[pathOnly]) {
      const data = await _loadStaticBundle(directMap[pathOnly]);
      if (pathOnly === '/api/genes' && qs) {
        const sp = new URLSearchParams(qs);
        const dis = (sp.get('disease') || '').toLowerCase();
        if (dis) return data.filter((g) => String(g.disease || '').toLowerCase().includes(dis));
      }
      return data;
    }
    const seqMatch = pathOnly.match(/^\/api\/genes\/([^/]+)\/sequence$/);
    if (seqMatch) {
      const sym = decodeURIComponent(seqMatch[1]);
      const allSeq = await _loadStaticBundle('api/gene_sequences.json');
      if (allSeq[sym]) return allSeq[sym];
      throw new Error(`No verified sequence cached for ${sym}`);
    }
    const geneMatch = pathOnly.match(/^\/api\/genes\/([^/]+)$/);
    if (geneMatch) {
      const sym = decodeURIComponent(geneMatch[1]);
      const allDet = await _loadStaticBundle('api/gene_details.json');
      if (allDet[sym]) return allDet[sym];
      throw new Error(`Gene ${sym} not found in static snapshot`);
    }
    throw new Error('Live NCBI/UniProt/BLAST backend endpoint requires the RustAtlas Docker server (deploy free from GitHub to Render or Hugging Face Spaces, then pass ?api=YOUR_BACKEND_URL).');
  }

  const r = await fetch(_resolveApiUrl(url));
  if (!r.ok) {
    const err = await r.json().catch(() => ({ error: `HTTP ${r.status}` }));
    throw new Error(err.error || `HTTP ${r.status}`);
  }
  return r.json();
}

async function apiPost(url, payload) {
  if (IS_STATIC_PAGES && url.startsWith('/api/')) {
    throw new Error('This live compute tool (BLAST+, Primer-BLAST, si-Fi21, InterProScan 5, or PhytoPathKit) requires the RustAtlas Docker backend. Deploy this GitHub repo to Render.com or Hugging Face Spaces (free) to enable all live compute tools.');
  }
  const r = await fetch(_resolveApiUrl(url), {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(payload),
  });
  const data = await r.json().catch(() => ({ error: `HTTP ${r.status}` }));
  if (!r.ok || data.error) {
    throw new Error(data.error || `HTTP ${r.status}`);
  }
  return data;
}

/* ==========================================================================
   NAVIGATION & HERO GLOBAL SEARCH
   ========================================================================== */
const GROUP_ALIAS = { markers: 'breeding', literature: 'resources' };
const GROUP_DEFAULTS = window.GROUP_DEFAULTS = {
  home: 'overview',
  genes: 'cloned',
  pangenome: 'matrix',
  tools: 'blast',
  ai: 'prioritize',
  breeding: 'registry',
  resources: 'papers',
};
const GROUP_LABELS = window.GROUP_LABELS = {
  home: 'Home',
  genes: 'Genes',
  pangenome: 'Pangenome',
  tools: 'Tools',
  ai: 'AI',
  breeding: 'Breeding',
  resources: 'Resources',
};

// Dedicated Page Metadata for all 24 standalone routes (#/group/page)
const PAGE_META = window.PAGE_META = {
  'home/overview': { title: 'Overview & Metrics', sub: '', hideHeader: true },
  'home/mission': { title: 'Scientific Mission', sub: 'Bridging Triticeae rust functional cloning, polyploid pangenomics, and durable breeding.' },
  'home/about': { title: 'About & Curation Standards', sub: 'Live NCBI GenBank/GenPept verification, EMBL-EBI InterPro validation, and strict cloned vs. uncloned separation.' },
  'home/news': { title: 'News & Release Changelog', sub: 'Version history, sequence audits, and computational workbench upgrades.' },
  'genes/cloned': {
    title: 'Cloned Wheat Rust R-Genes Catalog',
    sub: '48 curated cloned leaf, stripe, and stem rust resistance genes with verified NCBI & 1-click EMBL-EBI InterPro accessions.',
    actions: '<a class="btn btn-outline btn-sm" href="api/export/genes.csv" download="rust_atlas_cloned_genes.csv">Export Cloned CSV</a><a class="btn btn-primary btn-sm" href="api/export/cloned_cds.fasta" download="RustAtlas_Verified_Cloned_RGenes_CDS.fasta">Download CDS FASTA</a>',
  },
  'genes/uncloned': {
    title: 'Uncloned Mapped Wheat Rust Loci',
    sub: '34 genetically mapped breeding loci awaiting molecular gene isolation — strictly isolated from cloned sequence databases.',
    actions: '<a class="btn btn-outline btn-sm" href="api/export/uncloned.csv" download="rust_atlas_uncloned_loci.csv">Export Uncloned CSV</a>',
  },
  'genes/idiogram': {
    title: '21-Chromosome Hexaploid Wheat Idiogram',
    sub: 'Interactive A, B, and D subgenome arm map + alien translocations with live Arm Zoom Inspector.',
  },
  'pangenome/matrix': {
    title: '56-Subgenome Super-Pangenome CNV Matrix',
    sub: 'Copy-number variation across 30 orthogroup clusters and 56 diploid, tetraploid, and hexaploid Triticeae haploid subgenomes.',
  },
  'pangenome/expression': {
    title: 'Infection-Stage Expression Atlas (0–120 hpi)',
    sub: 'Time-course transcriptional induction profiles across Puccinia triticina, P. striiformis, and P. graminis infection stages.',
  },
  'tools/blast': {
    title: 'NCBI BLAST+ 2.17 & Reference Genome Registry',
    sub: 'Local DNA/protein sequence alignment with graphic coverage track, red/gold pairwise highlighter, and .fa/.fa.gz genome indexing.',
  },
  'tools/primerblast': {
    title: 'SantaLucia NN4 Primer-BLAST & KASP Designer',
    sub: 'Nearest-neighbor thermodynamics, batched blastn-short in silico PCR, Virtual Agarose Gel, and FAM/HEX KASP triads.',
  },
  'tools/lic': {
    title: 'Full-Length Gene Cloning & LIC Primer Designer',
    sub: 'Auto-loaded NCBI-verified spliced CDS with pCAMBIA-LIC, pCa-γbLIC, pET-LIC, or custom overhangs and touchdown cycling specs.',
  },
  'tools/vigs': {
    title: 'si-Fi21 VIGS Target Finder & Reference FASTA Uploader',
    sub: '21-nt AGO1 strand-asymmetry scoring, ungapped off-target scan, drag-and-drop FASTA upload (550 MB), and external RT-qPCR placement.',
  },
  'tools/interpro': {
    title: 'InterPro / UniProt Verifier & 3-Tier InterProScan 5',
    sub: 'Live EMBL-EBI accession verification, 1-click directory for all 48 cloned genes, and UniParc MD5 + live EBI protein domain scanning.',
  },
  'tools/ems': {
    title: 'EMS Alleles & Live Coding Variant Impact Checker',
    sub: 'WT vs. Mutant codon translation, canonical G→A / C→T verification, Walker-A P-loop motif disruption check, and curated EMS alleles.',
  },
  'tools/workbench': {
    title: 'PhytoPathKit Receptor & Effector Scanner',
    sub: 'Real-time Python structural motif classification for host immune receptors (NLR, WTK, RLK) and rust/oomycete effectors.',
  },
  'tools/proteinsearch': {
    title: 'NCBI & UniProt Live Search Hub',
    sub: 'Live E-utilities search across NCBI Nucleotide (GenBank/RefSeq), Protein, Gene, PubMed & UniProtKB with 1-click tool routing.',
  },
  'ai/prioritize': {
    title: 'MODP AI Candidate R-Gene Prioritizer (Random Forest + Neural Network)',
    sub: 'Trained scikit-learn Random Forest (30 trees) & MLP Neural Network prioritizing causal wheat rust R-genes from EMS multi-omics (Dorvlo, Ni & Wang, Trends Plant Sci. 2025).',
  },
  'ai/network': {
    title: 'Host–Pathogen Interaction & Multi-Omics Immunity Network',
    sub: 'Interactive 4-layer network linking rust pathogens, cognate Avr effectors, cloned wheat R-genes, and GO/PO pathways with live hub centrality.',
  },
  'ai/copilot': {
    title: 'RustAtlas Autonomous Database AI Agent (Zero Hallucination)',
    sub: 'Step-by-step multi-tool agent querying SQLite R-genes, uncloned loci, 56-subgenome CNV, RF+NN models, PhytoPathKit simulations & 62 CrossRef papers with strict evidence auditing.',
  },
  'breeding/registry': {
    title: 'Validated Diagnostic Marker Registry',
    sub: 'Curated KASP, STS, CAPS, and SSR marker assays across all cloned R-genes and uncloned breeding loci.',
    actions: '<button class="btn btn-outline btn-sm" onclick="exportMarkersTsv()">Export All Markers TSV</button>',
  },
  'breeding/pyramid': {
    title: 'Gene Pyramiding Conflict Advisor & 20-Season Durability Simulator',
    sub: 'Allelism and chromosome-arm repulsion checks paired with live 30-replicate PhytoPathKit dikaryotic co-evolution modeling.',
    actions: '<button class="btn btn-outline btn-sm" onclick="exportStackMasTsv()">Export Stack MAS TSV</button>',
  },
  'breeding/avr': {
    title: 'Host R-Gene – Pathogen Avr Interactions & Resistosomes',
    sub: 'Cognate rust effectors, verified cryo-EM RCSB PDB structures (7XE0, 7MQQ, 8V1J), and somatic-exchange/LOH escape routes.',
  },
  'resources/papers': {
    title: 'Primary Cloning & Structural Immunity Literature',
    sub: 'CrossRef-verified landmark wheat rust publications with 1-click BibTeX export.',
  },
  'resources/protocols': {
    title: 'Phenotyping Scales & Germplasm Stock Centers',
    sub: 'Stakman (0–4) stem/leaf rust IT scale, McNeal (0–9) stripe rust IT scale, and verified GRIN-Global / SeedStor / CIMMYT repositories.',
  },
  'resources/api': {
    title: 'Live RustAtlas REST API Explorer',
    sub: 'Test live JSON endpoints directly in your browser and copy ready-to-run cURL and Python code snippets.',
  },
  'resources/downloads': {
    title: 'Bulk Verified Downloads & Community Locus Submission',
    sub: 'Download full-length NCBI-verified CDS/protein FASTA and CSV bundles, or submit a newly cloned gene to the SQLite curation queue.',
  },
};

function toggleMobileNav() {
  document.getElementById('primary-nav').classList.toggle('open');
}

function closeAllDropdowns() {
  document.querySelectorAll('.nav-item.open').forEach(el => el.classList.remove('open'));
}

function toggleNavDropdown(evt, group) {
  evt.stopPropagation();
  const item = document.querySelector(`.nav-item[data-nav-group="${group}"]`);
  if (!item) return;
  const wasOpen = item.classList.contains('open');
  closeAllDropdowns();
  if (!wasOpen) {
    item.classList.add('open');
  } else {
    navigateTo(group, GROUP_DEFAULTS[group]);
  }
}

document.addEventListener('click', evt => {
  if (!evt.target.closest('.nav-item')) closeAllDropdowns();
});
document.addEventListener('keydown', evt => {
  if (evt.key === 'Escape') {
    closeAllDropdowns();
    closeGeneModal();
  }
});

function navigateTo(rawGroup, rawSub = null, pushHash = true) {
  let group = GROUP_ALIAS[rawGroup] || rawGroup || 'home';
  let sub = rawSub || GROUP_DEFAULTS[group] || 'overview';
  // Backward-compatible redirect if old tools/ai* hash is visited
  if (group === 'tools' && (sub === 'aiprioritize' || sub === 'network' || sub === 'copilot')) {
    group = 'ai';
    if (sub === 'aiprioritize') sub = 'prioritize';
  }
  closeAllDropdowns();

  // Hide all group sections & show target group section
  document.querySelectorAll('.page-section').forEach(s => s.classList.add('hidden'));
  const sec = document.getElementById(`sec-${group}`);
  if (sec) sec.classList.remove('hidden');

  // Top nav active state
  document.querySelectorAll('.nav-btn').forEach(b => {
    b.classList.toggle('active', b.dataset.tab === group);
  });
  document.getElementById('primary-nav').classList.remove('open');

  // Show only the dedicated page panel inside this group
  if (sec) {
    sec.querySelectorAll('.sub-panel').forEach(p => p.classList.add('hidden'));
    const target = document.getElementById(`${group}-${sub}`);
    if (target) target.classList.remove('hidden');
  }

  // Highlight active dropdown item across the menu
  document.querySelectorAll('.dropdown-item').forEach(item => {
    item.classList.toggle('active', item.dataset.group === group && item.dataset.sub === sub);
  });

  // Hero banner only on Home > Overview
  const hero = document.getElementById('home-hero-banner');
  if (hero) hero.classList.toggle('hidden', !(group === 'home' && sub === 'overview'));

  // Dedicated Page Header & Breadcrumb
  const metaKey = `${group}/${sub}`;
  const meta = PAGE_META[metaKey] || { title: sub, sub: '' };
  const hdr = document.getElementById('page-header-bar');
  if (hdr) {
    if (meta.hideHeader) {
      hdr.classList.add('hidden');
    } else {
      hdr.classList.remove('hidden');
      document.getElementById('page-breadcrumb').innerHTML =
        `<a onclick="navigateTo('home','overview')">Home</a>` +
        `<span class="breadcrumb-sep">›</span>` +
        `<a onclick="navigateTo('${group}','${GROUP_DEFAULTS[group]}')">${esc(GROUP_LABELS[group] || group)}</a>` +
        `<span class="breadcrumb-sep">›</span>` +
        `<span class="breadcrumb-current">${esc(meta.title)}</span>`;
      document.getElementById('page-title').textContent = meta.title;
      document.getElementById('page-subtitle').textContent = meta.sub || '';
      document.getElementById('page-actions').innerHTML = meta.actions || '';
    }
  }

  document.title = meta.hideHeader
    ? 'RustAtlas — Wheat Rust Resistance Genomics & Molecular Breeding Portal'
    : `${meta.title} — RustAtlas`;

  const targetHash = `#/${group}/${sub}`;
  if (pushHash && window.location.hash !== targetHash) {
    history.pushState(null, '', targetHash);
  }
  if (typeof window.applyCurrentLanguage === 'function') {
    window.applyCurrentLanguage();
  }
  window.scrollTo({ top: 0, behavior: 'smooth' });
}

function setSubTab(group, sub) {
  navigateTo(group, sub);
}

function applyRouteFromHash() {
  const h = (window.location.hash || '').replace(/^#\/?/, '').trim();
  if (!h) {
    navigateTo('home', 'overview', false);
    return;
  }
  const parts = h.split('/').filter(Boolean);
  const g = GROUP_ALIAS[parts[0]] || (GROUP_DEFAULTS[parts[0]] ? parts[0] : 'home');
  const s = parts[1] && document.getElementById(`${g}-${parts[1]}`) ? parts[1] : GROUP_DEFAULTS[g];
  navigateTo(g, s, false);
}

window.addEventListener('hashchange', applyRouteFromHash);

function quickJumpGene(sym) {
  navigateTo('genes', 'cloned');
  openGeneModal(sym);
}

function quickJumpUncloned(sym) {
  navigateTo('genes', 'uncloned');
  document.getElementById('filter-uncloned-q').value = sym;
  renderUnclonedTable();
}

function runHeroSearch() {
  const q = (document.getElementById('hero-search-input').value || '').trim();
  if (!q) return navigateTo('genes', 'cloned');
  const ql = q.toLowerCase();

  // Exact cloned gene hit -> open modal immediately
  const exactCloned = STATE.genes.find(g => g.gene_symbol.toLowerCase() === ql || g.gene_symbol.toLowerCase().split('/')[0] === ql);
  if (exactCloned) {
    navigateTo('genes', 'cloned');
    openGeneModal(exactCloned.gene_symbol);
    return;
  }

  // Chromosome arm pattern like 2BS, 7DS, 4AL
  if (/^[1-7][abd][sl]$/i.test(q)) {
    STATE.selectedArm = q.toUpperCase();
    navigateTo('genes', 'idiogram');
    renderIdeogram();
    return;
  }

  // Check if matches cloned genes
  const clonedMatches = STATE.genes.filter(g =>
    `${g.gene_symbol} ${g.disease} ${g.structural_class} ${g.chromosome_arm} ${g.origin_taxon} ${g.ncbi_accession} ${g.interpro_id}`.toLowerCase().includes(ql)
  );
  if (clonedMatches.length > 0) {
    navigateTo('genes', 'cloned');
    document.getElementById('filter-cloned-q').value = q;
    renderClonedTable();
    return;
  }

  // Check uncloned loci
  const uncMatches = STATE.uncloned.filter(u =>
    `${u.gene_symbol} ${u.linked_loci} ${u.chromosome_arm} ${u.origin_taxon} ${u.diagnostic_markers}`.toLowerCase().includes(ql)
  );
  if (uncMatches.length > 0) {
    navigateTo('genes', 'uncloned');
    document.getElementById('filter-uncloned-q').value = q;
    renderUnclonedTable();
    return;
  }

  // Fallback to cloned search
  navigateTo('genes', 'cloned');
  document.getElementById('filter-cloned-q').value = q;
  renderClonedTable();
  showToast(`No exact match for "${q}" — showing filtered view`);
}

function copyRustAtlasBibtex() {
  const bib = `@misc{Dorvlo2026_RustAtlas,
  author       = {Dorvlo, Innocent Kwaku},
  title        = {{RustAtlas: An Integrated Wheat Rust Resistance Genomics, Super-Pangenome, and Molecular Breeding Portal (v2.5)}},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24669076},
  url          = {https://doi.org/10.5281/zenodo.24669076}
}`;
  copyText(bib, 'RustAtlas BibTeX copied to clipboard');
}

/* ==========================================================================
   INITIALIZATION & DATA LOADING
   ========================================================================== */
async function initApp() {
  try {
    const [overview, genes, uncloned, pangenome, ems, avr, blastInfo, genomes, literature] = await Promise.all([
      apiGet('/api/overview'),
      apiGet('/api/genes'),
      apiGet('/api/uncloned'),
      apiGet('/api/pangenome'),
      apiGet('/api/ems'),
      apiGet('/api/avr'),
      apiGet('/api/blast/info'),
      apiGet('/api/blast/databases'),
      apiGet('/api/literature'),
    ]);
    STATE.overview = overview;
    STATE.genes = genes;
    STATE.uncloned = uncloned;
    STATE.pangenome = pangenome;
    STATE.ems = ems;
    STATE.avr = avr;
    STATE.blastInfo = blastInfo;
    STATE.genomes = genomes;
    STATE.literature = literature;

    hydrateOverview();
    populateGeneSelectors();
    hydrateGenomeDropdowns();
    renderClonedTable();
    renderUnclonedTable();
    renderIdeogram();
    renderPangenomeHeatmap();
    renderExpressionHeatmap();
    renderInterproDirectory();
    renderEmsTable();
    renderMarkerRegistry();
    renderStackChips();
    renderAvrTable();
    renderLiteratureCards();
    updateApiSnippets();
    renderGenomeRegistry();

    // Preload Sr35 CDS into Full-Length LIC & InterProScan smoothly
    loadLicGeneSequence();
    loadProteinForInterproScan();
    applyRouteFromHash();
    if (typeof window.applyCurrentLanguage === 'function') {
      window.applyCurrentLanguage();
    }
  } catch (err) {
    console.error(err);
    showToast(`Initialization error: ${err.message}`);
  }
}

function hydrateOverview() {
  const k = STATE.overview.kpis;
  const set = (id, v) => { const el = document.getElementById(id); if (el) el.textContent = v; };
  set('kpi-cloned', k.cloned_genes);
  set('kpi-uncloned', k.uncloned_genes);
  set('kpi-verified-seq', STATE.blastInfo ? STATE.blastInfo.nucl_sequences : '43');
  set('kpi-subgenomes', `${k.assemblies} / ${k.haploid_subgenomes}`);
  set('kpi-ems-avr', `${k.curated_ems_alleles} / ${k.avr_structural_records}`);
  set('tab-count-cloned', k.cloned_genes);
  set('tab-count-uncloned', k.uncloned_genes);

  const bBanner = document.getElementById('blast-db-banner');
  if (bBanner && STATE.blastInfo) {
    bBanner.textContent = `BLAST+ Engine: ${STATE.blastInfo.blast_version || 'NCBI BLAST+ 2.17'} · ${STATE.blastInfo.nucl_sequences} verified CDS & ${STATE.blastInfo.prot_sequences} verified protein sequences indexed locally.`;
  }
  renderOverviewBreakdowns();
}

function renderOverviewBreakdowns() {
  if (!STATE.overview) return;
  const drawBars = (elId, rows, keyCol, barClass = '') => {
    const el = document.getElementById(elId);
    if (!el || !rows) return;
    const maxV = Math.max(1, ...rows.map(r => r.count || 0));
    el.innerHTML = rows.slice(0, 7).map(r => {
      const pct = Math.round(100 * (r.count / maxV));
      return `<div class="bar-row">
        <span class="xs" style="font-weight:600;color:var(--text-main);overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(r[keyCol])}">${esc(r[keyCol])}</span>
        <div class="bar-track"><div class="bar-fill ${barClass}" style="width:${pct}%"></div></div>
        <span class="mono xs" style="text-align:right;font-weight:700;">${r.count}</span>
      </div>`;
    }).join('');
  };
  drawBars('chart-by-disease', STATE.overview.by_disease, 'disease', '');
  drawBars('chart-by-class', STATE.overview.by_class, 'structural_class', 'bar-fill-gold');
  drawBars('chart-by-tier', STATE.overview.by_tier, 'pangenome_tier', 'bar-fill-indigo');
}

function populateGeneSelectors() {
  // Verified sequence genes first, sorted cleanly
  const verifiedGenes = STATE.genes.filter(g => g.ncbi_verified === 1).sort((a, b) => a.gene_symbol.localeCompare(b.gene_symbol));
  const opts = verifiedGenes.map(g =>
    `<option value="${esc(g.gene_symbol)}" ${g.gene_symbol === 'Sr35' ? 'selected' : ''}>${esc(g.gene_symbol)} — ${esc(g.disease)} (${esc(g.chromosome_arm)}, ${esc(g.ncbi_accession)})</option>`
  ).join('');

  ['pb-gene-select', 'kasp-gene-select', 'lic-gene-select', 'sifi-gene-select'].forEach(id => {
    const sel = document.getElementById(id);
    if (sel) sel.innerHTML = opts;
  });
  const iprSel = document.getElementById('ipr-seq-gene');
  if (iprSel) {
    iprSel.innerHTML = `<option value="">-- Custom / Other Protein Sequence --</option>` + opts;
    iprSel.value = 'Sr35';
  }
}

function hydrateGenomeDropdowns() {
  const nuclGenomes = (STATE.genomes || []).filter(g => g.dbtype === 'nucl');
  const allGenomes = STATE.genomes || [];

  // BLAST target DB dropdown
  const blastSel = document.getElementById('blast-target-db');
  if (blastSel) {
    const baseOpts = `
      <option value="all">All Verified R-Genes + Avrs (${STATE.blastInfo ? STATE.blastInfo.nucl_sequences : 43} seqs)</option>
      <option value="rgene">Cloned Wheat Rust R-Genes Only (41 seqs)</option>
      <option value="avr">Cloned Rust Avr Effectors Only</option>
      <option value="custom">Custom Subject FASTA (Pairwise bl2seq)</option>`;
    const regOpts = allGenomes.map(g =>
      `<option value="genome:${esc(g.db_id)}">[Indexed Ref] ${esc(g.display_name)} (${g.seq_count} seqs, ${g.dbtype})</option>`
    ).join('');
    blastSel.innerHTML = baseOpts + regOpts;
  }

  // Primer-BLAST Design & Check DB dropdowns (nucl only!)
  ['pb-db-mode', 'pb-chk-db-mode'].forEach(id => {
    const sel = document.getElementById(id);
    if (!sel) return;
    const prev = sel.value;
    const baseOpts = `
      <option value="rust_atlas_rgene_cds">Rust Atlas Cloned R-Gene CDS (41 seqs)</option>
      <option value="rust_atlas_all_cds">Rust Atlas All (R-Genes + Avrs) CDS (43 seqs)</option>
      <option value="custom">Custom Homeolog / Paralog FASTA</option>`;
    const regOpts = nuclGenomes.map(g =>
      `<option value="genome:${esc(g.db_id)}">[Ref FASTA] ${esc(g.display_name)} (${g.seq_count} seqs)</option>`
    ).join('');
    sel.innerHTML = baseOpts + regOpts;
    if ([...sel.options].some(o => o.value === prev)) sel.value = prev;
  });

  // si-Fi21 Off-target DB dropdown (nucl only!)
  const sifiSel = document.getElementById('sifi-ot-mode');
  if (sifiSel) {
    const prev = sifiSel.value;
    const baseOpts = `
      <option value="rust_atlas">Rust Atlas Verified R-Gene CDS (41 seqs)</option>
      <option value="custom">Paste Custom Paralog / Homeolog FASTA</option>`;
    const regOpts = nuclGenomes.map(g =>
      `<option value="genome:${esc(g.db_id)}">[Uploaded / Ref FASTA] ${esc(g.display_name)} (${g.seq_count} seqs)</option>`
    ).join('');
    sifiSel.innerHTML = baseOpts + regOpts;
    if ([...sifiSel.options].some(o => o.value === prev)) sifiSel.value = prev;
  }

  renderUploadedSifiRefList();
}

/* ==========================================================================
   TAB 2: CLONED GENES, UNCLONED LOCI & 21-CHR IDIOGRAM
   ========================================================================== */
function resetClonedFilters() {
  document.getElementById('filter-cloned-q').value = '';
  document.getElementById('filter-cloned-disease').value = 'all';
  document.getElementById('filter-cloned-class').value = 'all';
  document.getElementById('filter-cloned-subg').value = 'all';
  renderClonedTable();
}

function diseaseBadge(disease) {
  const d = String(disease || '');
  if (d.includes('Multi')) return `<span class="badge badge-indigo">${esc(d)}</span>`;
  if (d.includes('Leaf')) return `<span class="badge badge-amber">${esc(d)}</span>`;
  if (d.includes('Stripe')) return `<span class="badge badge-teal">${esc(d)}</span>`;
  if (d.includes('Stem')) return `<span class="badge badge-rose">${esc(d)}</span>`;
  return `<span class="badge badge-navy">${esc(d)}</span>`;
}

function renderClonedTable() {
  const q = (document.getElementById('filter-cloned-q').value || '').trim().toLowerCase();
  const dis = document.getElementById('filter-cloned-disease').value;
  const cls = document.getElementById('filter-cloned-class').value;
  const subg = document.getElementById('filter-cloned-subg').value;

  const filtered = STATE.genes.filter(g => {
    if (q) {
      const hay = `${g.gene_symbol} ${g.disease} ${g.structural_class} ${g.domain_architecture} ${g.chromosome_arm} ${g.origin_taxon} ${g.ncbi_accession} ${g.ncbi_protein_accession} ${g.interpro_id} ${g.diagnostic_marker}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    if (dis !== 'all' && !String(g.disease).toLowerCase().includes(dis.toLowerCase())) return false;
    if (cls !== 'all') {
      const sc = `${g.structural_class} ${g.domain_architecture}`.toLowerCase();
      if (!sc.includes(cls.toLowerCase())) return false;
    }
    if (subg !== 'all') {
      if (subg === 'Alien') {
        if (['A', 'B', 'D'].includes(g.subgenome)) return false;
      } else if (g.subgenome !== subg) {
        return false;
      }
    }
    return true;
  });

  document.getElementById('cloned-result-count').textContent = `Showing ${filtered.length} of ${STATE.genes.length} verified cloned wheat rust R-genes`;
  const tbody = document.getElementById('cloned-tbody');
  if (!filtered.length) {
    tbody.innerHTML = `<tr><td colspan="8" class="muted" style="text-align:center;padding:1.5rem;">No cloned genes match the current filters.</td></tr>`;
    return;
  }

  tbody.innerHTML = filtered.map(g => {
    const ncbiHtml = g.ncbi_verified
      ? `<a class="ext-pill ext-pill-ncbi" href="https://www.ncbi.nlm.nih.gov/nuccore/${encodeURIComponent(g.ncbi_accession)}" target="_blank" rel="noopener" onclick="event.stopPropagation()" title="Verified NCBI GenBank Nucleotide">${esc(g.ncbi_accession)} ↗</a>`
      : `<span class="badge badge-navy xs">Pending NCBI</span>`;
    const iprTitle = g.interpro_id_type || 'EMBL-EBI InterPro';
    const iprHtml = g.interpro_id && g.interpro_url
      ? `<a class="ext-pill ext-pill-ipr" href="${esc(g.interpro_url)}" target="_blank" rel="noopener" onclick="event.stopPropagation()" title="${esc(iprTitle)}">IPR: ${esc(g.interpro_id)} ↗</a>`
      : '';

    return `<tr style="cursor:pointer;" onclick="openGeneModal('${esc(g.gene_symbol)}')">
      <td>
        <strong class="italic" style="color:var(--navy-950);">${esc(g.gene_symbol)}</strong>
        <div class="xs muted">${g.year_cloned ? esc(g.year_cloned) : ''} · ${esc(g.pangenome_tier || '')}</div>
      </td>
      <td>${diseaseBadge(g.disease)}<div class="xs muted mt-1">${esc(g.resistance_type || 'ASR')}</div></td>
      <td>
        <div class="small" style="font-weight:700;">${esc(g.structural_class)}</div>
        <div class="xs muted mono">${esc(g.domain_architecture)}</div>
      </td>
      <td><span class="badge badge-navy mono">${esc(g.chromosome_arm)}</span></td>
      <td class="small italic">${esc(g.origin_taxon)}</td>
      <td><div class="flex-row" style="gap:0.35rem;">${ncbiHtml}${iprHtml}</div></td>
      <td><strong class="mono">${esc(g.field_efficacy_pct ?? '—')}%</strong></td>
      <td><button class="btn btn-outline btn-xs" onclick="event.stopPropagation(); openGeneModal('${esc(g.gene_symbol)}')">Inspect</button></td>
    </tr>`;
  }).join('');
}

function resetUnclonedFilters() {
  document.getElementById('filter-uncloned-q').value = '';
  document.getElementById('filter-uncloned-disease').value = 'all';
  document.getElementById('filter-uncloned-rtype').value = 'all';
  document.getElementById('filter-uncloned-strategy').value = 'all';
  renderUnclonedTable();
}

function renderUnclonedTable() {
  const q = (document.getElementById('filter-uncloned-q').value || '').trim().toLowerCase();
  const dis = document.getElementById('filter-uncloned-disease').value;
  const rtype = document.getElementById('filter-uncloned-rtype').value;
  const strat = document.getElementById('filter-uncloned-strategy').value;

  const filtered = STATE.uncloned.filter(u => {
    if (q) {
      const hay = `${u.gene_symbol} ${u.linked_loci} ${u.disease} ${u.chromosome_arm} ${u.origin_taxon} ${u.diagnostic_markers} ${u.cloning_bottleneck} ${u.recommended_cloning_strategy}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    if (dis !== 'all' && !String(u.disease).toLowerCase().includes(dis.toLowerCase())) return false;
    if (rtype !== 'all' && !String(u.resistance_type).toLowerCase().includes(rtype.toLowerCase())) return false;
    if (strat !== 'all' && !String(u.recommended_cloning_strategy).toLowerCase().includes(strat.toLowerCase())) return false;
    return true;
  });

  document.getElementById('uncloned-result-count').textContent = `Showing ${filtered.length} of ${STATE.uncloned.length} strictly separated uncloned/mapped wheat rust loci`;
  const tbody = document.getElementById('uncloned-tbody');
  if (!filtered.length) {
    tbody.innerHTML = `<tr><td colspan="8" class="muted" style="text-align:center;padding:1.5rem;">No uncloned loci match the current filters.</td></tr>`;
    return;
  }

  tbody.innerHTML = filtered.map(u => `<tr>
    <td><strong class="italic" style="color:var(--rose-600);">${esc(u.gene_symbol)}</strong><div class="xs muted">Not yet cloned</div></td>
    <td class="xs mono">${esc(u.linked_loci || '—')}</td>
    <td>${diseaseBadge(u.disease)}<div class="xs muted mt-1">${esc(u.resistance_type)}</div></td>
    <td><span class="badge badge-navy mono">${esc(u.chromosome_arm)}</span></td>
    <td class="small italic">${esc(u.origin_taxon)}</td>
    <td class="xs mono">${esc(u.diagnostic_markers)}</td>
    <td class="xs">
      <div><strong>Bottleneck:</strong> ${esc(u.cloning_bottleneck)}</div>
      <div class="mt-1" style="color:var(--teal-700);"><strong>Strategy:</strong> ${esc(u.recommended_cloning_strategy)}</div>
    </td>
    <td class="xs muted">${esc(u.key_reference)}</td>
  </tr>`).join('');
}

/* 21-Chromosome Idiogram + Arm Zoom Inspector */
function _extractArms(armStr) {
  const s = String(armStr || '').toUpperCase();
  const matches = s.match(/[1-7][ABD][SL]/g);
  return matches ? [...new Set(matches)] : [];
}

function renderIdeogram() {
  const byArm = {};
  const alienMap = {};

  const pushArm = (arm, type, rec) => {
    if (!byArm[arm]) byArm[arm] = { cloned: [], uncloned: [] };
    byArm[arm][type].push(rec);
  };
  const pushAlien = (label, type, rec) => {
    if (!alienMap[label]) alienMap[label] = { cloned: [], uncloned: [] };
    alienMap[label][type].push(rec);
  };

  STATE.genes.forEach(g => {
    const arms = _extractArms(g.chromosome_arm);
    if (arms.length) arms.forEach(a => pushArm(a, 'cloned', g));
    else pushAlien(g.chromosome_arm || 'Alien', 'cloned', g);
  });
  STATE.uncloned.forEach(u => {
    const arms = _extractArms(u.chromosome_arm);
    if (arms.length) arms.forEach(a => pushArm(a, 'uncloned', u));
    else pushAlien(u.chromosome_arm || 'Alien', 'uncloned', u);
  });

  const subgenomes = [
    { key: 'A', title: 'Subgenome A (T. urartu progenitor)', heightsS: [34, 42, 38, 36, 30, 34, 40], heightsL: [52, 56, 54, 50, 56, 48, 52] },
    { key: 'B', title: 'Subgenome B (Ae. speltoides-like)', heightsS: [38, 44, 42, 36, 32, 38, 40], heightsL: [56, 60, 58, 52, 58, 52, 54] },
    { key: 'D', title: 'Subgenome D (Ae. tauschii progenitor)', heightsS: [30, 36, 34, 30, 28, 32, 36], heightsL: [46, 48, 48, 44, 48, 44, 48] },
  ];

  const grid = document.getElementById('idiogram-grid');
  grid.innerHTML = subgenomes.map(sg => {
    const cols = [1, 2, 3, 4, 5, 6, 7].map((num, idx) => {
      const armS = `${num}${sg.key}S`;
      const armL = `${num}${sg.key}L`;
      const cntS = byArm[armS] ? (byArm[armS].cloned.length + byArm[armS].uncloned.length) : 0;
      const cntL = byArm[armL] ? (byArm[armL].cloned.length + byArm[armL].uncloned.length) : 0;
      const clsS = cntS >= 4 ? 'chr-arm-hotspot' : (cntS > 0 ? 'chr-arm-mapped' : 'chr-arm-standard');
      const clsL = cntL >= 4 ? 'chr-arm-hotspot' : (cntL > 0 ? 'chr-arm-mapped' : 'chr-arm-standard');
      const selS = STATE.selectedArm === armS ? 'chr-arm-selected' : '';
      const selL = STATE.selectedArm === armL ? 'chr-arm-selected' : '';

      return `<div class="chr-col">
        <button class="chr-arm-btn chr-arm-s ${clsS} ${selS}" style="height:${sg.heightsS[idx]}px;"
                title="${armS}: ${cntS} loci" onclick="selectIdiogramArm('${armS}')">${cntS || ''}</button>
        <div class="centromere"></div>
        <button class="chr-arm-btn chr-arm-l ${clsL} ${selL}" style="height:${sg.heightsL[idx]}px;"
                title="${armL}: ${cntL} loci" onclick="selectIdiogramArm('${armL}')">${cntL || ''}</button>
        <div class="mono xs" style="margin-top:0.35rem; font-weight:800; color:var(--navy-900);">${num}${sg.key}</div>
      </div>`;
    }).join('');

    return `<div class="subgenome-box">
      <div class="flex-between">
        <strong class="small" style="color:var(--navy-950);">${sg.title}</strong>
        <span class="badge badge-navy mono">1${sg.key}–7${sg.key}</span>
      </div>
      <div class="chr-row">${cols}</div>
    </div>`;
  }).join('');

  // Alien arms pills
  const alienRow = document.getElementById('alien-arms-row');
  const alienKeys = Object.keys(alienMap).sort();
  alienRow.innerHTML = alienKeys.map(k => {
    const tot = alienMap[k].cloned.length + alienMap[k].uncloned.length;
    const active = STATE.selectedArm === k ? 'btn-primary' : 'btn-outline';
    return `<button class="btn ${active} btn-xs mono" onclick="selectIdiogramArm('${esc(k)}')">${esc(k)} (${tot})</button>`;
  }).join('') || '<span class="xs muted">All loci mapped to A/B/D arms.</span>';

  // Render Arm Zoom Inspector
  const zoom = document.getElementById('idiogram-zoom-box');
  const data = byArm[STATE.selectedArm] || alienMap[STATE.selectedArm] || { cloned: [], uncloned: [] };
  const total = data.cloned.length + data.uncloned.length;

  zoom.innerHTML = `
    <div class="flex-between mb-2">
      <div>
        <span class="badge badge-teal mono" style="font-size:0.82rem;">Chromosome Arm: ${esc(STATE.selectedArm)}</span>
        <strong class="small" style="margin-left:0.5rem;">${data.cloned.length} Cloned R-Gene(s) · ${data.uncloned.length} Uncloned Mapped Loci (${total} total)</strong>
      </div>
      ${total > 0 ? `<button class="btn btn-outline btn-xs" onclick="navigateTo('genes','cloned'); document.getElementById('filter-cloned-q').value='${esc(STATE.selectedArm)}'; renderClonedTable();">Filter Cloned Table by ${esc(STATE.selectedArm)}</button>` : ''}
    </div>
    ${total === 0
      ? `<div class="small muted">No curated rust resistance genes currently assigned to arm <strong class="mono">${esc(STATE.selectedArm)}</strong>. Click any teal or rose arm (e.g., <strong>2BS</strong>, <strong>1BS</strong>, <strong>7DS</strong>, <strong>4AL</strong>, <strong>3BS</strong>) to inspect.</div>`
      : `<div class="grid-2">
          <div>
            <div class="xs muted mb-1" style="font-weight:800; text-transform:uppercase;">Cloned R-Genes on ${esc(STATE.selectedArm)} (${data.cloned.length})</div>
            ${data.cloned.length ? data.cloned.map(g => `
              <div class="card-subtle mb-1 flex-between" style="background:#ffffff; padding:0.6rem 0.75rem;">
                <div>
                  <strong class="italic">${esc(g.gene_symbol)}</strong> ${diseaseBadge(g.disease)}
                  <div class="xs muted">${esc(g.structural_class)} · ${esc(g.origin_taxon)} · <span class="mono">${esc(g.ncbi_accession)}</span></div>
                </div>
                <button class="btn btn-primary btn-xs" onclick="openGeneModal('${esc(g.gene_symbol)}')">Inspect</button>
              </div>
            `).join('') : '<div class="xs muted">None cloned on this arm yet.</div>'}
          </div>
          <div>
            <div class="xs muted mb-1" style="font-weight:800; text-transform:uppercase;">Uncloned Mapped Loci on ${esc(STATE.selectedArm)} (${data.uncloned.length})</div>
            ${data.uncloned.length ? data.uncloned.map(u => `
              <div class="card-subtle mb-1" style="background:#fffbeb; border-color:#fde68a; padding:0.6rem 0.75rem;">
                <div class="flex-between">
                  <strong class="italic" style="color:var(--rose-600);">${esc(u.gene_symbol)}</strong>
                  ${diseaseBadge(u.disease)}
                </div>
                <div class="xs muted mt-1">Markers: <span class="mono">${esc(u.diagnostic_markers)}</span></div>
                <div class="xs" style="color:var(--teal-700);">Strategy: ${esc(u.recommended_cloning_strategy)}</div>
              </div>
            `).join('') : '<div class="xs muted">No uncloned loci on this arm.</div>'}
          </div>
        </div>`
    }`;
}

function selectIdiogramArm(arm) {
  STATE.selectedArm = arm;
  renderIdeogram();
}

/* ==========================================================================
   TAB 3: 56-SUBGENOME SUPER-PANGENOME SVG HEATMAP & EXPRESSION
   ========================================================================== */
function renderPangenomeHeatmap() {
  const wrap = document.getElementById('pangenome-svg-wrap');
  if (!STATE.pangenome || !wrap) return;

  const clsF = document.getElementById('pan-class-filter').value;
  const tierF = document.getElementById('pan-tier-filter').value;
  const subs = STATE.pangenome.subgenomes;
  const ogs = STATE.pangenome.orthogroups.filter(o => {
    if (clsF !== 'all' && !String(o.structural_class).toLowerCase().includes(clsF.toLowerCase())) return false;
    if (tierF !== 'all' && o.tier !== tierF) return false;
    return true;
  });

  if (!ogs.length) {
    wrap.innerHTML = `<div class="small muted">No orthogroups match the selected filter.</div>`;
    return;
  }

  const labelW = 195;
  const cellW = 17;
  const cellH = 20;
  const topH = 95;
  const W = labelW + subs.length * cellW + 90;
  const H = topH + ogs.length * cellH + 18;

  const cnvColor = v => (v === 0 ? '#e2e8f0' : v === 1 ? '#99f6e4' : v <= 3 ? '#0d9488' : '#0f172a');

  let svg = `<svg width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="display:block;font-family:var(--font-sans);">`;

  // Subgenome column headers (rotated)
  subs.forEach((s, ci) => {
    const x = labelW + ci * cellW + cellW / 2;
    const plColor = s.ploidy_n === 2 ? '#d97706' : (s.ploidy_n === 4 ? '#4f46e5' : '#0f766e');
    svg += `<rect x="${labelW + ci * cellW + 1}" y="${topH - 8}" width="${cellW - 2}" height="5" rx="2" fill="${plColor}" />`;
    svg += `<text x="${x}" y="${topH - 13}" font-size="9" fill="#334155" transform="rotate(-62 ${x} ${topH - 13})" text-anchor="start">${esc(s.subgenome_id)}</text>`;
  });

  // Rows
  ogs.forEach((og, ri) => {
    const y = topH + ri * cellH;
    svg += `<text x="${labelW - 8}" y="${y + 13}" font-size="10.5" font-weight="700" fill="#0f172a" text-anchor="end">${esc(og.locus_cluster)}</text>`;
    og.values.forEach((val, ci) => {
      const x = labelW + ci * cellW;
      const s = subs[ci];
      const info = `${og.locus_cluster} (${og.orthogroup_id}, ${og.structural_class}) × ${s.subgenome_id} [${s.assembly_name}, ${s.ploidy_level}]: Copy Number = ${val}`;
      svg += `<rect x="${x + 1}" y="${y + 1}" width="${cellW - 2}" height="${cellH - 3}" rx="3" fill="${cnvColor(val)}" style="cursor:pointer;"
                onmouseenter="document.getElementById('pan-hover-info').textContent='${esc(info)}'"
                onclick="showToast('${esc(info)}')"><title>${esc(info)}</title></rect>`;
    });
    // Right presence % badge
    const rx = labelW + subs.length * cellW + 8;
    svg += `<text x="${rx}" y="${y + 13}" font-size="9.5" font-family="var(--font-mono)" fill="#475569">${og.presence_pct}% (${esc(og.tier)})</text>`;
  });

  svg += `</svg>`;
  wrap.innerHTML = svg;
}

function setExprMode(mode) {
  STATE.exprMode = mode;
  document.getElementById('expr-mode-tpm').classList.toggle('active', mode === 'tpm');
  document.getElementById('expr-mode-z').classList.toggle('active', mode === 'zscore');
  renderExpressionHeatmap();
}

function renderExpressionHeatmap() {
  const wrap = document.getElementById('expression-table-wrap');
  if (!wrap) return;
  const dis = document.getElementById('expr-disease-filter').value;
  const rows = EXPRESSION_DATA.filter(r => dis === 'all' || r.pathogen === dis);

  const cellStyle = (val, mode) => {
    if (mode === 'tpm') {
      if (val >= 5.2) return 'background:#0f172a;color:#5eead4;';
      if (val >= 4.0) return 'background:#0d9488;color:#ffffff;';
      if (val >= 2.8) return 'background:#99f6e4;color:#0f766e;';
      return 'background:#f1f5f9;color:#475569;';
    } else {
      if (val >= 1.0) return 'background:#0d9488;color:#ffffff;';
      if (val >= 0.3) return 'background:#99f6e4;color:#0f766e;';
      if (val <= -1.0) return 'background:#ffe4e6;color:#9f1239;';
      return 'background:#f1f5f9;color:#475569;';
    }
  };

  wrap.innerHTML = `<table class="data-table">
    <thead>
      <tr>
        <th>Gene</th>
        <th>Pathogen / Class</th>
        ${EXPR_TIMEPOINTS.map(t => `<th style="text-align:center;">${t}</th>`).join('')}
        <th>Curated Expression Pattern</th>
      </tr>
    </thead>
    <tbody>
      ${rows.map(r => {
        const mean = r.values.reduce((a, b) => a + b, 0) / r.values.length;
        const sd = Math.sqrt(r.values.reduce((a, b) => a + (b - mean) ** 2, 0) / r.values.length) || 1;
        const disp = STATE.exprMode === 'tpm' ? r.values : r.values.map(v => +((v - mean) / sd).toFixed(2));
        return `<tr>
          <td><strong class="italic" style="cursor:pointer;color:var(--teal-700);" onclick="openGeneModal('${esc(r.gene)}')">${esc(r.gene)}</strong></td>
          <td><span class="badge badge-navy">${esc(r.pathogen)}</span> <span class="xs muted">${esc(r.type)}</span></td>
          ${disp.map(v => `<td><div class="hm-cell" style="${cellStyle(v, STATE.exprMode)}">${STATE.exprMode === 'zscore' && v > 0 ? '+' : ''}${v.toFixed(1)}</div></td>`).join('')}
          <td class="xs muted">${esc(r.note)}</td>
        </tr>`;
      }).join('')}
    </tbody>
  </table>`;
}

/* ==========================================================================
   TAB 4 — TOOL 1: LIVE NCBI BLAST+ & REFERENCE GENOME REGISTRY
   ========================================================================== */
function loadBlastSample(key) {
  if (!STATE.blastInfo || !STATE.blastInfo.sample_queries) return;
  document.getElementById('blast-query').value = STATE.blastInfo.sample_queries[key] || '';
  document.getElementById('blast-program').value = 'auto';
  showToast(`Loaded verified sample query (${key})`);
}

function toggleBlastCustomSubject() {
  const mode = document.getElementById('blast-target-db').value;
  document.getElementById('blast-custom-subject-wrap').classList.toggle('hidden', mode !== 'custom');
}

function renderBlastCoverageSvg(qr) {
  const hits = (qr.hits || []).slice(0, 12);
  if (!hits.length) return '';
  const qlen = Math.max(1, qr.query_len || 1);
  const labelW = 92, W = 740, rowH = 18;
  const H = 36 + hits.length * rowH;
  const bitColor = b => (b >= 200 ? '#dc2626' : b >= 80 ? '#9333ea' : b >= 50 ? '#16a34a' : b >= 40 ? '#2563eb' : '#475569');

  let svg = `<div class="card-subtle mb-2" style="background:#ffffff;">
    <div class="flex-between xs mb-1">
      <strong>Graphic Hit Coverage Track — Query (${qlen} ${esc(qr._unit || 'bp')})</strong>
      <span class="mono xs muted">Bit score: <span style="color:#dc2626;">■ ≥200</span> <span style="color:#9333ea;">■ 80–199</span> <span style="color:#16a34a;">■ 50–79</span> <span style="color:#2563eb;">■ 40–49</span> <span style="color:#475569;">■ &lt;40</span></span>
    </div>
    <svg width="100%" height="${H}" viewBox="0 0 ${W} ${H}" style="display:block;">
      <text x="${labelW - 8}" y="16" font-size="10" font-weight="800" fill="#182722" text-anchor="end">Query (${qlen})</text>
      <rect x="${labelW}" y="8" width="${W - labelW - 14}" height="8" rx="4" fill="#182722" />`;

  hits.forEach((h, i) => {
    const y = 26 + i * rowH;
    const lbl = (h.gene_symbol || h.title || 'Hit').slice(0, 13);
    svg += `<text x="${labelW - 8}" y="${y + 10}" font-size="10" font-weight="600" fill="#3f524a" text-anchor="end">${esc(lbl)}</text>`;
    svg += `<rect x="${labelW}" y="${y + 2}" width="${W - labelW - 14}" height="9" rx="3" fill="#eff3f1" />`;
    (h.hsps || []).forEach(hsp => {
      const s = Math.min(hsp.qstart, hsp.qend);
      const e = Math.max(hsp.qstart, hsp.qend);
      const x = labelW + ((s - 1) / qlen) * (W - labelW - 14);
      const w = Math.max(4, ((e - s + 1) / qlen) * (W - labelW - 14));
      svg += `<rect x="${x.toFixed(1)}" y="${y + 2}" width="${w.toFixed(1)}" height="9" rx="3" fill="${bitColor(hsp.bit_score)}"><title>${esc(lbl)}: ${hsp.pident}% ID, bit ${hsp.bit_score}, Query ${s}–${e}</title></rect>`;
    });
  });
  svg += `</svg></div>`;
  return svg;
}

function formatHighlightedAlignment(hsp) {
  const q = hsp.qseq || '';
  const m = hsp.midline || '';
  const s = hsp.hseq || '';
  const chunk = 72;
  let qPos = hsp.qstart || 1;
  let sPos = hsp.sstart || 1;
  const qStep = (hsp.qend >= hsp.qstart) ? 1 : -1;
  const sStep = (hsp.send >= hsp.sstart) ? 1 : -1;
  let out = '';

  for (let i = 0; i < q.length; i += chunk) {
    const qSub = q.slice(i, i + chunk);
    const mSub = m.slice(i, i + chunk);
    const sSub = s.slice(i, i + chunk);
    const qRes = (qSub.match(/[^-]/g) || []).length;
    const sRes = (sSub.match(/[^-]/g) || []).length;
    const qEnd = qPos + qStep * Math.max(0, qRes - 1);
    const sEnd = sPos + sStep * Math.max(0, sRes - 1);

    let qHtml = '', mHtml = '', sHtml = '';
    for (let j = 0; j < qSub.length; j++) {
      const qc = qSub[j], mc = mSub[j] || ' ', sc = sSub[j] || ' ';
      if (qc === '-' || sc === '-') {
        qHtml += `<span class="aln-gap">${esc(qc)}</span>`;
        mHtml += ` `;
        sHtml += `<span class="aln-gap">${esc(sc)}</span>`;
      } else if (mc === ' ') {
        qHtml += `<span class="aln-mm">${esc(qc)}</span>`;
        mHtml += ` `;
        sHtml += `<span class="aln-mm">${esc(sc)}</span>`;
      } else if (mc === '+') {
        qHtml += `<span class="aln-pos">${esc(qc)}</span>`;
        mHtml += `<span class="aln-pos">+</span>`;
        sHtml += `<span class="aln-pos">${esc(sc)}</span>`;
      } else {
        qHtml += `<span class="aln-match">${esc(qc)}</span>`;
        mHtml += `<span class="aln-mid">${esc(mc)}</span>`;
        sHtml += `<span class="aln-match">${esc(sc)}</span>`;
      }
    }
    const qLbl = String(qPos).padStart(5, ' ');
    const sLbl = String(sPos).padStart(5, ' ');
    out += `Query ${qLbl}  ${qHtml}  ${qEnd}\n             ${mHtml}\nSbjct ${sLbl}  ${sHtml}  ${sEnd}\n\n`;
    qPos = qEnd + qStep;
    sPos = sEnd + sStep;
  }
  return out.trim();
}

function setBlastEngine(mode) {
  STATE.blastEngine = mode;
  document.getElementById('blast-eng-local').classList.toggle('active', mode === 'local');
  document.getElementById('blast-eng-ncbi').classList.toggle('active', mode === 'ncbi_remote');
  document.getElementById('blast-local-controls').classList.toggle('hidden', mode !== 'local');
  document.getElementById('blast-remote-controls').classList.toggle('hidden', mode !== 'ncbi_remote');
  document.getElementById('blast-custom-subject-wrap').classList.toggle('hidden', mode !== 'local' || document.getElementById('blast-target-db').value !== 'custom');
  document.getElementById('btn-run-blast').textContent = mode === 'ncbi_remote' ? 'Run Remote NCBI BLAST (Inside Portal)' : 'Run Local BLAST+';
}

function cancelNcbiRemoteBlast() {
  clearTimeout(STATE.ncbiBlastTimer);
  STATE.ncbiBlastTimer = null;
  document.getElementById('btn-run-blast').disabled = false;
  document.getElementById('btn-cancel-ncbi-blast').classList.add('hidden');
  document.getElementById('blast-status-msg').textContent = 'Remote NCBI BLAST polling cancelled.';
}

function renderBlastResults(res) {
  const box = document.getElementById('blast-results');
  STATE.lastBlastTsv = res.tsv || '';
  document.getElementById('btn-dl-blast-tsv').classList.toggle('hidden', !STATE.lastBlastTsv);

  let html = '';
  if (res.engine === 'ncbi_remote') {
    html += `<div class="callout callout-indigo mb-2 xs"><strong>NCBI Remote Live BLAST Complete</strong> · Job RID: <span class="mono">${esc(res.rid)}</span> · Program: <span class="mono">${esc(res.program)}</span> · Database: <strong>${esc(res.database_label || res.database)}</strong></div>`;
  }
  if (res.auto_note) {
    html += `<div class="callout callout-teal mb-2"><strong>Smart Query Guard:</strong> ${esc(res.auto_note)}</div>`;
  }

  (res.queries || []).forEach(qr => {
    qr._unit = res.query_unit || 'bp';
    html += `<div class="card mb-2">
      <div class="mb-2"><strong>Query:</strong> <span class="mono">${esc(qr.query_id)}</span> (Length: ${qr.query_len} ${esc(qr._unit)} · <strong>${qr.n_hits}</strong> hit(s))</div>`;
    if (!qr.hits || !qr.hits.length) {
      html += `<div class="callout callout-amber">No significant alignments found under E-value cutoff. Try relaxing E-value or broadening the Organism Scope.</div></div>`;
      return;
    }

    // 1. Graphic Hit Coverage Track SVG
    html += renderBlastCoverageSvg(qr);

    // 2. Crisp Summary Hit Table
    html += `<div class="table-wrap mb-2"><table class="data-table">
      <thead><tr><th>Subject / Accession</th><th>Organism / Category</th><th>% Identity</th><th>Query Cov</th><th>Align Len</th><th>Mismatches</th><th>Gaps</th><th>E-value</th>${res.engine === 'ncbi_remote' ? '<th>Use</th>' : ''}</tr></thead>
      <tbody>${qr.hits.map(h => {
        const hsp = h.hsps && h.hsps[0];
        const isAtlas = h.gene_symbol && STATE.genes.some(g => g.gene_symbol === h.gene_symbol);
        const subjCell = isAtlas
          ? `<strong style="cursor:pointer;color:var(--primary);text-decoration:underline;" onclick="openGeneModal('${esc(h.gene_symbol)}')">${esc(h.gene_symbol)}</strong><div class="xs mono muted">${esc(h.accession || '')}</div>`
          : (h.ncbi_url
              ? `<a class="ext-pill ext-pill-ncbi" href="${esc(h.ncbi_url)}" target="_blank" rel="noopener">${esc(h.accession)} ↗</a><div class="xs muted mt-1">${esc((h.title || '').replace(h.accession, '').trim().slice(0, 72))}</div>`
              : `<strong>${esc(h.gene_symbol || h.title)}</strong><div class="xs mono muted">${esc(h.accession || '')}</div>`);
        const actionCell = res.engine === 'ncbi_remote'
          ? `<td><div class="flex-row" style="gap:0.25rem;">
              <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(h.accession)}','${h.remote_dbtype === 'uniprot' ? 'uniprot' : (h.remote_dbtype === 'prot' ? 'protein' : 'nuccore')}','view'); navigateTo('tools','proteinsearch');">FASTA</button>
              ${h.remote_dbtype !== 'nucl' ? `<button class="btn btn-dark btn-xs" onclick="fetchAndRouteSequence('${esc(h.accession)}','${h.remote_dbtype === 'uniprot' ? 'uniprot' : 'protein'}','interpro')">InterPro</button>` : `<button class="btn btn-dark btn-xs" onclick="fetchAndRouteSequence('${esc(h.accession)}','nuccore_cds','primerblast')">Primers</button>`}
            </div></td>`
          : '';
        return `<tr>
          <td>${subjCell}</td>
          <td class="small">${esc(h.category || '')} ${h.chromosome_arm ? `(${esc(h.chromosome_arm)})` : ''}</td>
          <td class="mono"><strong>${h.best_pident}%</strong></td>
          <td class="mono">${h.best_qcov}%</td>
          <td class="mono">${hsp ? hsp.align_len : '—'}</td>
          <td class="mono">${h.best_mismatches}</td>
          <td class="mono">${hsp ? hsp.gaps : 0}</td>
          <td class="mono xs">${h.best_evalue}</td>
          ${actionCell}
        </tr>`;
      }).join('')}</tbody>
    </table></div>`;

    // 3. Light-Theme Numbered Pairwise Sequence Alignments (Mismatches in Red, Gaps in Gold!)
    html += `<div class="small" style="font-weight:800; color:var(--primary-dark); margin:0.75rem 0 0.5rem;">Pairwise Sequence Alignments (Top Hits — Mismatches Highlighted in Red, Gaps in Gold)</div>`;
    qr.hits.slice(0, 8).forEach((h, idx) => {
      const hsp = h.hsps && h.hsps[0];
      if (!hsp) return;
      html += `<div class="blast-hit-card">
        <div class="mb-1">
          <strong>#${idx + 1} ${esc(h.title || h.gene_symbol)}</strong> <span class="xs muted">(Subject len: ${h.subject_len || '—'})</span>
          <div class="xs mono mt-1" style="display:flex;flex-wrap:wrap;gap:0.9rem;">
            <span style="color:#1d4ed8;"><strong>Bit:</strong> ${hsp.bit_score}</span>
            <span style="color:#15803d;"><strong>Ident:</strong> ${hsp.identity}/${hsp.align_len} (${hsp.pident}%)</span>
            <span style="color:#dc2626;"><strong>Mismatches:</strong> ${hsp.mismatches} | <strong>Gaps:</strong> ${hsp.gaps}</span>
            <span style="color:#3730a3;"><strong>E:</strong> ${hsp.evalue}</span>
          </div>
        </div>
        <details ${idx < 3 ? 'open' : ''}>
          <summary class="xs muted" style="cursor:pointer;">Toggle Pairwise Alignment</summary>
          <div class="blast-align-light mt-1">${formatHighlightedAlignment(hsp)}</div>
        </details>
      </div>`;
    });

    html += `</div>`;
  });
  box.innerHTML = html;
}

async function runBlastSearch() {
  const query = document.getElementById('blast-query').value.trim();
  if (!query) return showToast('Please paste or load a DNA/protein query sequence first.');
  const btn = document.getElementById('btn-run-blast');
  const status = document.getElementById('blast-status-msg');
  const box = document.getElementById('blast-results');
  btn.disabled = true;

  // Mode B: In-Portal Remote NCBI BLAST (never leaves your website!)
  if (STATE.blastEngine === 'ncbi_remote') {
    clearTimeout(STATE.ncbiBlastTimer);
    status.textContent = 'Submitting query to NCBI BLAST servers...';
    box.innerHTML = `<div class="callout callout-teal small">Submitting your sequence to live NCBI BLAST servers — results will appear right here inside RustAtlas once complete...</div>`;
    try {
      const sub = await apiPost('/api/blast/ncbi_remote/submit', {
        program: document.getElementById('ncbi-blast-program').value,
        database: document.getElementById('ncbi-blast-db').value,
        organism: document.getElementById('ncbi-blast-org').value,
        evalue: document.getElementById('ncbi-blast-evalue').value,
        max_hits: parseInt(document.getElementById('ncbi-blast-maxhits').value, 10) || 15,
        query,
      });
      const rid = sub.rid;
      document.getElementById('btn-cancel-ncbi-blast').classList.remove('hidden');
      status.textContent = `Submitted to NCBI (RID: ${rid}, est. ~${sub.rtoe}s) — polling inside portal...`;
      box.innerHTML = `<div class="callout callout-indigo small">
        <strong>Live NCBI BLAST Running Inside Portal</strong> · Job RID: <span class="mono">${esc(rid)}</span> · Program: <span class="mono">${esc(sub.program)}</span> · Database: <strong>${esc(sub.database_label)}</strong><br/>
        <span class="xs muted">Estimated wait: ~${sub.rtoe}s. Checking status automatically every 5 seconds — stay on this page.</span>
      </div>`;

      const poll = async () => {
        try {
          const st = await apiGet(`/api/blast/ncbi_remote/status/${encodeURIComponent(rid)}`);
          if (st.status === 'READY' && st.result) {
            document.getElementById('btn-cancel-ncbi-blast').classList.add('hidden');
            btn.disabled = false;
            const nHits = (st.result.queries || []).reduce((a, q) => a + q.n_hits, 0);
            status.textContent = `NCBI Remote ${st.result.program} finished in ${st.elapsed_s}s (${nHits} hits, RID ${rid}).`;
            renderBlastResults(st.result);
            showToast(`NCBI BLAST complete (${nHits} hits)`);
            return;
          }
          if (st.status === 'FAILED' || st.status === 'UNKNOWN' || st.error) {
            throw new Error(st.error || `NCBI BLAST job ${rid} failed (${st.status}).`);
          }
          status.textContent = `NCBI BLAST (${rid}): WAITING (${st.elapsed_s}s elapsed)...`;
          STATE.ncbiBlastTimer = setTimeout(poll, 5500);
        } catch (e) {
          document.getElementById('btn-cancel-ncbi-blast').classList.add('hidden');
          btn.disabled = false;
          status.textContent = 'Remote NCBI BLAST failed';
          box.innerHTML = `<div class="callout callout-rose"><strong>Remote NCBI BLAST Error:</strong> ${esc(e.message)}</div>`;
        }
      };
      STATE.ncbiBlastTimer = setTimeout(poll, Math.max(4000, Math.min(8000, (sub.rtoe || 10) * 400)));
    } catch (err) {
      btn.disabled = false;
      status.textContent = 'Submission failed';
      box.innerHTML = `<div class="callout callout-rose"><strong>Remote NCBI Submit Error:</strong> ${esc(err.message)}</div>`;
    }
    return;
  }

  // Mode A: Local RustAtlas BLAST+ 2.17 (Instant)
  status.textContent = 'Running local NCBI BLAST+ 2.17...';
  try {
    const res = await apiPost('/api/blast/run', {
      program: document.getElementById('blast-program').value,
      target_mode: document.getElementById('blast-target-db').value,
      evalue: parseFloat(document.getElementById('blast-evalue').value),
      max_hits: parseInt(document.getElementById('blast-maxhits').value, 10) || 20,
      query,
      subject: document.getElementById('blast-subject').value.trim(),
    });
    status.textContent = `Completed ${res.program} (${res.queries.reduce((a, q) => a + q.n_hits, 0)} hits across ${res.queries.length} query sequence(s)).`;
    renderBlastResults(res);
  } catch (err) {
    box.innerHTML = `<div class="callout callout-rose"><strong>BLAST Error:</strong> ${esc(err.message)}</div>`;
    status.textContent = 'Failed';
  } finally {
    btn.disabled = false;
  }
}

function downloadBlastTsv() {
  if (STATE.lastBlastTsv) downloadBlob(STATE.lastBlastTsv, 'RustAtlas_BLAST_Hits.tsv');
}

async function refreshGenomeRegistry() {
  try {
    STATE.genomes = await apiGet('/api/blast/databases');
    hydrateGenomeDropdowns();
    renderGenomeRegistry();
  } catch (err) {
    showToast(`Failed to refresh registry: ${err.message}`);
  }
}

function renderGenomeRegistry() {
  const wrap = document.getElementById('genome-registry-table');
  if (!wrap) return;
  if (!STATE.genomes.length) {
    wrap.innerHTML = `<div class="small muted">No custom wheat reference genomes indexed yet. Register a local <code>.fa</code> / <code>.fa.gz</code> assembly above, or drag-and-drop a FASTA file in Tool 4 (si-Fi21).</div>`;
    return;
  }
  wrap.innerHTML = `<div class="table-wrap"><table class="data-table">
    <thead><tr><th>DB ID</th><th>Display Name</th><th>Type / Tier</th><th>Sequences</th><th>Size</th><th>Action</th></tr></thead>
    <tbody>
      ${STATE.genomes.map(g => `<tr>
        <td class="mono xs"><strong>${esc(g.db_id)}</strong></td>
        <td class="small">${esc(g.display_name)}</td>
        <td><span class="badge badge-teal">${esc(g.dbtype)}</span> <span class="xs muted">${esc(g.tier || '')}</span></td>
        <td class="mono">${esc(g.seq_count)}</td>
        <td class="mono xs">${g.size_mb ? esc(g.size_mb) + ' MB' : '—'}</td>
        <td><button class="btn btn-danger btn-xs" onclick="deleteRegisteredGenome('${esc(g.db_id)}')">Remove</button></td>
      </tr>`).join('')}
    </tbody>
  </table></div>`;
}

async function registerLocalGenome() {
  const payload = {
    db_id: document.getElementById('reg-db-id').value.trim(),
    display_name: document.getElementById('reg-display-name').value.trim(),
    fasta_path: document.getElementById('reg-fasta-path').value.trim(),
    tier: document.getElementById('reg-tier').value,
    species: 'Triticum aestivum',
    ploidy: 'Hexaploid (AABBDD)',
  };
  if (!payload.fasta_path) return showToast('Enter a valid local .fa or .fa.gz file path.');
  const st = document.getElementById('reg-job-status');
  st.textContent = 'Starting streaming makeblastdb indexing...';
  try {
    const job = await apiPost('/api/blast/databases/register', payload);
    pollGenomeIndexJob(job.job_id, st, () => refreshGenomeRegistry());
  } catch (err) {
    st.textContent = `Error: ${err.message}`;
  }
}

async function pollGenomeIndexJob(jobId, statusEl, onDone) {
  const poll = async () => {
    try {
      const st = await apiGet(`/api/blast/databases/job/${encodeURIComponent(jobId)}`);
      if (st.status === 'done') {
        if (statusEl) statusEl.textContent = `Indexed ${st.record.display_name} (${st.record.seq_count} sequences)!`;
        showToast(`Indexed reference database: ${st.record.display_name}`);
        if (onDone) onDone(st.record);
        return;
      }
      if (st.status === 'failed') {
        if (statusEl) statusEl.textContent = `Indexing failed: ${st.error || 'Unknown error'}`;
        return;
      }
      if (statusEl) statusEl.textContent = `Indexing (${st.status})...`;
      setTimeout(poll, 700);
    } catch (e) {
      if (statusEl) statusEl.textContent = `Poll error: ${e.message}`;
    }
  };
  poll();
}

async function deleteRegisteredGenome(dbId) {
  try {
    await apiPost('/api/blast/databases/delete', { db_id: dbId });
    showToast(`Deleted indexed database ${dbId}`);
    refreshGenomeRegistry();
  } catch (err) {
    showToast(`Delete failed: ${err.message}`);
  }
}

/* ==========================================================================
   TAB 4 — TOOL 2: SANTA LUCIA NN4 PRIMER-BLAST + VIRTUAL GEL + KASP
   ========================================================================== */
function setPrimerBlastMode(mode) {
  document.getElementById('pb-tab-design').classList.toggle('active', mode === 'design');
  document.getElementById('pb-tab-check').classList.toggle('active', mode === 'check');
  document.getElementById('pb-panel-design').classList.toggle('hidden', mode !== 'design');
  document.getElementById('pb-panel-check').classList.toggle('hidden', mode !== 'check');
}

function togglePbCustomDb(which) {
  if (which === 'design') {
    document.getElementById('pb-custom-db-wrap').classList.toggle('hidden', document.getElementById('pb-db-mode').value !== 'custom');
  } else {
    document.getElementById('pb-chk-custom-db-wrap').classList.toggle('hidden', document.getElementById('pb-chk-db-mode').value !== 'custom');
  }
}

function renderVirtualGelSvg(amplicons, title = 'Virtual 1.5% Agarose Gel') {
  const ladder = [2000, 1500, 1000, 750, 500, 300, 200, 100];
  const logY = bp => {
    const clamped = Math.max(80, Math.min(2500, bp));
    const t = (Math.log10(2500) - Math.log10(clamped)) / (Math.log10(2500) - Math.log10(80));
    return 24 + t * 140;
  };
  let svg = `<div class="gel-panel mt-2">
    <div class="flex-between xs mb-1"><strong>${esc(title)}</strong><span class="mono" style="color:#5eead4;">100 bp – 2 kb Ladder vs Predicted PCR Bands</span></div>
    <svg width="100%" height="185" viewBox="0 0 420 185" style="display:block;max-width:440px;">
      <rect x="0" y="0" width="420" height="185" rx="8" fill="#020617" />
      <text x="48" y="15" font-size="10" fill="#94a3b8" text-anchor="middle">Ladder</text>
      <text x="195" y="15" font-size="10" fill="#5eead4" text-anchor="middle">Predicted PCR Product(s)</text>
      ${ladder.map(bp => {
        const y = logY(bp);
        return `<rect x="24" y="${y}" width="48" height="${bp === 500 || bp === 1000 ? 3.2 : 2}" rx="1" fill="#94a3b8" />
                <text x="80" y="${y + 3}" font-size="8.5" font-family="var(--font-mono)" fill="#94a3b8">${bp}</text>`;
      }).join('')}
      ${amplicons.length ? amplicons.slice(0, 8).map(a => {
        const y = logY(a.amplicon_bp);
        const col = a.classification === 'INTENDED' ? '#14b8a6' : (a.classification === 'HIGH_RISK_OFFTARGET' ? '#fb7185' : '#fbbf24');
        return `<rect x="148" y="${y}" width="92" height="3.8" rx="1.5" fill="${col}" />
                <text x="250" y="${y + 3.5}" font-size="9" font-family="var(--font-mono)" fill="${col}">${a.amplicon_bp} bp (${esc(a.subject_gene || a.classification)})</text>`;
      }).join('') : `<text x="195" y="95" font-size="10" fill="#64748b" text-anchor="middle">No amplicons predicted</text>`}
    </svg>
  </div>`;
  return svg;
}

function renderAmpliconBlock(sp) {
  const amps = sp.amplicons || [];
  if (!amps.length) return `<div class="xs muted mt-1">No in silico PCR amplicons detected in selected database.</div>`;
  return amps.slice(0, 8).map(a => {
    const cls = a.classification === 'INTENDED' ? 'badge-teal' : (a.classification === 'HIGH_RISK_OFFTARGET' ? 'badge-rose' : 'badge-amber');
    const fp = a.plus_primer || {};
    const rp = a.minus_primer || {};
    return `<div class="card-subtle mt-1" style="padding:0.65rem 0.8rem;">
      <div class="flex-between xs">
        <div><span class="badge ${cls}">${esc(a.classification)}</span> <strong style="margin-left:0.35rem;">${esc(a.subject_gene || a.subject_id)}</strong> (${a.amplicon_bp} bp · pos ${a.start_1}–${a.end_1})</div>
        <span class="mono muted">F MM: ${fp.total_mm ?? 0} (3′:${fp.mm_3p ?? 0}) · R MM: ${rp.total_mm ?? 0} (3′:${rp.mm_3p ?? 0})</span>
      </div>
      ${fp.dot_alignment ? `<pre class="blast-align-pre mt-1" style="padding:0.5rem 0.7rem;font-size:0.71rem;">F (${esc(fp.primer_id || 'Fwd')}): 5'-${esc(fp.primer_seq)}-3'\nTmpl:       ${esc(fp.dot_alignment)}\nR (${esc(rp.primer_id || 'Rev')}): 5'-${esc(rp.primer_seq)}-3'\nTmpl:       ${esc(rp.dot_alignment)}</pre>` : ''}
    </div>`;
  }).join('');
}

async function runPrimerBlastDesign() {
  const btn = document.getElementById('btn-pb-design');
  const st = document.getElementById('pb-design-status');
  const box = document.getElementById('pb-results');
  btn.disabled = true;
  st.textContent = 'Computing SantaLucia NN4 pairs & running NCBI blastn-short in silico PCR...';
  try {
    const customSeq = document.getElementById('pb-custom-seq').value.trim();
    const res = await apiPost('/api/tools/primer_blast/design', {
      gene_symbol: customSeq ? '' : document.getElementById('pb-gene-select').value,
      sequence: customSeq,
      preset: document.getElementById('pb-preset').value,
      db_mode: document.getElementById('pb-db-mode').value,
      custom_db_fasta: document.getElementById('pb-custom-db').value.trim(),
      max_results: parseInt(document.getElementById('pb-max-results').value, 10) || 5,
    });
    STATE.lastPbTsv = res.oligo_tsv || '';
    document.getElementById('btn-pb-dl-tsv').classList.toggle('hidden', !STATE.lastPbTsv);
    st.textContent = `Screened ${res.candidates_screened} pairs vs ${res.db_label} (${res.n_specific_100}/${res.pairs.length} 100% specific)`;

    const topAmps = res.pairs[0] ? res.pairs[0].specificity.amplicons : [];
    let html = `<div class="callout callout-teal mb-2 xs"><strong>Target:</strong> <span class="mono">${esc(res.target_id)}</span> (${res.target_len_bp} bp) · <strong>Physics:</strong> ${esc(res.salt_conditions)} · <strong>DB:</strong> ${esc(res.db_label)}</div>`;
    html += res.pairs.map(p => {
      const sp = p.specificity;
      const vCls = sp.specificity_verdict === 'SPECIFIC_100' ? 'badge-teal' : 'badge-rose';
      return `<div class="blast-hit-card">
        <div class="flex-between mb-1">
          <div>
            <span class="badge badge-navy mono">Pair #${p.rank}</span>
            <span class="badge ${vCls}" style="margin-left:0.35rem;">${esc(sp.specificity_label)}</span>
            <strong style="margin-left:0.5rem;">Amplicon: ${p.amplicon_bp} bp</strong>
            <span class="xs muted mono"> (pos ${p.start_1}–${p.end_1} · Ta ${p.recommended_ta}°C · ΔTm ${p.delta_tm}°C)</span>
          </div>
          <button class="btn btn-outline btn-xs" onclick="copyText('${esc(p.fwd.seq)}\\n${esc(p.rev.seq)}','Pair #${p.rank} primers copied')">Copy F+R</button>
        </div>
        <div class="table-wrap"><table class="data-table">
          <thead><tr><th>Dir</th><th>Sequence (5′ → 3′)</th><th>Len</th><th>NN4 Tm</th><th>GC%</th><th>3′ ΔG</th><th>GC Clamp</th><th>Self/Hairpin</th></tr></thead>
          <tbody>
            <tr><td><strong>Fwd</strong></td><td class="mono">${esc(p.fwd.seq)}</td><td class="mono">${p.fwd.len}</td><td class="mono">${p.fwd.tm}°C</td><td class="mono">${p.fwd.gc_pct}%</td><td class="mono">${p.fwd.dg_3p}</td><td class="mono">${p.fwd.gc_clamp}</td><td class="mono xs">${p.fwd.self_any}/${p.fwd.hairpin}</td></tr>
            <tr><td><strong>Rev</strong></td><td class="mono">${esc(p.rev.seq)}</td><td class="mono">${p.rev.len}</td><td class="mono">${p.rev.tm}°C</td><td class="mono">${p.rev.gc_pct}%</td><td class="mono">${p.rev.dg_3p}</td><td class="mono">${p.rev.gc_clamp}</td><td class="mono xs">${p.rev.self_any}/${p.rev.hairpin}</td></tr>
          </tbody>
        </table></div>
        <details ${p.rank === 1 ? 'open' : ''} class="mt-1"><summary class="xs muted" style="cursor:pointer;">In Silico PCR Amplicons (${sp.amplicons.length}) &amp; Dot-Mismatch Alignments</summary>
          ${renderAmpliconBlock(sp)}
        </details>
      </div>`;
    }).join('');
    html += renderVirtualGelSvg(topAmps, `Virtual 1.5% Agarose Gel — Top Pair #1 (${res.target_id})`);
    box.innerHTML = html;
  } catch (err) {
    box.innerHTML = `<div class="callout callout-rose"><strong>Primer-BLAST Error:</strong> ${esc(err.message)}</div>`;
    st.textContent = 'Failed';
  } finally {
    btn.disabled = false;
  }
}

async function runPrimerBlastCheck() {
  const btn = document.getElementById('btn-pb-check');
  const st = document.getElementById('pb-check-status');
  const box = document.getElementById('pb-results');
  btn.disabled = true;
  st.textContent = 'Auditing thermodynamic QC & running in silico PCR...';
  try {
    const res = await apiPost('/api/tools/primer_blast/check', {
      fwd_primer: document.getElementById('pb-chk-fwd').value.trim(),
      rev_primer: document.getElementById('pb-chk-rev').value.trim(),
      intended_target: document.getElementById('pb-chk-target').value.trim(),
      db_mode: document.getElementById('pb-chk-db-mode').value,
      custom_db_fasta: document.getElementById('pb-chk-custom-db').value.trim(),
    });
    const sp = res.specificity;
    const vCls = sp.specificity_verdict === 'SPECIFIC_100' ? 'badge-teal' : (sp.specificity_verdict === 'NO_AMPLICON' ? 'badge-amber' : 'badge-rose');
    st.textContent = `Audit complete (${sp.amplicons.length} amplicons found in ${res.db_label})`;

    box.innerHTML = `<div class="blast-hit-card">
      <div class="flex-between mb-1">
        <div><span class="badge ${vCls}">${esc(sp.specificity_label)}</span> <span class="xs muted mono" style="margin-left:0.4rem;">ΔTm ${res.delta_tm}°C · Recommended Ta ${res.recommended_ta}°C</span></div>
        <span class="xs muted">${esc(res.salt_conditions)}</span>
      </div>
      <div class="table-wrap"><table class="data-table">
        <thead><tr><th>Dir</th><th>Sequence (5′ → 3′)</th><th>Len</th><th>NN4 Tm</th><th>GC%</th><th>3′ ΔG</th><th>GC Clamp</th></tr></thead>
        <tbody>
          <tr><td><strong>Fwd</strong></td><td class="mono">${esc(res.fwd.seq)}</td><td class="mono">${res.fwd.len}</td><td class="mono">${res.fwd.tm}°C</td><td class="mono">${res.fwd.gc_pct}%</td><td class="mono">${res.fwd.dg_3p}</td><td class="mono">${res.fwd.gc_clamp}</td></tr>
          <tr><td><strong>Rev</strong></td><td class="mono">${esc(res.rev.seq)}</td><td class="mono">${res.rev.len}</td><td class="mono">${res.rev.tm}°C</td><td class="mono">${res.rev.gc_pct}%</td><td class="mono">${res.rev.dg_3p}</td><td class="mono">${res.rev.gc_clamp}</td></tr>
        </tbody>
      </table></div>
      ${renderAmpliconBlock(sp)}
      ${renderVirtualGelSvg(sp.amplicons, 'Virtual Agarose Gel — Audited Primer Pair')}
    </div>`;
  } catch (err) {
    box.innerHTML = `<div class="callout callout-rose"><strong>Audit Error:</strong> ${esc(err.message)}</div>`;
    st.textContent = 'Failed';
  } finally {
    btn.disabled = false;
  }
}

function downloadPbTsv() {
  if (STATE.lastPbTsv) downloadBlob(STATE.lastPbTsv, 'RustAtlas_PrimerBLAST_Oligos.tsv');
}

async function runKaspDesign(geneOverride = null, targetElId = 'kasp-results') {
  const box = document.getElementById(targetElId);
  if (!box) return;
  box.innerHTML = `<div class="small muted">Designing FAM/HEX KASP triad...</div>`;
  try {
    const gene = geneOverride || document.getElementById('kasp-gene-select').value;
    const snpPos = geneOverride ? 180 : (parseInt(document.getElementById('kasp-snp-pos').value, 10) || 180) - 1;
    const alt = geneOverride ? '' : document.getElementById('kasp-alt-allele').value;
    const rec = await apiPost('/api/tools/design_kasp', { gene_symbol: gene, snp_pos: snpPos, alt_allele: alt });

    box.innerHTML = `<div class="callout callout-teal mt-1">
      <div class="flex-between mb-1">
        <strong>${esc(rec.marker_name)} (${esc(rec.gene_symbol)} · CDS ${rec.cds_len_bp} bp · SNP [${esc(rec.ref_allele)}/${esc(rec.alt_allele)}] @ ${rec.snp_position_1based} bp)</strong>
        <button class="btn btn-outline btn-xs" onclick="copyText('F1_FAM\\t${esc(rec.primer_F1_FAM)}\\nF2_HEX\\t${esc(rec.primer_F2_HEX)}\\nCommon_R\\t${esc(rec.primer_Common_R)}','KASP triad copied')">Copy Triad</button>
      </div>
      <div class="mono xs" style="line-height:1.7;">
        <div><strong>Allele 1 (FAM):</strong> ${esc(rec.primer_F1_FAM)}</div>
        <div><strong>Allele 2 (HEX):</strong> ${esc(rec.primer_F2_HEX)}</div>
        <div><strong>Common Rev:    </strong> ${esc(rec.primer_Common_R)}</div>
      </div>
    </div>`;
  } catch (err) {
    box.innerHTML = `<div class="callout callout-rose"><strong>KASP Error:</strong> ${esc(err.message)}</div>`;
  }
}

/* ==========================================================================
   TAB 4 — TOOL 3: FULL-LENGTH CLONING & LIC PRIMER DESIGNER
   ========================================================================== */
function onLicVectorChange() {
  const v = document.getElementById('lic-vector-select').value;
  document.getElementById('lic-custom-overhangs').classList.toggle('hidden', v !== 'custom');
}

async function loadLicGeneSequence() {
  const sym = document.getElementById('lic-gene-select').value;
  if (!sym) return;
  try {
    const rec = await apiGet(`/api/genes/${encodeURIComponent(sym)}/sequence`);
    const clean = rec.cds_fasta.split('\n').filter(l => !l.startsWith('>')).join('').trim();
    document.getElementById('lic-cds-input').value = clean;
    document.getElementById('lic-status').textContent = `Loaded verified ${sym} CDS (${rec.cds_len_bp} bp, ${rec.nucl_accession})`;
  } catch (e) {
    document.getElementById('lic-status').textContent = `Could not load sequence: ${e.message}`;
  }
}

function pickTerminalCore(seq, isRev, targetTm) {
  let best = null;
  for (let len = 18; len <= 28; len++) {
    if (len > seq.length) break;
    const core = isRev ? revcomp(seq.slice(seq.length - len)) : seq.slice(0, len);
    const tm = estimateTm(core);
    const gc = gcPct(core);
    const clamp = (core.endsWith('G') || core.endsWith('C')) ? 0 : 0.8;
    const pen = Math.abs(tm - targetTm) + clamp + (gc < 40 || gc > 65 ? 2 : 0);
    if (!best || pen < best.pen) best = { core, tm, gc, len, pen };
  }
  return best;
}

function designFullLengthLic() {
  const raw = document.getElementById('lic-cds-input').value.trim();
  const seq = raw.split('\n').filter(l => !l.startsWith('>')).join('').replace(/[^ACGTacgt]/g, '').toUpperCase();
  if (seq.length < 100) return showToast('Provide at least 100 bp of spliced CDS sequence.');

  const vKey = document.getElementById('lic-vector-select').value;
  const vec = FULL_LIC_VECTORS[vKey];
  const fwdOh = vKey === 'custom' ? document.getElementById('lic-custom-fwd').value.trim().toUpperCase() : vec.fwd;
  const revOh = vKey === 'custom' ? document.getElementById('lic-custom-rev').value.trim().toUpperCase() : vec.rev;
  const targetTm = parseFloat(document.getElementById('lic-target-tm').value) || 60;
  const stripStop = document.getElementById('lic-stop-mode').value === 'strip';

  let workingSeq = seq;
  const lastCodon = seq.slice(-3);
  const hasStop = ['TAA', 'TAG', 'TGA'].includes(lastCodon);
  if (stripStop && hasStop) workingSeq = seq.slice(0, -3);

  const f = pickTerminalCore(workingSeq, false, targetTm);
  const r = pickTerminalCore(workingSeq, true, targetTm);
  const fwdFull = fwdOh + f.core;
  const revFull = revOh + r.core;
  const geneLabel = document.getElementById('lic-gene-select').value || 'Target_CDS';
  const extSec = Math.max(30, Math.ceil(workingSeq.length / 1000 * 35));

  STATE.lastLicTsv = `Oligo_Name\tSequence_5to3\tTotal_nt\tCore_Tm_C\tAmplicon_bp\tVector\n${geneLabel}_LIC_F\t${fwdFull}\t${fwdFull.length}\t${f.tm}\t${workingSeq.length}\t${vKey}\n${geneLabel}_LIC_R\t${revFull}\t${revFull.length}\t${r.tm}\t${workingSeq.length}\t${vKey}\n`;
  STATE.lastLicFile = `${geneLabel.replace(/[^A-Za-z0-9_.-]/g, '_')}_FullLength_LIC.tsv`;

  document.getElementById('lic-results').innerHTML = `
    <div class="callout callout-teal mb-2 xs">
      <strong>${esc(vec.name)}</strong> · CDS Length: <strong>${workingSeq.length} bp</strong> ${stripStop && hasStop ? `(Native stop ${lastCodon} stripped for C-term tag fusion)` : `(Native stop ${hasStop ? lastCodon : 'none'} retained)`}<br/>
      <span>${esc(vec.note)}</span>
    </div>
    <div class="table-wrap"><table class="data-table">
      <thead><tr><th>Oligo</th><th>5′ Overhang (lowercase) + Gene Core (UPPER)</th><th>Len</th><th>Core Tm</th><th>GC%</th><th>Copy</th></tr></thead>
      <tbody>
        <tr>
          <td><strong>${esc(geneLabel)}_LIC_F</strong></td>
          <td class="mono"><span style="color:var(--teal-700);">${esc(fwdOh.toLowerCase())}</span><strong>${esc(f.core)}</strong></td>
          <td class="mono">${fwdFull.length} nt</td>
          <td class="mono">${f.tm}°C</td>
          <td class="mono">${f.gc}%</td>
          <td><button class="btn btn-outline btn-xs" onclick="copyText('${esc(fwdFull)}','Forward LIC primer copied')">Copy</button></td>
        </tr>
        <tr>
          <td><strong>${esc(geneLabel)}_LIC_R</strong></td>
          <td class="mono"><span style="color:var(--teal-700);">${esc(revOh.toLowerCase())}</span><strong>${esc(r.core)}</strong></td>
          <td class="mono">${revFull.length} nt</td>
          <td class="mono">${r.tm}°C</td>
          <td class="mono">${r.gc}%</td>
          <td><button class="btn btn-outline btn-xs" onclick="copyText('${esc(revFull)}','Reverse LIC primer copied')">Copy</button></td>
        </tr>
      </tbody>
    </table></div>
    <div class="card-subtle mt-2 flex-between">
      <div class="xs"><strong>Recommended 2-Step High-Fidelity PCR (Q5 / Phusion):</strong> 5 cycles @ Ta = <strong>${(Math.min(f.tm, r.tm) - 2).toFixed(1)}°C</strong> (gene-core annealing) → 28 cycles @ Ta = <strong>68°C</strong> (full-primer annealing), extension <strong>${extSec} s @ 72°C</strong>.</div>
      <button class="btn btn-dark btn-xs" onclick="downloadLicTsv()">Download TSV</button>
    </div>`;
}

/* ==========================================================================
   TAB 4 — TOOL 4: si-Fi21 VIGS + EXTERNAL RT-qPCR + FASTA UPLOADER
   ========================================================================== */
function toggleSifiCustomOt() {
  const mode = document.getElementById('sifi-ot-mode').value;
  document.getElementById('sifi-custom-ot-wrap').classList.toggle('hidden', mode !== 'custom');
}

function designExternalQpcr(fullCds, vigsStart, vigsEnd) {
  if (!fullCds || fullCds.length < 350) return null;
  // Choose a 110-140 bp region >= 60 bp away from [vigsStart, vigsEnd] (1-based)
  const candidates = [];
  if (vigsStart - 1 > 210) candidates.push({ s: Math.max(20, vigsStart - 190), e: vigsStart - 65, side: '5′ upstream of VIGS trigger' });
  if (fullCds.length - vigsEnd > 210) candidates.push({ s: vigsEnd + 65, e: Math.min(fullCds.length - 10, vigsEnd + 195), side: '3′ downstream of VIGS trigger' });
  if (!candidates.length) return null;
  const reg = candidates[0];
  const sub = fullCds.slice(reg.s - 1, reg.e);
  const f = pickTerminalCore(sub, false, 60);
  const r = pickTerminalCore(sub, true, 60);
  if (!f || !r) return null;
  return {
    side: reg.side,
    start: reg.s,
    end: reg.e,
    amplicon: reg.e - reg.s + 1,
    fwd: f,
    rev: r,
  };
}

function renderSifiProfileSvg(res) {
  const bins = res.profile_bins || [];
  if (!bins.length) return '';
  const W = 760, H = 135, mid = 72;
  const maxVal = Math.max(1, ...bins.map(b => Math.max(b.eff_count, b.ot_count)));
  const bw = (W - 60) / bins.length;
  const len = res.target_len_bp || 1;

  let svg = `<div class="card-subtle mt-2 mb-2">
    <div class="flex-between xs mb-1">
      <strong>21-nt siRNA Efficiency (Teal ↑) vs Off-Target Risk (Rose ↓) Profile along ${esc(res.target_id)} (${len} bp)</strong>
      <span class="mono muted">Shaded band = Top Recommended VIGS Trigger #1</span>
    </div>
    <svg width="100%" height="${H}" viewBox="0 0 ${W} ${H}" style="display:block;">`;

  // Highlight top trigger window
  if (res.top_designs && res.top_designs[0]) {
    const d0 = res.top_designs[0];
    const x1 = 40 + ((d0.start_1based - 1) / len) * (W - 60);
    const x2 = 40 + (d0.end_1based / len) * (W - 60);
    svg += `<rect x="${x1}" y="12" width="${Math.max(4, x2 - x1)}" height="${H - 28}" fill="rgba(13,148,136,0.14)" stroke="#0d9488" stroke-dasharray="3,2" />`;
  }

  svg += `<line x1="40" y1="${mid}" x2="${W - 20}" y2="${mid}" stroke="#94a3b8" stroke-width="1" />`;
  bins.forEach((b, i) => {
    const x = 40 + i * bw;
    const hEff = (b.eff_count / maxVal) * 52;
    const hOt = (b.ot_count / maxVal) * 46;
    if (hEff > 0) svg += `<rect x="${x}" y="${mid - hEff}" width="${Math.max(1.5, bw - 1)}" height="${hEff}" fill="#0d9488" />`;
    if (hOt > 0) svg += `<rect x="${x}" y="${mid}" width="${Math.max(1.5, bw - 1)}" height="${hOt}" fill="#e11d48" />`;
  });
  svg += `<text x="36" y="22" font-size="9" fill="#0f766e" text-anchor="end">Eff</text>
          <text x="36" y="${mid + 38}" font-size="9" fill="#e11d48" text-anchor="end">OT</text>
          <text x="40" y="${H - 4}" font-size="9" font-family="var(--font-mono)" fill="#64748b">1 bp</text>
          <text x="${W - 20}" y="${H - 4}" font-size="9" font-family="var(--font-mono)" fill="#64748b" text-anchor="end">${len} bp</text>
    </svg></div>`;
  return svg;
}

async function runSifiDesign() {
  const btn = document.getElementById('btn-run-sifi');
  const st = document.getElementById('sifi-status');
  const box = document.getElementById('sifi-results');
  btn.disabled = true;
  st.textContent = 'Running si-Fi21 21-nt AGO1 efficiency + ungapped NCBI blastn-short off-target scan...';

  try {
    const customSeq = document.getElementById('sifi-custom-seq').value.trim();
    const geneSym = customSeq ? '' : document.getElementById('sifi-gene-select').value;
    const res = await apiPost('/api/tools/sifi_lic', {
      gene_symbol: geneSym,
      sequence: customSeq,
      vector: document.getElementById('sifi-vector').value,
      offtarget_mode: document.getElementById('sifi-ot-mode').value,
      custom_offtarget_fasta: document.getElementById('sifi-custom-ot').value.trim(),
      frag_len: parseInt(document.getElementById('sifi-frag-len').value, 10) || 250,
      max_mismatches: parseInt(document.getElementById('sifi-max-mm').value, 10),
    });

    // Fetch full target CDS to place external RT-qPCR primers >= 60 bp outside VIGS trigger
    let fullCds = '';
    if (customSeq) {
      fullCds = customSeq.split('\n').filter(l => !l.startsWith('>')).join('').replace(/[^ACGTacgt]/g, '').toUpperCase();
    } else if (geneSym) {
      try {
        const sr = await apiGet(`/api/genes/${encodeURIComponent(geneSym)}/sequence`);
        fullCds = sr.cds_fasta.split('\n').filter(l => !l.startsWith('>')).join('').trim();
      } catch (_) {}
    }

    STATE.lastSifiTsv = res.oligo_order_tsv || '';
    document.getElementById('btn-sifi-dl-tsv').classList.toggle('hidden', !STATE.lastSifiTsv);
    st.textContent = `Scanned ${res.total_21nt_sirnas} siRNAs (${res.total_efficient_sirnas} HE · ${res.total_offtarget_sirnas} OT across ${res.offtarget_mode})`;

    let html = `<div class="callout callout-teal mb-2 xs">
      <strong>Target:</strong> <span class="mono">${esc(res.target_id)}</span> (${res.target_len_bp} bp) · <strong>Vector:</strong> ${esc(res.vector.name)} · <strong>Total 21-nt siRNAs:</strong> ${res.total_21nt_sirnas} (<strong>${res.total_efficient_sirnas}</strong> high-efficiency, <strong>${res.total_offtarget_sirnas}</strong> off-target @ ≤${res.max_mismatches} MM)<br/>
      <span><strong>Protocol:</strong> ${esc(res.vector.protocol)}</span>
    </div>`;

    html += renderSifiProfileSvg(res);

    if (res.top_offtargets && res.top_offtargets.length) {
      html += `<div class="callout callout-amber mb-2 xs"><strong>Top Off-Target Paralogs Detected (Avoided in Ranked Windows):</strong> ${res.top_offtargets.slice(0, 6).map(o => `<span class="mono">${esc(o.subject_id)} (${o.hitting_21nt_sirnas} siRNAs)</span>`).join(' · ')}</div>`;
    }

    html += (res.top_designs || []).map(d => {
      const sCls = d.offtarget_sirnas === 0 ? 'badge-teal' : (d.offtarget_sirnas <= 3 ? 'badge-amber' : 'badge-rose');
      const extQpcr = designExternalQpcr(fullCds, d.start_1based, d.end_1based);
      return `<div class="blast-hit-card">
        <div class="flex-between mb-1">
          <div>
            <span class="badge badge-navy mono">Rank #${d.rank}</span>
            <strong style="margin-left:0.35rem;">${esc(d.name)}</strong>
            <span class="badge ${sCls}" style="margin-left:0.35rem;">${d.offtarget_sirnas} Off-Target siRNAs (${esc(d.safety_tier)})</span>
          </div>
          <span class="mono xs">Pos ${d.start_1based}–${d.end_1based} (${d.amplicon_bp} bp) · HE siRNAs: ${d.efficient_sirnas}/${d.total_21nt_sirnas} (${d.efficient_pct}%) · Score ${d.sifi_score}</span>
        </div>
        <div class="table-wrap"><table class="data-table">
          <thead><tr><th>LIC Primer</th><th>Full 5′ → 3′ Sequence (Adaptor + Gene Core)</th><th>Core Tm</th><th>GC%</th><th>Copy</th></tr></thead>
          <tbody>
            <tr><td><strong>${esc(d.name)}_LIC_F</strong></td><td class="mono">${esc(d.fwd_lic_primer)}</td><td class="mono">${d.fwd_tm_core_C}°C</td><td class="mono">${d.fwd_gc_core_pct}%</td><td><button class="btn btn-outline btn-xs" onclick="copyText('${esc(d.fwd_lic_primer)}','LIC Fwd copied')">Copy</button></td></tr>
            <tr><td><strong>${esc(d.name)}_LIC_R</strong></td><td class="mono">${esc(d.rev_lic_primer)}</td><td class="mono">${d.rev_tm_core_C}°C</td><td class="mono">${d.rev_gc_core_pct}%</td><td><button class="btn btn-outline btn-xs" onclick="copyText('${esc(d.rev_lic_primer)}','LIC Rev copied')">Copy</button></td></tr>
          </tbody>
        </table></div>
        ${extQpcr ? `<div class="callout callout-indigo mt-2 xs">
          <strong>External RT-qPCR Silencing Validation Pair (${esc(extQpcr.side)}, pos ${extQpcr.start}–${extQpcr.end}, ${extQpcr.amplicon} bp — zero overlap with viral VIGS insert!):</strong>
          <div class="mono mt-1">qPCR_F (${extQpcr.fwd.tm}°C): ${esc(extQpcr.fwd.core)} &nbsp;|&nbsp; qPCR_R (${extQpcr.rev.tm}°C): ${esc(extQpcr.rev.core)}</div>
        </div>` : ''}
      </div>`;
    }).join('');
    box.innerHTML = html;
  } catch (err) {
    box.innerHTML = `<div class="callout callout-rose"><strong>si-Fi21 Error:</strong> ${esc(err.message)}</div>`;
    st.textContent = 'Failed';
  } finally {
    btn.disabled = false;
  }
}

function downloadSifiTsv() {
  if (STATE.lastSifiTsv) downloadBlob(STATE.lastSifiTsv, 'RustAtlas_siFi21_VIGS_LIC_Oligos.tsv');
}

function handleSifiRefDrop(evt) {
  evt.preventDefault();
  document.getElementById('sifi-dropzone').classList.remove('dragover');
  const f = evt.dataTransfer.files && evt.dataTransfer.files[0];
  if (f) uploadSifiRefFile(f);
}

function uploadSifiRefFile(file) {
  if (!file) return;
  if (file.size > 550 * 1024 * 1024) {
    return showToast('File exceeds 550 MB browser limit. Use Local Path Reference Registry in Tab 1 (BLAST+).');
  }
  const disp = document.getElementById('sifi-up-name').value.trim() || file.name.replace(/\.(fa|fasta|fna)(\.gz)?$/i, '');
  const sp = document.getElementById('sifi-up-species').value.trim() || 'Triticum aestivum';
  const pl = document.getElementById('sifi-up-ploidy').value;

  const wrap = document.getElementById('sifi-upload-progress-wrap');
  const lbl = document.getElementById('sifi-upload-label');
  const pct = document.getElementById('sifi-upload-pct');
  const bar = document.getElementById('sifi-upload-bar');
  wrap.classList.remove('hidden');
  lbl.textContent = `Uploading ${file.name} (${(file.size / 1048576).toFixed(1)} MB)...`;
  pct.textContent = '0%';
  bar.style.width = '0%';

  const url = `/api/sifi/upload_reference?filename=${encodeURIComponent(file.name)}&display_name=${encodeURIComponent(disp)}&species=${encodeURIComponent(sp)}&ploidy=${encodeURIComponent(pl)}`;
  const xhr = new XMLHttpRequest();
  xhr.open('POST', url, true);
  xhr.setRequestHeader('Content-Type', 'application/octet-stream');

  xhr.upload.onprogress = e => {
    if (e.lengthComputable) {
      const p = Math.round(100 * e.loaded / e.total);
      pct.textContent = `${p}%`;
      bar.style.width = `${p}%`;
    }
  };
  xhr.onload = () => {
    try {
      const resp = JSON.parse(xhr.responseText);
      if (xhr.status !== 200 || resp.error) throw new Error(resp.error || `HTTP ${xhr.status}`);
      lbl.textContent = `Uploaded! Indexing ${disp} with NCBI makeblastdb...`;
      pct.textContent = 'Indexing';
      bar.style.width = '100%';
      pollGenomeIndexJob(resp.job_id, lbl, async rec => {
        await refreshGenomeRegistry();
        const sel = document.getElementById('sifi-ot-mode');
        if (sel && rec && rec.db_id) {
          sel.value = `genome:${rec.db_id}`;
          toggleSifiCustomOt();
        }
        pct.textContent = 'Ready';
      });
    } catch (e) {
      lbl.textContent = `Upload error: ${e.message}`;
    }
  };
  xhr.onerror = () => { lbl.textContent = 'Network error during upload.'; };
  xhr.send(file);
}

function renderUploadedSifiRefList() {
  const el = document.getElementById('sifi-uploaded-list');
  if (!el) return;
  const nucls = (STATE.genomes || []).filter(g => g.dbtype === 'nucl');
  if (!nucls.length) {
    el.innerHTML = `<div class="xs muted">No custom reference FASTA databases uploaded yet.</div>`;
    return;
  }
  el.innerHTML = `<div class="xs muted mb-1"><strong>Available Indexed Reference FASTA Databases (ready for si-Fi21, Primer-BLAST &amp; BLAST+):</strong></div>` +
    nucls.map(g => `<div class="card-subtle flex-between mb-1" style="padding:0.5rem 0.75rem;">
      <div class="xs"><strong>${esc(g.display_name)}</strong> · <span class="mono">${g.seq_count} seqs</span> · ${esc(g.species || '')}</div>
      <div class="flex-row">
        <button class="btn btn-outline btn-xs" onclick="document.getElementById('sifi-ot-mode').value='genome:${esc(g.db_id)}'; showToast('Selected ${esc(g.display_name)} as si-Fi21 off-target DB');">Use in si-Fi21</button>
        <button class="btn btn-danger btn-xs" onclick="deleteRegisteredGenome('${esc(g.db_id)}')">Delete</button>
      </div>
    </div>`).join('');
}

/* ==========================================================================
   TAB 4 — TOOL 5: INTERPRO / UNIPROT & 3-TIER INTERPROSCAN 5
   ========================================================================== */
function renderDomainTrackSvg(domains, totalLen) {
  if (!domains || !domains.length) return '';
  const len = totalLen || Math.max(...domains.map(d => d.end || 0), 100);
  const W = 540, H = 56;
  const palette = ['#0d9488', '#4f46e5', '#d97706', '#e11d48', '#0284c7', '#7c3aed'];
  let svg = `<svg width="100%" height="${H}" viewBox="0 0 ${W} ${H}" style="display:block;margin:0.5rem 0;">
    <line x1="12" y1="24" x2="${W - 12}" y2="24" stroke="#cbd5e1" stroke-width="5" stroke-linecap="round" />`;
  domains.filter(d => d.end > d.start).slice(0, 12).forEach((d, i) => {
    const x = 12 + (d.start / len) * (W - 24);
    const w = Math.max(8, ((d.end - d.start) / len) * (W - 24));
    const col = palette[i % palette.length];
    svg += `<rect x="${x}" y="13" width="${w}" height="22" rx="4" fill="${col}" opacity="0.9"><title>${esc(d.accession)}: ${esc(d.name)} (${d.start}–${d.end} aa)</title></rect>`;
  });
  svg += `<text x="12" y="50" font-size="9" font-family="var(--font-mono)" fill="#64748b">1 aa</text>
          <text x="${W - 12}" y="50" font-size="9" font-family="var(--font-mono)" fill="#64748b" text-anchor="end">${len} aa</text>
  </svg>`;
  return svg;
}

async function runInterproVerify() {
  const q = document.getElementById('ipr-verify-input').value.trim();
  const box = document.getElementById('ipr-verify-result');
  if (!q) return showToast('Enter a gene symbol, UniProt accession, or InterPro ID.');
  box.innerHTML = `<div class="small muted">Querying live EMBL-EBI InterPro &amp; UniProtKB APIs for "${esc(q)}"...</div>`;
  try {
    const res = await apiGet(`/api/family/verify?q=${encodeURIComponent(q)}`);
    if (res.lookup_type === 'interpro_entry') {
      box.innerHTML = `<div class="callout callout-teal">
        <div class="flex-between"><strong>${esc(res.accession)} — ${esc(res.name)}</strong><a class="ext-pill ext-pill-ipr" href="${esc(res.interpro_url)}" target="_blank" rel="noopener">Open InterPro ↗</a></div>
        <div class="xs mt-1">${esc(res.description || res.type || '')}</div>
      </div>`;
      return;
    }
    const up = res.uniprot || {};
    const doms = res.interpro_domains || [];
    box.innerHTML = `<div class="card-subtle">
      <div class="flex-between mb-1">
        <div>
          <span class="badge badge-teal">${esc(res.verdict)}</span>
          <strong style="margin-left:0.35rem;">${esc(res.inferred_family)}</strong>
        </div>
        <div class="flex-row">
          ${up.interpro_url ? `<a class="ext-pill ext-pill-ipr" href="${esc(up.interpro_url)}" target="_blank" rel="noopener">InterPro (${esc(up.accession)}) ↗</a>` : ''}
          ${up.uniprot_url ? `<a class="ext-pill ext-pill-ncbi" href="${esc(up.uniprot_url)}" target="_blank" rel="noopener">UniProt ↗</a>` : ''}
        </div>
      </div>
      <div class="xs muted">${esc(up.protein_name || '')} · <em>${esc(up.organism || '')}</em> · ${up.length_aa || '—'} aa</div>
      ${renderDomainTrackSvg(doms, up.length_aa)}
      <div class="flex-row mt-1">
        ${doms.slice(0, 10).map(d => `<a class="ext-pill ext-pill-ipr" href="https://www.ebi.ac.uk/interpro/entry/InterPro/${encodeURIComponent(d.accession)}/" target="_blank" rel="noopener">${esc(d.accession)}: ${esc(d.name)}</a>`).join('')}
      </div>
    </div>`;
  } catch (err) {
    box.innerHTML = `<div class="callout callout-rose"><strong>Verification Error:</strong> ${esc(err.message)}</div>`;
  }
}

async function loadProteinForInterproScan(symOverride = null) {
  const sel = document.getElementById('ipr-seq-gene');
  if (symOverride !== null && sel) sel.value = symOverride;
  const sym = symOverride !== null ? symOverride : (sel ? sel.value : '');
  if (!sym) {
    document.getElementById('ipr-scan-status').textContent = 'Custom protein mode — paste or upload any protein FASTA.';
    return;
  }
  try {
    const rec = await apiGet(`/api/genes/${encodeURIComponent(sym)}/sequence`);
    document.getElementById('ipr-seq-fasta').value = rec.protein_fasta;
    document.getElementById('ipr-scan-status').textContent = `Loaded ${sym} (${rec.prot_len_aa} aa, ${rec.prot_accession})`;
  } catch (err) {
    document.getElementById('ipr-scan-status').textContent = err.message;
  }
}

function onCustomInterproInput() {
  const sel = document.getElementById('ipr-seq-gene');
  if (sel) sel.value = '';
  document.getElementById('ipr-scan-status').textContent = 'Custom protein sequence ready — click Run 3-Tier InterProScan 5.';
}

function clearCustomInterproSeq() {
  const sel = document.getElementById('ipr-seq-gene');
  if (sel) sel.value = '';
  document.getElementById('ipr-seq-fasta').value = '';
  document.getElementById('ipr-scan-result').innerHTML = '';
  document.getElementById('ipr-scan-status').textContent = 'Cleared — paste or upload any protein FASTA.';
}

function uploadCustomProteinToInterpro(evt) {
  const f = evt.target.files && evt.target.files[0];
  if (!f) return;
  const reader = new FileReader();
  reader.onload = () => {
    const sel = document.getElementById('ipr-seq-gene');
    if (sel) sel.value = '';
    document.getElementById('ipr-seq-fasta').value = String(reader.result || '').trim();
    document.getElementById('ipr-scan-status').textContent = `Loaded custom protein FASTA from ${f.name}`;
    showToast(`Loaded ${f.name} into InterProScan 5`);
  };
  reader.readAsText(f);
}

function copyProtAndOpenEbi() {
  const fa = document.getElementById('ipr-seq-fasta').value.trim();
  if (!fa) return showToast('No protein FASTA loaded.');
  copyText(fa, 'Protein FASTA copied — opening EMBL-EBI InterProScan');
  window.open('https://www.ebi.ac.uk/interpro/search/sequence/', '_blank', 'noopener');
}

function renderInterproScanResult(data, sourceBadge) {
  const box = document.getElementById('ipr-scan-result');
  const doms = data.interpro_domains || [];
  box.innerHTML = `<div class="card-subtle">
    <div class="flex-between mb-1">
      <div><span class="badge badge-teal">${esc(sourceBadge)}</span> <strong style="margin-left:0.35rem;">${esc(data.inferred_family || 'Scanned')}</strong> (${data.length_aa} aa)</div>
      ${data.ebi_result_url ? `<a class="ext-pill ext-pill-ipr" href="${esc(data.ebi_result_url)}" target="_blank" rel="noopener">EMBL-EBI Result ↗</a>` : ''}
    </div>
    ${renderDomainTrackSvg(doms, data.length_aa)}
    <div class="flex-row mt-1">
      ${doms.slice(0, 12).map(d => `<a class="ext-pill ext-pill-ipr" href="https://www.ebi.ac.uk/interpro/entry/InterPro/${encodeURIComponent(d.accession)}/" target="_blank" rel="noopener">${esc(d.accession)}: ${esc(d.name)} (${d.start}–${d.end})</a>`).join('') || '<span class="xs muted">No InterPro domains mapped.</span>'}
    </div>
  </div>`;
}

async function submitInterproScan5() {
  const fasta = document.getElementById('ipr-seq-fasta').value.trim();
  if (!fasta) return showToast('Load or paste a protein FASTA first.');
  clearTimeout(STATE.iprPollTimer);
  const btn = document.getElementById('btn-run-iprscan');
  const st = document.getElementById('ipr-scan-status');
  btn.disabled = true;
  st.textContent = 'Checking Tier 1 Cache → Tier 2 UniParc MD5 → Tier 3 Live EBI InterProScan 5...';

  try {
    const res = await apiPost('/api/family/interproscan/submit', {
      gene_symbol: document.getElementById('ipr-seq-gene').value,
      sequence: fasta,
      scan_mode: document.getElementById('ipr-scan-mode').value,
    });
    if (res.status === 'FINISHED' && res.result) {
      const badge = res.from_cache ? 'Tier 1 Cache (<5ms)' : (res.tier === 'uniparc_precomputed' ? 'Tier 2 UniParc MD5 (Instant)' : 'Live EMBL-EBI InterProScan 5');
      st.textContent = `Finished via ${badge}`;
      renderInterproScanResult(res.result, badge);
      btn.disabled = false;
      return;
    }
    const jid = res.job_id;
    st.textContent = `Submitted live EBI job ${jid} — polling every 4s...`;
    const poll = async () => {
      try {
        const ps = await apiGet(`/api/family/interproscan/status/${encodeURIComponent(jid)}`);
        if (ps.status === 'FINISHED' && ps.result) {
          st.textContent = `Finished live EMBL-EBI InterProScan 5 (${jid})`;
          renderInterproScanResult(ps.result, 'Tier 3 Live InterProScan 5');
          btn.disabled = false;
          return;
        }
        if (ps.status === 'FAILURE' || ps.status === 'ERROR') {
          st.textContent = `EBI job ${jid} failed (${ps.status})`;
          btn.disabled = false;
          return;
        }
        st.textContent = `Live EBI job ${jid}: ${ps.status}...`;
        STATE.iprPollTimer = setTimeout(poll, 4000);
      } catch (e) {
        st.textContent = `Poll error: ${e.message}`;
        btn.disabled = false;
      }
    };
    STATE.iprPollTimer = setTimeout(poll, 4000);
  } catch (err) {
    st.textContent = `Error: ${err.message}`;
    btn.disabled = false;
  }
}

function renderInterproDirectory() {
  const grid = document.getElementById('ipr-dir-grid');
  if (!grid) return;
  const q = (document.getElementById('ipr-dir-filter').value || '').trim().toLowerCase();
  const items = STATE.genes.filter(g => !q || `${g.gene_symbol} ${g.interpro_id} ${g.structural_class} ${g.disease}`.toLowerCase().includes(q));
  grid.innerHTML = items.map(g => {
    const isProt = String(g.interpro_id_type || '').includes('UniProt');
    return `<div class="ipr-dir-item">
      <div class="flex-between">
        <strong class="italic small">${esc(g.gene_symbol)}</strong>
        <span class="badge ${isProt ? 'badge-teal' : 'badge-indigo'} xs">${isProt ? 'UniProtKB' : 'Family'}</span>
      </div>
      <div class="xs muted">${esc(g.structural_class)} · ${esc(g.chromosome_arm)}</div>
      <div class="flex-row mt-1">
        <a class="ext-pill ext-pill-ipr" href="${esc(g.interpro_url)}" target="_blank" rel="noopener">${esc(g.interpro_id)} ↗</a>
        ${g.ncbi_verified ? `<button class="btn btn-outline btn-xs" onclick="loadProteinForInterproScan('${esc(g.gene_symbol)}'); showToast('Loaded ${esc(g.gene_symbol)} protein into InterProScan 5');">Scan Seq</button>` : ''}
      </div>
    </div>`;
  }).join('');
}

/* ==========================================================================
   TAB 4 — TOOL 6: LIVE EMS VARIANT IMPACT CHECKER & CURATED EMS TABLE
   ========================================================================== */
function loadSampleEmsCheck() {
  // Synthetic in-frame NLR NB-ARC Walker-A P-loop snippet (GMGGVGKT) with classic EMS G->A causing G->E + downstream Q->*
  const wt  = 'ATGGAGATTGTTGGAATGGGTGGTGTTGGCAAGACCACTCTTGCCCAAGCAGTCTACAACGACAAACGTATCCAGAAATACTTC';
  const mut = 'ATGGAGATTGTTGGAATGGGTGAGGTTGGCAAGACCACTCTTGCCCAAGCAGTCTACAACGACAAACGTATCTAGAAATACTTC';
  document.getElementById('ems-wt-seq').value = wt;
  document.getElementById('ems-mut-seq').value = mut;
  runEmsVariantChecker();
}

function translateDna(dna) {
  let aa = '';
  for (let i = 0; i + 2 < dna.length; i += 3) {
    aa += CODON_TABLE[dna.slice(i, i + 3)] || 'X';
  }
  return aa;
}

function runEmsVariantChecker() {
  const wt = document.getElementById('ems-wt-seq').value.replace(/[^ACGTacgt]/g, '').toUpperCase();
  const mut = document.getElementById('ems-mut-seq').value.replace(/[^ACGTacgt]/g, '').toUpperCase();
  const out = document.getElementById('ems-checker-output');
  if (wt.length < 9 || mut.length < 9) return showToast('Enter both WT and Mutant DNA sequences (≥9 bp).');
  if (wt.length !== mut.length) {
    out.innerHTML = `<div class="callout callout-amber">Length mismatch (WT ${wt.length} bp vs Mutant ${mut.length} bp) — indicates an InDel/frameshift rather than a canonical EMS point substitution.</div>`;
    return;
  }

  const wtAA = translateDna(wt);
  const mutAA = translateDna(mut);
  const diffs = [];
  for (let i = 0; i < wt.length; i++) {
    if (wt[i] !== mut[i]) {
      const codonIdx = Math.floor(i / 3);
      const wtC = wt.slice(codonIdx * 3, codonIdx * 3 + 3);
      const mutC = mut.slice(codonIdx * 3, codonIdx * 3 + 3);
      const wA = CODON_TABLE[wtC] || 'X';
      const mA = CODON_TABLE[mutC] || 'X';
      const isCanonical = (wt[i] === 'G' && mut[i] === 'A') || (wt[i] === 'C' && mut[i] === 'T');
      const consequence = mA === '*' && wA !== '*' ? 'Nonsense (Premature Stop / PTC)' : (wA === mA ? 'Synonymous (Silent)' : 'Missense');
      diffs.push({ pos: i + 1, ref: wt[i], alt: mut[i], isCanonical, aaPos: codonIdx + 1, wtC, mutC, wA, mA, consequence });
    }
  }

  // Check disruption of canonical NLR/WTK catalytic motifs
  const motifs = [
    { name: 'Walker-A P-loop (NLR ATP binding)', regex: /G[A-Z]GG[A-Z]GK[TS]/ },
    { name: 'NLR MHD Activation Motif', regex: /MHD/ },
    { name: 'Kinase HRD Catalytic Loop', regex: /HRD[LI]K/ },
    { name: 'Kinase DFG Mg²⁺-Binding Motif', regex: /DFG/ },
  ];
  const motifAlerts = motifs.map(m => {
    const inWt = m.regex.test(wtAA);
    const inMut = m.regex.test(mutAA);
    if (inWt && !inMut) return `DISRUPTED: ${m.name} intact in WT but abolished in Mutant!`;
    if (inWt && inMut) return `Intact: ${m.name}`;
    return null;
  }).filter(Boolean);

  if (!diffs.length) {
    out.innerHTML = `<div class="callout callout-teal">No nucleotide differences detected between WT and Mutant sequences (${wt.length} bp, ${wtAA.length} aa).</div>`;
    return;
  }

  out.innerHTML = `
    <div class="callout ${diffs.some(d => d.consequence.includes('Nonsense')) || motifAlerts.some(a => a.startsWith('DISRUPTED')) ? 'callout-rose' : 'callout-teal'} mb-2 xs">
      <strong>Detected ${diffs.length} nucleotide variant(s)</strong> · Canonical EMS (G→A / C→T): <strong>${diffs.filter(d => d.isCanonical).length}/${diffs.length}</strong>
      ${motifAlerts.length ? `<div class="mt-1"><strong>Conserved Immunity Motif Check:</strong> ${motifAlerts.map(a => `<span class="badge ${a.startsWith('DISRUPTED') ? 'badge-rose' : 'badge-teal'}">${esc(a)}</span>`).join(' ')}</div>` : ''}
    </div>
    <div class="table-wrap"><table class="data-table">
      <thead><tr><th>DNA Pos</th><th>Nucleotide</th><th>EMS Canonical?</th><th>Codon</th><th>AA Change</th><th>Functional Consequence</th></tr></thead>
      <tbody>
        ${diffs.map(d => `<tr>
          <td class="mono">${d.pos} bp</td>
          <td class="mono"><strong>${d.ref} → ${d.alt}</strong></td>
          <td>${d.isCanonical ? '<span class="badge badge-teal">Yes (EMS G→A/C→T)</span>' : '<span class="badge badge-amber">Non-canonical</span>'}</td>
          <td class="mono">${d.wtC} → ${d.mutC}</td>
          <td class="mono"><strong>p.${d.wA}${d.aaPos}${d.mA}</strong></td>
          <td><span class="badge ${d.consequence.includes('Nonsense') ? 'badge-rose' : (d.consequence.includes('Missense') ? 'badge-amber' : 'badge-navy')}">${esc(d.consequence)}</span></td>
        </tr>`).join('')}
      </tbody>
    </table></div>`;
}

function renderEmsTable() {
  const q = (document.getElementById('ems-table-search').value || '').trim().toLowerCase();
  const rows = STATE.ems.filter(e => !q || `${e.gene_symbol} ${e.mutant_id} ${e.aa_change} ${e.domain} ${e.discovery_pipeline}`.toLowerCase().includes(q));
  document.getElementById('ems-tbody').innerHTML = rows.map(e => `<tr>
    <td><strong class="italic" style="cursor:pointer;color:var(--teal-700);" onclick="openGeneModal('${esc(e.gene_symbol)}')">${esc(e.gene_symbol)}</strong></td>
    <td class="mono xs">${esc(e.mutant_id)}</td>
    <td class="mono xs">${esc(e.dna_change)}</td>
    <td class="mono"><strong>${esc(e.aa_change)}</strong></td>
    <td><span class="badge badge-indigo">${esc(e.domain)}</span></td>
    <td class="xs">${esc(e.mutation_type)}</td>
    <td class="xs">${esc(e.phenotype)}</td>
    <td class="xs muted">${esc(e.discovery_pipeline)}</td>
  </tr>`).join('');
}

/* ==========================================================================
   TAB 4 — TOOL 7: LIVE PHYTOPATHKIT RECEPTOR & EFFECTOR SCANNER
   ========================================================================== */
function loadWorkbenchSample(kind) {
  if (kind === 'wtk') {
    document.getElementById('wb-mode').value = 'receptor';
    document.getElementById('wb-fasta').value = `>Candidate_WTK_Kinase\nMKTSSV${'A'.repeat(30)}GSGGFG${'A'.repeat(20)}VAVK${'A'.repeat(60)}HRDLKPAN${'A'.repeat(25)}DFG${'A'.repeat(20)}APE${'A'.repeat(180)}GEGGFG${'A'.repeat(20)}VAIK${'A'.repeat(60)}HRDIKPSN${'A'.repeat(25)}DFG${'A'.repeat(20)}APE`;
  } else {
    document.getElementById('wb-mode').value = 'effector';
    document.getElementById('wb-fasta').value = `>Candidate_Rust_Effector\nMRLLVLLVLAALVAAASAQPKLTSRSLRAASTGDEERKLQNVTGKSVLDPQATKLGSVQAAKTLPDL${'AGKT'.repeat(18)}`;
  }
  showToast(`Loaded ${kind} sample FASTA`);
}

async function runLiveScanner() {
  const fasta = document.getElementById('wb-fasta').value.trim();
  const box = document.getElementById('wb-results');
  if (!fasta) return showToast('Paste a protein FASTA sequence first.');
  box.innerHTML = `<div class="small muted">Running live PhytoPathKit scan...</div>`;
  try {
    const res = await apiPost('/api/tools/scan', {
      mode: document.getElementById('wb-mode').value,
      kingdom: document.getElementById('wb-kingdom').value,
      fasta,
    });
    const rows = res.results || [];
    if (!rows.length) {
      box.innerHTML = `<div class="callout callout-amber">No results returned.</div>`;
      return;
    }
    const cols = Object.keys(rows[0]);
    box.innerHTML = `<div class="table-wrap"><table class="data-table">
      <thead><tr>${cols.map(c => `<th>${esc(c)}</th>`).join('')}</tr></thead>
      <tbody>${rows.map(r => `<tr>${cols.map(c => `<td class="mono xs">${esc(r[c])}</td>`).join('')}</tr>`).join('')}</tbody>
    </table></div>`;
  } catch (err) {
    box.innerHTML = `<div class="callout callout-rose"><strong>Scanner Error:</strong> ${esc(err.message)}</div>`;
  }
}

/* ==========================================================================
   TAB 5: MARKER REGISTRY, PYRAMIDING & DURABILITY SIMULATOR, HOST R-AVR
   ========================================================================== */
function getMergedMarkers() {
  const list = [];
  STATE.genes.forEach(g => {
    list.push({
      gene: g.gene_symbol,
      status: 'Cloned',
      disease: g.disease,
      arm: g.chromosome_arm,
      marker: g.diagnostic_marker || '—',
      drag: g.linkage_drag_risk || 'Low',
    });
  });
  STATE.uncloned.forEach(u => {
    list.push({
      gene: u.gene_symbol,
      status: 'Uncloned',
      disease: u.disease,
      arm: u.chromosome_arm,
      marker: u.diagnostic_markers || '—',
      drag: u.linkage_drag_risk || 'Moderate',
    });
  });
  return list;
}

function renderMarkerRegistry() {
  const q = (document.getElementById('marker-search').value || '').trim().toLowerCase();
  const st = document.getElementById('marker-status-filter').value;
  const rows = getMergedMarkers().filter(m => {
    if (st !== 'all' && m.status !== st) return false;
    if (q && !`${m.gene} ${m.disease} ${m.arm} ${m.marker}`.toLowerCase().includes(q)) return false;
    return true;
  });

  document.getElementById('markers-tbody').innerHTML = rows.map(m => `<tr>
    <td><strong class="italic">${esc(m.gene)}</strong></td>
    <td><span class="badge ${m.status === 'Cloned' ? 'badge-teal' : 'badge-amber'}">${m.status}</span></td>
    <td>${diseaseBadge(m.disease)}</td>
    <td><span class="badge badge-navy mono">${esc(m.arm)}</span></td>
    <td class="mono xs">${esc(m.marker)}</td>
    <td class="xs">${esc(m.drag)}</td>
    <td>${m.status === 'Cloned'
      ? `<button class="btn btn-outline btn-xs" onclick="openGeneModal('${esc(m.gene)}')">Gene Card</button>`
      : `<button class="btn btn-outline btn-xs" onclick="quickJumpUncloned('${esc(m.gene)}')">View Locus</button>`}</td>
  </tr>`).join('');
}

function exportMarkersTsv() {
  const rows = getMergedMarkers();
  const tsv = ['Gene_Locus\tStatus\tDisease\tChromosome_Arm\tDiagnostic_Markers\tLinkage_Drag_Risk',
    ...rows.map(r => `${r.gene}\t${r.status}\t${r.disease}\t${r.arm}\t${r.marker}\t${r.drag}`)].join('\n') + '\n';
  downloadBlob(tsv, 'RustAtlas_Validated_Markers.tsv');
}

function renderStackChips() {
  const wrap = document.getElementById('stack-gene-chips');
  if (!wrap) return;
  wrap.innerHTML = STATE.genes.map(g => {
    const sel = STATE.selectedStack.has(g.gene_symbol);
    return `<button class="gene-chip ${sel ? 'selected' : ''}" onclick="toggleStackGene('${esc(g.gene_symbol)}')">${esc(g.gene_symbol)} <span style="opacity:0.75;font-weight:500;">(${esc(g.chromosome_arm)})</span></button>`;
  }).join('');
  document.getElementById('stack-selected-count').textContent = STATE.selectedStack.size;
  const hBadge = document.getElementById('header-stack-count');
  if (hBadge) hBadge.textContent = STATE.selectedStack.size;
}

function toggleStackGene(sym) {
  if (STATE.selectedStack.has(sym)) STATE.selectedStack.delete(sym);
  else STATE.selectedStack.add(sym);
  renderStackChips();
}

function selectPresetStack(arr) {
  STATE.selectedStack = new Set(arr.filter(s => STATE.genes.some(g => g.gene_symbol === s)));
  renderStackChips();
  runPyramidAndDurability();
}

function clearStackSelection() {
  STATE.selectedStack.clear();
  renderStackChips();
  document.getElementById('pyramid-conflicts-box').innerHTML = '';
  document.getElementById('pyramid-sim-results').innerHTML = '';
}

function exportStackMasTsv() {
  const chosen = STATE.genes.filter(g => STATE.selectedStack.has(g.gene_symbol));
  if (!chosen.length) return showToast('Select at least one gene first.');
  const tsv = ['Gene\tDisease\tChr_Arm\tClass\tDiagnostic_Marker\tLinkage_Drag',
    ...chosen.map(g => `${g.gene_symbol}\t${g.disease}\t${g.chromosome_arm}\t${g.structural_class}\t${g.diagnostic_marker}\t${g.linkage_drag_risk}`)].join('\n') + '\n';
  downloadBlob(tsv, 'RustAtlas_Pyramid_MAS_Panel.tsv');
}

function renderDurabilitySvg(stackTraj, baseTraj) {
  const W = 680, H = 220, padL = 46, padR = 20, padT = 18, padB = 32;
  const n = stackTraj.length;
  const x = i => padL + (i / Math.max(1, n - 1)) * (W - padL - padR);
  const y = sev => padT + (1 - Math.max(0, Math.min(100, sev)) / 100) * (H - padT - padB);
  const pts = arr => arr.map((d, i) => `${x(i).toFixed(1)},${y(d.mean_severity).toFixed(1)}`).join(' ');

  return `<svg width="100%" height="${H}" viewBox="0 0 ${W} ${H}" style="display:block;background:#f8fafc;border:1px solid var(--border-color);border-radius:10px;">
    ${[0, 25, 50, 75, 100].map(v => `<line x1="${padL}" y1="${y(v)}" x2="${W - padR}" y2="${y(v)}" stroke="#e2e8f0" />
      <text x="${padL - 6}" y="${y(v) + 3}" font-size="9.5" font-family="var(--font-mono)" fill="#64748b" text-anchor="end">${v}%</text>`).join('')}
    <polyline fill="none" stroke="#e11d48" stroke-width="2.4" stroke-dasharray="5,3" points="${pts(baseTraj)}" />
    <polyline fill="none" stroke="#0d9488" stroke-width="3" points="${pts(stackTraj)}" />
    <text x="${W / 2}" y="${H - 7}" font-size="10" fill="#475569" text-anchor="middle">Growing Seasons (1 → ${n}) · Teal Solid = Selected Stack | Rose Dashed = Single-R Baseline</text>
  </svg>`;
}

async function runPyramidAndDurability() {
  const genes = [...STATE.selectedStack];
  if (!genes.length) return showToast('Select at least 1 gene chip to evaluate.');

  // 1. Genetic Allelism & Repulsion-Linkage Conflict Check
  const chosenObjs = STATE.genes.filter(g => STATE.selectedStack.has(g.gene_symbol));
  const alerts = [];
  const hasLr13 = genes.some(g => g.startsWith('Lr13'));
  const hasYr27 = genes.some(g => g === 'Yr27');
  if (hasLr13 && hasYr27) {
    alerts.push({ level: 'rose', text: 'CRITICAL ALLELIC CONFLICT (2BS): Lr13/Ne2 and Yr27 are alleles of the exact same NB-LRR locus on 2BS (Athiyannan et al., Nature Genetics 2022) — they CANNOT be combined in homozygosity in a pure line!' });
  }
  const hasLr9 = genes.some(g => g.startsWith('Lr9'));
  const hasLr58 = genes.some(g => g === 'Lr58');
  if (hasLr9 && hasLr58) {
    alerts.push({ level: 'rose', text: 'REDUNDANT SEQUENCE ALERT: Lr9 and Lr58 encode the exact same WTK6-vWA protein sequence — stacking both offers no added resistance spectrum.' });
  }
  const armGroups = {};
  chosenObjs.forEach(g => {
    const a = g.chromosome_arm;
    if (!armGroups[a]) armGroups[a] = [];
    armGroups[a].push(g.gene_symbol);
  });
  Object.entries(armGroups).forEach(([arm, list]) => {
    if (list.length > 1) {
      alerts.push({ level: 'amber', text: `Repulsion Linkage Warning on ${arm}: ${list.join(' + ')} reside on the same chromosome arm — coupling-phase recombination screening will require larger F2/BC populations.` });
    }
  });
  if (genes.includes('Yr15/WTK1') && !chosenObjs.some(g => String(g.resistance_type).includes('APR'))) {
    alerts.push({ level: 'amber', text: 'Yr15 Stewardship Advisory: Deploying Yr15/WTK1 without a broad-spectrum APR backbone (Lr34 or Lr67) increases regional selection pressure on Pst.' });
  }
  if (!alerts.length) {
    alerts.push({ level: 'teal', text: 'Zero allelic or same-arm linkage conflicts detected! All selected loci assort independently across distinct chromosome arms.' });
  }
  document.getElementById('pyramid-conflicts-box').innerHTML = alerts.map(a =>
    `<div class="callout callout-${a.level} mb-1 small">${esc(a.text)}</div>`
  ).join('');

  // 2. Live PhytoPathKit 20-Season Simulation
  const simBox = document.getElementById('pyramid-sim-results');
  simBox.innerHTML = `<div class="small muted">Running 30-replicate stochastic co-evolution simulation...</div>`;
  try {
    const res = await apiPost('/api/tools/simulate_stack', {
      genes,
      seasons: parseInt(document.getElementById('sim-seasons').value, 10) || 20,
      ploidy: document.getElementById('sim-ploidy').value,
    });
    const endStack = res.stack_trajectory[res.stack_trajectory.length - 1].mean_severity;
    const endBase = res.single_r_baseline[res.single_r_baseline.length - 1].mean_severity;

    simBox.innerHTML = `
      <div class="grid-4 mb-2">
        <div class="metric-card"><div class="metric-value" style="color:var(--teal-700);">${esc(res.durability_grade)}</div><div class="metric-label">Durability Grade</div><div class="metric-note">Score: ${res.durability_score} / 100</div></div>
        <div class="metric-card"><div class="metric-value">${endStack}%</div><div class="metric-label">Final Stack Severity</div><div class="metric-note">vs ${endBase}% single-R baseline</div></div>
        <div class="metric-card"><div class="metric-value">${res.distinct_major_classes.length}</div><div class="metric-label">Major R Classes</div><div class="metric-note">${res.has_apr_backbone ? 'APR Backbone Active' : 'No APR Backbone'}</div></div>
        <div class="metric-card"><div class="metric-value">${res.diseases_covered.length}/3</div><div class="metric-label">Rust Diseases Covered</div><div class="metric-note">${esc(res.diseases_covered.join(', '))}</div></div>
      </div>
      ${renderDurabilitySvg(res.stack_trajectory, res.single_r_baseline)}
      <div class="card-subtle mt-2 small">
        <strong>Breeding Recommendations:</strong>
        <ul style="margin:0.35rem 0 0; padding-left:1.1rem;">${res.recommendations.map(r => `<li>${esc(r)}</li>`).join('')}</ul>
      </div>`;
  } catch (err) {
    simBox.innerHTML = `<div class="callout callout-rose"><strong>Simulation Error:</strong> ${esc(err.message)}</div>`;
  }
}

function renderAvrTable() {
  const tbody = document.getElementById('avr-tbody');
  if (!tbody) return;
  tbody.innerHTML = STATE.avr.map(a => {
    const pdbMatch = String(a.pdb_id || '').match(/\b[0-9][A-Za-z0-9]{3}\b/g);
    const pdbHtml = pdbMatch
      ? pdbMatch.map(id => `<a class="ext-pill ext-pill-ipr" href="https://www.rcsb.org/structure/${id}" target="_blank" rel="noopener">PDB: ${id} ↗</a>`).join(' ')
      : `<span class="badge badge-navy">${esc(a.pdb_id || 'AF3')}</span>`;
    return `<tr>
      <td><strong class="italic" style="cursor:pointer;color:var(--teal-700);" onclick="openGeneModal('${esc(a.r_gene)}')">${esc(a.r_gene)}</strong></td>
      <td class="small italic">${esc(a.pathogen)}</td>
      <td><strong>${esc(a.avr_gene)}</strong><div class="xs mono muted">${esc(a.avr_accession || '')}</div></td>
      <td class="small">${esc(a.interaction_mode)}</td>
      <td>${pdbHtml}</td>
      <td class="xs">${esc(a.escape_mechanism)}</td>
      <td class="xs muted">${esc(a.structural_note)}</td>
    </tr>`;
  }).join('');
}

/* ==========================================================================
   TAB 6: LITERATURE BIBTEX, LIVE REST API EXPLORER & COMMUNITY SUBMISSIONS
   ========================================================================== */
function _formatBibEntry(p) {
  return `@article{${p.key},\n  author  = {${p.authors}},\n  title   = {{${p.title}}},\n  journal = {${p.journal}},\n  year    = {${p.year}},\n  volume  = {${p.volume || ''}}${p.doi ? `,\n  doi     = {${p.doi}}` : ''}\n}`;
}

function getFilteredLiterature() {
  const q = (document.getElementById('lit-search')?.value || '').trim().toLowerCase();
  const cat = document.getElementById('lit-cat-filter')?.value || 'all';
  return (STATE.literature || []).filter(p => {
    if (cat !== 'all' && p.category !== cat) return false;
    if (q && !`${p.genes} ${p.category} ${p.title} ${p.authors} ${p.journal} ${p.year} ${p.doi}`.toLowerCase().includes(q)) return false;
    return true;
  });
}

function exportFilteredBibtex() {
  const items = getFilteredLiterature();
  if (!items.length) return showToast('No papers match the current filter.');
  const bib = items.map(_formatBibEntry).join('\n\n') + '\n';
  downloadBlob(bib, 'RustAtlas_Literature_Library.bib', 'application/x-bibtex');
  showToast(`Exported ${items.length} BibTeX entries`);
}

function renderLiteratureCards() {
  const grid = document.getElementById('lit-cards-grid');
  if (!grid) return;
  const items = getFilteredLiterature();
  const lbl = document.getElementById('lit-count-label');
  if (lbl) lbl.textContent = `Showing ${items.length} of ${(STATE.literature || []).length} CrossRef-verified wheat rust publications (2003–2026) — sorted newest first.`;

  const catBadgeClass = c => (c === 'Cloning' ? 'badge-teal' : c === 'Effectors & Avr' ? 'badge-rose' : c === 'Mapping & Breeding' ? 'badge-amber' : c === 'Methods' ? 'badge-indigo' : 'badge-navy');

  if (!items.length) {
    grid.innerHTML = `<div class="muted small" style="grid-column:1/-1;text-align:center;padding:1.5rem;">No references match the current search/category filter.</div>`;
    return;
  }

  grid.innerHTML = items.map(p => {
    const bib = _formatBibEntry(p);
    const storeKey = `bib_${p.key}`;
    STATE.copyStore[storeKey] = bib;
    return `<div class="card-subtle" style="background:#ffffff;">
      <div class="flex-between mb-1">
        <div class="flex-row" style="gap:0.35rem;">
          <span class="badge ${catBadgeClass(p.category)}">${esc(p.category || 'Cloning')}</span>
          <span class="badge badge-navy">${esc(p.genes)}</span>
        </div>
        <span class="mono xs muted">${esc(p.journal)} (${p.year})</span>
      </div>
      <div style="font-weight:700; font-size:0.9rem; color:var(--primary-dark);">${esc(p.title)}</div>
      <div class="xs muted mt-1">${esc(p.authors)}${p.volume ? ` · ${esc(p.volume)}` : ''}</div>
      <div class="flex-row mt-2">
        ${p.doi ? `<a class="ext-pill ext-pill-ncbi" href="https://doi.org/${encodeURIComponent(p.doi)}" target="_blank" rel="noopener">DOI: ${esc(p.doi)} ↗</a>` : '<span class="badge badge-navy xs">Print / Journal Archive</span>'}
        <button class="btn btn-outline btn-xs" onclick="copyFromStore('${storeKey}', 'BibTeX copied for ${esc(p.genes)}')">Copy BibTeX</button>
      </div>
    </div>`;
  }).join('');
}

function updateApiSnippets() {
  const ep = document.getElementById('api-endpoint-select').value;
  const origin = window.location.origin;
  document.getElementById('api-curl-box').textContent = `curl -s "${origin}${ep}" | jq .`;
  document.getElementById('api-py-box').textContent = `import requests\ndata = requests.get("${origin}${ep}", timeout=15).json()\nprint(type(data), len(data))`;
}

async function runLiveApiPreview() {
  const ep = document.getElementById('api-endpoint-select').value;
  const pre = document.getElementById('api-response-preview');
  pre.textContent = `Fetching ${ep}...`;
  try {
    const data = await apiGet(ep);
    const txt = JSON.stringify(data, null, 2);
    pre.textContent = txt.length > 5000 ? txt.slice(0, 5000) + '\n... [truncated for display]' : txt;
  } catch (err) {
    pre.textContent = `Error: ${err.message}`;
  }
}

async function submitCommunityLocus(evt) {
  evt.preventDefault();
  const st = document.getElementById('sub-form-status');
  st.textContent = 'Submitting to RustAtlas SQLite curation queue...';
  try {
    const res = await apiPost('/api/submissions', {
      symbol: document.getElementById('sub-symbol').value.trim(),
      status: document.getElementById('sub-status').value,
      chr_arm: document.getElementById('sub-arm').value.trim(),
      donor: document.getElementById('sub-donor').value.trim(),
      accession: document.getElementById('sub-acc').value.trim(),
      doi: document.getElementById('sub-doi').value.trim(),
      notes: document.getElementById('sub-notes').value.trim(),
    });
    st.textContent = res.message;
    showToast(res.message);
    evt.target.reset();
  } catch (err) {
    st.textContent = `Submission failed: ${err.message}`;
  }
}

/* ==========================================================================
   GENE DETAIL MODAL (LIVE VERIFIED FASTA, DOMAIN SVG, CNV, EMS, KASP)
   ========================================================================== */
function closeGeneModal() {
  document.getElementById('gene-modal').classList.add('hidden');
}

async function openGeneModal(symbol) {
  const modal = document.getElementById('gene-modal');
  const title = document.getElementById('modal-gene-title');
  const sub = document.getElementById('modal-gene-sub');
  const body = document.getElementById('modal-gene-body');

  title.textContent = symbol;
  sub.textContent = 'Loading verified gene record, NCBI sequences & 56-subgenome CNV...';
  body.innerHTML = `<div class="small muted">Fetching live SQLite &amp; FASTA details...</div>`;
  modal.classList.remove('hidden');

  try {
    const [detail, seqRec] = await Promise.all([
      apiGet(`/api/genes/${encodeURIComponent(symbol)}`),
      apiGet(`/api/genes/${encodeURIComponent(symbol)}/sequence`).catch(() => null),
    ]);
    const g = detail.gene;
    const ems = detail.ems_mutants || [];
    const avrs = detail.avr_interactions || [];
    const cnv = detail.subgenome_cnv || [];

    title.innerHTML = `<span class="italic">${esc(g.gene_symbol)}</span> ${diseaseBadge(g.disease)}`;
    sub.textContent = `${g.structural_class} · Chromosome ${g.chromosome_arm} · Origin: ${g.origin_taxon} · Cloned ${g.year_cloned || '—'} (${g.cloning_method || ''})`;

    const pdbIds = String(g.pdb_id || '').match(/\b[0-9][A-Za-z0-9]{3}\b/g);
    const links = [];
    if (g.ncbi_verified && g.ncbi_accession) {
      links.push(`<a class="ext-pill ext-pill-ncbi" href="https://www.ncbi.nlm.nih.gov/nuccore/${encodeURIComponent(g.ncbi_accession)}" target="_blank" rel="noopener">NCBI DNA: ${esc(g.ncbi_accession)} ↗</a>`);
    }
    if (g.ncbi_verified && g.ncbi_protein_accession) {
      links.push(`<a class="ext-pill ext-pill-ncbi" href="https://www.ncbi.nlm.nih.gov/protein/${encodeURIComponent(g.ncbi_protein_accession)}" target="_blank" rel="noopener">NCBI Protein: ${esc(g.ncbi_protein_accession)} ↗</a>`);
    }
    if (g.interpro_url && g.interpro_id) {
      links.push(`<a class="ext-pill ext-pill-ipr" href="${esc(g.interpro_url)}" target="_blank" rel="noopener">InterPro (${esc(g.interpro_id)}) ↗</a>`);
    }
    if (g.uniprot_url && g.uniprot_accession) {
      links.push(`<a class="ext-pill ext-pill-ipr" href="${esc(g.uniprot_url)}" target="_blank" rel="noopener">UniProt (${esc(g.uniprot_accession)}) ↗</a>`);
    }
    if (pdbIds) {
      pdbIds.forEach(p => links.push(`<a class="ext-pill ext-pill-ipr" href="https://www.rcsb.org/structure/${p}" target="_blank" rel="noopener">RCSB PDB: ${p} ↗</a>`));
    }

    // Domain pills schematic
    const domParts = String(g.domain_architecture || '').split(/[-–+]/).map(s => s.trim()).filter(Boolean);
    const domColors = ['#0f172a', '#0d9488', '#4f46e5', '#d97706', '#e11d48'];
    const domBar = domParts.map((d, i) => `<span style="background:${domColors[i % domColors.length]};color:#fff;padding:0.25rem 0.65rem;border-radius:6px;font-family:var(--font-mono);font-size:0.74rem;font-weight:700;">${esc(d)}</span>`).join('<span style="color:#94a3b8;font-weight:800;">—</span>');

    const presentSubs = cnv.filter(c => c.copy_number > 0).length;
    if (seqRec) STATE.copyStore['modal_prot'] = seqRec.protein_fasta;

    body.innerHTML = `
      <div class="flex-row mb-2">${links.join('')}</div>

      <div class="card-subtle mb-2">
        <div class="xs muted mb-1" style="font-weight:800;">DOMAIN ARCHITECTURE</div>
        <div class="flex-row" style="gap:0.35rem;">${domBar}</div>
        <p class="small mt-1" style="margin-bottom:0;">${esc(g.functional_description || '')}</p>
      </div>

      <div class="grid-4 mb-2">
        <div class="card-subtle"><div class="xs muted">Resistance Type</div><strong>${esc(g.resistance_type)}</strong></div>
        <div class="card-subtle"><div class="xs muted">Field Efficacy</div><strong>${esc(g.field_efficacy_pct)}%</strong></div>
        <div class="card-subtle"><div class="xs muted">Thermostability</div><strong>${esc(g.thermostability)}</strong></div>
        <div class="card-subtle"><div class="xs muted">Pangenome Presence</div><strong>${presentSubs}/${cnv.length} (${esc(g.pangenome_tier)})</strong></div>
      </div>

      <div class="card-subtle mb-2 xs">
        <div><strong>Diagnostic Marker(s):</strong> <span class="mono">${esc(g.diagnostic_marker)}</span></div>
        <div class="mt-1"><strong>Cognate Pathogen Avr:</strong> ${esc(g.cognate_avr)} · <strong>Oligomer State:</strong> ${esc(g.oligomer_state)} · <strong>Linkage Drag:</strong> ${esc(g.linkage_drag_risk)}</div>
        <div class="mt-1"><strong>Key Reference:</strong> ${esc(g.key_reference)}</div>
      </div>

      ${seqRec ? `
      <div class="flex-row mb-2">
        <button class="btn btn-primary btn-sm" onclick="closeGeneModal(); navigateTo('tools','primerblast'); document.getElementById('pb-gene-select').value='${esc(g.gene_symbol)}';">Send to Primer-BLAST</button>
        <button class="btn btn-dark btn-sm" onclick="closeGeneModal(); navigateTo('tools','vigs'); document.getElementById('sifi-gene-select').value='${esc(g.gene_symbol)}';">Design VIGS (si-Fi21)</button>
        <button class="btn btn-outline btn-sm" onclick="closeGeneModal(); navigateTo('tools','interpro'); loadProteinForInterproScan('${esc(g.gene_symbol)}');">Run InterProScan 5</button>
        <button class="btn btn-outline btn-sm" onclick="runKaspDesign('${esc(g.gene_symbol)}', 'modal-kasp-box')">Design KASP Triad</button>
        <button class="btn btn-outline btn-sm" onclick="copyFromStore('modal_prot', 'Verified protein FASTA copied!')">Copy Protein FASTA (${seqRec.prot_len_aa} aa)</button>
      </div>
      <div id="modal-kasp-box" class="mb-2"></div>
      <details class="mb-2">
        <summary class="small" style="cursor:pointer;font-weight:700;color:var(--teal-700);">View Live-Verified Protein (${seqRec.prot_len_aa} aa) &amp; Spliced CDS (${seqRec.cds_len_bp} bp) FASTA</summary>
        <div class="mt-1">
          <div class="xs muted mb-1">Protein FASTA (${esc(seqRec.prot_accession)}):</div>
          <pre class="code-box" style="max-height:150px;">${esc(seqRec.protein_fasta)}</pre>
          <div class="xs muted mt-2 mb-1">Spliced CDS FASTA (${esc(seqRec.nucl_accession)}):</div>
          <pre class="code-box" style="max-height:150px;">${esc(seqRec.cds_fasta)}</pre>
        </div>
      </details>` : `<div class="callout callout-amber xs mb-2">Full-length CDS/Protein FASTA indexing pending NCBI curation for this comparator/locus.</div>`}

      ${ems.length ? `<div class="mb-2">
        <strong class="small">Validated EMS Loss-of-Function Alleles (${ems.length})</strong>
        <div class="table-wrap mt-1"><table class="data-table">
          <thead><tr><th>Mutant</th><th>DNA</th><th>AA</th><th>Domain</th><th>Pipeline</th></tr></thead>
          <tbody>${ems.map(e => `<tr><td class="mono xs">${esc(e.mutant_id)}</td><td class="mono xs">${esc(e.dna_change)}</td><td class="mono"><strong>${esc(e.aa_change)}</strong></td><td class="xs">${esc(e.domain)}</td><td class="xs muted">${esc(e.discovery_pipeline)}</td></tr>`).join('')}</tbody>
        </table></div>
      </div>` : ''}

      ${avrs.length ? `<div>
        <strong class="small">Cognate Avr &amp; Structural Records</strong>
        ${avrs.map(a => `<div class="callout callout-indigo mt-1 xs"><strong>${esc(a.avr_gene)}</strong> (${esc(a.pathogen)}) · ${esc(a.interaction_mode)} · ${esc(a.structural_note)}</div>`).join('')}
      </div>` : ''}
    `;
  } catch (err) {
    body.innerHTML = `<div class="callout callout-rose">Failed to load gene details: ${esc(err.message)}</div>`;
  }
}

function uploadBlastRefFile(file) {
  if (!file) return;
  if (file.size > 550 * 1024 * 1024) {
    return showToast('File exceeds 550 MB browser limit. Register via Local FASTA Path instead.');
  }
  const tier = document.getElementById('reg-tier').value || 'prot';
  const disp = document.getElementById('reg-display-name').value.trim() || file.name.replace(/\.(fa|fasta|fna|faa|pep)(\.gz)?$/i, '');
  const st = document.getElementById('reg-job-status');
  st.textContent = `Uploading ${file.name} (${(file.size / 1048576).toFixed(1)} MB) as ${tier}...`;

  const url = `/api/sifi/upload_reference?filename=${encodeURIComponent(file.name)}&display_name=${encodeURIComponent(disp)}&tier=${encodeURIComponent(tier)}&species=Triticum%20aestivum`;
  const xhr = new XMLHttpRequest();
  xhr.open('POST', url, true);
  xhr.setRequestHeader('Content-Type', 'application/octet-stream');
  xhr.onload = () => {
    try {
      const resp = JSON.parse(xhr.responseText);
      if (xhr.status !== 200 || resp.error) throw new Error(resp.error || `HTTP ${xhr.status}`);
      st.textContent = `Uploaded! Indexing ${disp} with makeblastdb...`;
      pollGenomeIndexJob(resp.job_id, st, async rec => {
        await refreshGenomeRegistry();
        if (rec && rec.db_id) {
          document.getElementById('blast-target-db').value = `genome:${rec.db_id}`;
          toggleBlastCustomSubject();
        }
      });
    } catch (e) {
      st.textContent = `Upload error: ${e.message}`;
    }
  };
  xhr.onerror = () => { st.textContent = 'Network error during upload.'; };
  xhr.send(file);
}

/* ==========================================================================
   TAB 4 — TOOL 8: LIVE MULTI-DATABASE NCBI & UNIPROT SEARCH HUB
   ========================================================================== */
function setNcbiSearchMode(mode) {
  STATE.ncbiSearchMode = mode;
  document.querySelectorAll('#ncbi-db-switch .mode-btn').forEach(b => {
    b.classList.toggle('active', b.dataset.mode === mode);
  });
  const ph = {
    nuccore: 'e.g. Lr47, Yr15, KC573058.1, Triticum aestivum resistance mRNA...',
    protein: 'e.g. CDC48, HSP100, AGP75918.1, Puccinia effector...',
    both_prot: 'e.g. CDC48, TaTLP1, tandem kinase, Q8W3K0...',
    gene: 'e.g. Lr34, Yr15, TaHSP100, NPR1...',
    pubmed: 'e.g. wheat leaf rust resistance gene cloning, Lr47, Sr35 resistosome...',
  };
  const inp = document.getElementById('prot-search-q');
  if (inp) inp.placeholder = ph[mode] || ph.nuccore;
}

function quickNcbiSearch(mode, q, org) {
  setNcbiSearchMode(mode);
  document.getElementById('prot-search-q').value = q;
  document.getElementById('prot-search-org').value = org;
  runExternalProteinSearch();
}

async function runExternalProteinSearch() {
  const q = document.getElementById('prot-search-q').value.trim();
  const mode = STATE.ncbiSearchMode || 'nuccore';
  const org = document.getElementById('prot-search-org').value;
  const limit = document.getElementById('prot-search-limit').value || '15';
  const btn = document.getElementById('btn-prot-search');
  const st = document.getElementById('prot-search-status');
  const box = document.getElementById('prot-search-results');
  if (!q) return showToast('Enter a gene, protein, keyword, accession, or author to search NCBI live.');

  btn.disabled = true;
  st.textContent = `Searching live (${mode})...`;
  box.innerHTML = `<div class="small muted">Querying live NCBI / UniProt servers for "${esc(q)}"...</div>`;

  try {
    if (mode === 'both_prot') {
      const res = await apiGet(`/api/protein/search?q=${encodeURIComponent(q)}&source=both&organism=${encodeURIComponent(org)}&limit=${encodeURIComponent(limit)}`);
      st.textContent = `Found ${res.count} UniProtKB + NCBI Protein record(s)`;
      if (!res.results || !res.results.length) {
        box.innerHTML = `<div class="callout callout-amber">No proteins matched "${esc(q)}" under "${esc(org)}". Try Organism Filter = <strong>All Organisms</strong>.</div>`;
        return;
      }
      box.innerHTML = `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>Accession &amp; Source</th><th>Protein Description</th><th>Organism</th><th>Length</th><th>Send Sequence To</th></tr></thead>
        <tbody>${res.results.map(r => {
          const sKey = r.source === 'UniProtKB' ? 'uniprot' : 'protein';
          return `<tr>
            <td><a class="ext-pill ${sKey === 'uniprot' ? 'ext-pill-ipr' : 'ext-pill-ncbi'}" href="${esc(r.external_url)}" target="_blank" rel="noopener">${esc(r.accession)} ↗</a><div class="xs muted mt-1">${esc(r.source)}</div></td>
            <td class="small"><strong>${esc(r.protein_name)}</strong>${r.gene_names ? `<div class="xs mono muted">Gene: ${esc(r.gene_names)}</div>` : ''}</td>
            <td class="xs italic">${esc(r.organism || '—')}</td>
            <td class="mono xs">${r.length_aa ? r.length_aa + ' aa' : '—'}</td>
            <td><div class="flex-row" style="gap:0.3rem;">
              <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','${sKey}','view')">FASTA</button>
              <button class="btn btn-primary btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','${sKey}','blast')">BLAST+</button>
              <button class="btn btn-dark btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','${sKey}','interpro')">InterProScan</button>
              <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','${sKey}','workbench')">NLR/Avr</button>
            </div></td>
          </tr>`;
        }).join('')}</tbody>
      </table></div>`;
      return;
    }

    // Native Live NCBI E-utilities Search (nuccore | protein | gene | pubmed)
    const res = await apiGet(`/api/ncbi/search?db=${encodeURIComponent(mode)}&q=${encodeURIComponent(q)}&organism=${encodeURIComponent(org)}&limit=${encodeURIComponent(limit)}`);
    st.textContent = `Showing ${res.count} of ${res.total_hits.toLocaleString()} live NCBI ${res.db} hit(s)`;

    const headerBanner = `<div class="flex-between callout callout-teal mb-2 xs">
      <span><strong>NCBI Live (${esc(res.db.toUpperCase())}):</strong> Found <strong>${res.total_hits.toLocaleString()}</strong> total records matching <span class="mono">${esc(res.query)}</span> (showing top ${res.count}).</span>
      <a class="ext-pill ext-pill-ncbi" href="${esc(res.ncbi_web_url)}" target="_blank" rel="noopener">Open All on NCBI ↗</a>
    </div>`;

    if (!res.results || !res.results.length) {
      box.innerHTML = headerBanner + `<div class="callout callout-amber">No NCBI ${esc(res.db)} records matched. Try switching Organism Filter to <strong>All Organisms</strong> or broadening keywords.</div>`;
      return;
    }

    if (mode === 'nuccore') {
      box.innerHTML = headerBanner + `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>NCBI Accession</th><th>Title / Description</th><th>Organism</th><th>Length</th><th>Fetch &amp; Send DNA To</th></tr></thead>
        <tbody>${res.results.map(r => `<tr>
          <td><a class="ext-pill ext-pill-ncbi" href="${esc(r.external_url)}" target="_blank" rel="noopener">${esc(r.accession)} ↗</a><div class="xs muted mt-1">${esc(r.moltype)} · ${esc(r.updated)}</div></td>
          <td class="small"><strong>${esc(r.title)}</strong></td>
          <td class="xs italic">${esc(r.organism || '—')}</td>
          <td class="mono xs">${r.length ? r.length.toLocaleString() + ' bp' : '—'}</td>
          <td><div class="flex-row" style="gap:0.28rem;">
            <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','nuccore','view')">FASTA</button>
            <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','nuccore_cds','view')">CDS</button>
            <button class="btn btn-primary btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','nuccore','blast')">BLAST+</button>
            <button class="btn btn-dark btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','nuccore_cds','primerblast')">Primer-BLAST</button>
            <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','nuccore_cds','vigs')">si-Fi21</button>
            <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','nuccore_cds','lic')">LIC</button>
          </div></td>
        </tr>`).join('')}</tbody>
      </table></div>`;
    } else if (mode === 'protein') {
      box.innerHTML = headerBanner + `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>NCBI Protein</th><th>Title / Description</th><th>Organism</th><th>Length</th><th>Fetch &amp; Send Protein To</th></tr></thead>
        <tbody>${res.results.map(r => `<tr>
          <td><a class="ext-pill ext-pill-ncbi" href="${esc(r.external_url)}" target="_blank" rel="noopener">${esc(r.accession)} ↗</a><div class="xs muted mt-1">${esc(r.updated)}</div></td>
          <td class="small"><strong>${esc(r.title)}</strong></td>
          <td class="xs italic">${esc(r.organism || '—')}</td>
          <td class="mono xs">${r.length ? r.length.toLocaleString() + ' aa' : '—'}</td>
          <td><div class="flex-row" style="gap:0.3rem;">
            <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','protein','view')">FASTA</button>
            <button class="btn btn-primary btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','protein','blast')">BLAST+</button>
            <button class="btn btn-dark btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','protein','interpro')">InterProScan</button>
            <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(r.accession)}','protein','workbench')">NLR/Avr</button>
          </div></td>
        </tr>`).join('')}</tbody>
      </table></div>`;
    } else if (mode === 'gene') {
      box.innerHTML = headerBanner + `<div class="table-wrap"><table class="data-table">
        <thead><tr><th>Gene Symbol &amp; ID</th><th>Description &amp; Summary</th><th>Chr</th><th>Organism</th><th>Actions</th></tr></thead>
        <tbody>${res.results.map(r => `<tr>
          <td><a class="ext-pill ext-pill-ncbi" href="${esc(r.external_url)}" target="_blank" rel="noopener">${esc(r.symbol)} ↗</a><div class="xs mono muted mt-1">${esc(r.accession)}</div></td>
          <td class="small"><strong>${esc(r.title)}</strong>${r.aliases ? `<div class="xs muted">Aliases: ${esc(r.aliases)}</div>` : ''}${r.summary ? `<div class="xs muted mt-1">${esc(r.summary)}</div>` : ''}</td>
          <td class="mono xs">${esc(r.chromosome || '—')}</td>
          <td class="xs italic">${esc(r.organism || '—')}</td>
          <td><div class="flex-row" style="gap:0.3rem;">
            <button class="btn btn-outline btn-xs" onclick="quickNcbiSearch('nuccore','${esc(r.symbol)}','${esc(org)}')">Find DNA</button>
            <button class="btn btn-outline btn-xs" onclick="quickNcbiSearch('protein','${esc(r.symbol)}','${esc(org)}')">Find Protein</button>
          </div></td>
        </tr>`).join('')}</tbody>
      </table></div>`;
    } else if (mode === 'pubmed') {
      box.innerHTML = headerBanner + `<div class="grid-2">${res.results.map(r => {
        const bib = `@article{PMID_${r.uid},\n  author  = {${r.authors}},\n  title   = {{${r.title}}},\n  journal = {${r.journal}},\n  year    = {${r.year}},\n  volume  = {${r.volume}}${r.doi ? `,\n  doi     = {${r.doi}}` : ''}\n}`;
        const sk = `pmid_${r.uid}`;
        STATE.copyStore[sk] = bib;
        return `<div class="card-subtle" style="background:#ffffff;">
          <div class="flex-between mb-1">
            <span class="badge badge-teal mono">${esc(r.accession)}</span>
            <span class="mono xs muted">${esc(r.journal)} (${esc(r.year || r.pubdate)})</span>
          </div>
          <div style="font-weight:700;font-size:0.89rem;color:var(--primary-dark);">${esc(r.title)}</div>
          <div class="xs muted mt-1">${esc(r.authors)}${r.volume ? ` · ${esc(r.volume)}` : ''}</div>
          <div class="flex-row mt-2">
            <a class="ext-pill ext-pill-ncbi" href="${esc(r.external_url)}" target="_blank" rel="noopener">PubMed ↗</a>
            ${r.doi ? `<a class="ext-pill ext-pill-ipr" href="https://doi.org/${encodeURIComponent(r.doi)}" target="_blank" rel="noopener">DOI ↗</a>` : ''}
            <button class="btn btn-outline btn-xs" onclick="copyFromStore('${sk}','PubMed BibTeX copied!')">Copy BibTeX</button>
          </div>
        </div>`;
      }).join('')}</div>`;
    }
  } catch (err) {
    box.innerHTML = `<div class="callout callout-rose"><strong>NCBI Live Search Error:</strong> ${esc(err.message)}</div>`;
    st.textContent = 'Search failed';
  } finally {
    btn.disabled = false;
  }
}

async function fetchDirectProteinAcc() {
  const acc = document.getElementById('prot-direct-acc').value.trim();
  const db = document.getElementById('prot-direct-db').value;
  if (!acc) return showToast('Enter an NCBI or UniProt accession first.');
  fetchAndRouteSequence(acc, db, 'view');
}

async function fetchAndRouteSequence(accession, sourceDb, action) {
  const st = document.getElementById('prot-search-status');
  const prevBox = document.getElementById('prot-fasta-preview');
  st.textContent = `Fetching live FASTA for ${accession}...`;
  try {
    let rec;
    if (sourceDb === 'uniprot') {
      const r = await apiGet(`/api/protein/fetch?accession=${encodeURIComponent(accession)}&source=uniprot`);
      rec = { accession: r.accession, source: r.source, length: r.length_aa, unit: 'aa', fasta: r.protein_fasta, external_url: r.external_url };
    } else {
      const isCds = sourceDb === 'nuccore_cds';
      const dbParam = isCds ? 'nuccore' : sourceDb;
      rec = await apiGet(`/api/ncbi/fetch?accession=${encodeURIComponent(accession)}&db=${encodeURIComponent(dbParam)}&cds=${isCds ? '1' : '0'}`);
    }
    st.textContent = `Fetched ${rec.accession} (${rec.length.toLocaleString()} ${rec.unit} from ${rec.source})`;

    if (action === 'blast') {
      document.getElementById('blast-query').value = rec.fasta;
      document.getElementById('blast-program').value = 'auto';
      navigateTo('tools', 'blast');
      showToast(`Loaded ${rec.accession} (${rec.length} ${rec.unit}) into NCBI BLAST+`);
      return;
    }
    if (action === 'interpro') {
      const sel = document.getElementById('ipr-seq-gene');
      if (sel) sel.value = '';
      document.getElementById('ipr-seq-fasta').value = rec.fasta;
      document.getElementById('ipr-scan-status').textContent = `Loaded ${rec.source} ${rec.accession} (${rec.length} aa) — ready to scan!`;
      navigateTo('tools', 'interpro');
      showToast(`Loaded ${rec.accession} into 3-Tier InterProScan 5`);
      return;
    }
    if (action === 'workbench') {
      document.getElementById('wb-fasta').value = rec.fasta;
      navigateTo('tools', 'workbench');
      showToast(`Loaded ${rec.accession} into PhytoPathKit Scanner`);
      return;
    }
    if (action === 'primerblast') {
      document.getElementById('pb-custom-seq').value = rec.fasta;
      setPrimerBlastMode('design');
      navigateTo('tools', 'primerblast');
      showToast(`Loaded ${rec.accession} (${rec.length} bp) into Primer-BLAST`);
      return;
    }
    if (action === 'vigs') {
      document.getElementById('sifi-custom-seq').value = rec.fasta;
      navigateTo('tools', 'vigs');
      showToast(`Loaded ${rec.accession} (${rec.length} bp) into si-Fi21 VIGS`);
      return;
    }
    if (action === 'lic') {
      const cleanDna = rec.fasta.split('\n').filter(l => !l.startsWith('>')).join('').trim();
      document.getElementById('lic-cds-input').value = cleanDna;
      document.getElementById('lic-status').textContent = `Loaded live NCBI ${rec.accession} (${cleanDna.length} bp)`;
      navigateTo('tools', 'lic');
      showToast(`Loaded ${rec.accession} into Full-Length LIC Cloning`);
      return;
    }

    // Default: Preview FASTA inline with DNA vs Protein contextual tool buttons
    STATE.copyStore['ext_prot_fa'] = rec.fasta;
    const isDna = rec.unit === 'bp';
    const ext = isDna ? 'fna' : 'faa';
    prevBox.classList.remove('hidden');
    prevBox.innerHTML = `<div class="card-subtle" style="border-color:var(--primary);">
      <div class="flex-between mb-1">
        <div>
          <span class="badge badge-teal">${esc(rec.source)}</span>
          <a class="ext-pill ext-pill-ncbi" style="margin-left:0.35rem;" href="${esc(rec.external_url)}" target="_blank" rel="noopener">${esc(rec.accession)} ↗</a>
          <span class="xs muted" style="margin-left:0.3rem;">(${rec.length.toLocaleString()} ${rec.unit})</span>
        </div>
        <div class="flex-row" style="gap:0.3rem;">
          <button class="btn btn-outline btn-xs" onclick="copyFromStore('ext_prot_fa','FASTA copied!')">Copy FASTA</button>
          <button class="btn btn-outline btn-xs" onclick="downloadBlob(STATE.copyStore['ext_prot_fa'],'${esc(rec.accession)}.${ext}','text/plain')">Download .${ext}</button>
          <button class="btn btn-primary btn-xs" onclick="fetchAndRouteSequence('${esc(rec.accession)}','${esc(sourceDb)}','blast')">BLAST+</button>
          ${isDna
            ? `<button class="btn btn-dark btn-xs" onclick="fetchAndRouteSequence('${esc(rec.accession)}','${esc(sourceDb)}','primerblast')">Primer-BLAST</button>
               <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(rec.accession)}','${esc(sourceDb)}','vigs')">si-Fi21</button>
               <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(rec.accession)}','${esc(sourceDb)}','lic')">LIC</button>`
            : `<button class="btn btn-dark btn-xs" onclick="fetchAndRouteSequence('${esc(rec.accession)}','${esc(sourceDb)}','interpro')">InterProScan 5</button>
               <button class="btn btn-outline btn-xs" onclick="fetchAndRouteSequence('${esc(rec.accession)}','${esc(sourceDb)}','workbench')">NLR/Avr</button>`}
        </div>
      </div>
      <pre class="code-box" style="max-height:175px;">${esc(rec.fasta.slice(0, 6000))}${rec.fasta.length > 6000 ? '\n... [preview truncated; full sequence will be sent to tools or downloaded]' : ''}</pre>
    </div>`;
  } catch (err) {
    st.textContent = `Fetch error: ${err.message}`;
    showToast(`Could not fetch ${accession}: ${err.message}`);
  }
}

function openPhenotypeLightbox(src, title, caption) {
  const lb = document.getElementById('phenotype-lightbox');
  if (!lb) return;
  document.getElementById('lightbox-img').src = src;
  document.getElementById('lightbox-title').textContent = title || 'Phenotype Reference Plate';
  document.getElementById('lightbox-cap').textContent = caption || '';
  lb.classList.remove('hidden');
}

function closePhenotypeLightbox() {
  const lb = document.getElementById('phenotype-lightbox');
  if (lb) lb.classList.add('hidden');
}

document.addEventListener('keydown', (e) => {
  if (e.key === 'Escape') closePhenotypeLightbox();
});

function copyScaleBibtex() {
  const bib = `@techreport{Stakman1962,
  author      = {Stakman, E. C. and Stewart, D. M. and Loegering, W. Q.},
  title       = {Identification of physiologic races of Puccinia graminis var. tritici},
  institution = {USDA Agricultural Research Service},
  number      = {E-617 (Revised)},
  pages       = {1--53},
  year        = {1962}
}

@book{Roelfs1992,
  author    = {Roelfs, A. P. and Singh, R. P. and Saari, E. E.},
  title     = {Rust Diseases of Wheat: Concepts and Methods of Disease Management},
  publisher = {CIMMYT},
  address   = {Mexico, D.F.},
  isbn      = {968-6127-47-X},
  year      = {1992}
}

@article{Long1989,
  author  = {Long, D. L. and Kolmer, J. A.},
  title   = {A North American system of nomenclature for Puccinia recondita f. sp. tritici},
  journal = {Phytopathology},
  volume  = {79},
  pages   = {525--529},
  year    = {1989},
  doi     = {10.1094/Phyto-79-525}
}

@book{McIntosh1995,
  author    = {McIntosh, R. A. and Wellings, C. R. and Park, R. F.},
  title     = {Wheat Rusts: An Atlas of Resistance Genes},
  publisher = {CSIRO / Springer Netherlands},
  year      = {1995},
  doi       = {10.1007/978-94-011-0083-0}
}

@techreport{McNeal1971,
  author      = {McNeal, F. H. and Konzak, C. F. and Smith, E. P. and Tate, W. S. and Russell, T. S.},
  title       = {A uniform system for recording and processing cereal research data},
  institution = {USDA Agricultural Research Service},
  number      = {ARS 34-121},
  pages       = {1--42},
  year        = {1971}
}

@techreport{Line1992,
  author      = {Line, R. F. and Qayoum, A.},
  title       = {Virulence, aggressiveness, evolution, and distribution of races of Puccinia striiformis (the cause of stripe rust of wheat) in North America, 1968--87},
  institution = {USDA},
  number      = {Technical Bulletin No. 1788},
  year        = {1992}
}

@article{Chen2005,
  author  = {Chen, X. M.},
  title   = {Epidemiology and control of stripe rust [Puccinia striiformis f. sp. tritici] on wheat},
  journal = {Canadian Journal of Plant Pathology},
  volume  = {27},
  number  = {3},
  pages   = {314--337},
  year    = {2005},
  doi     = {10.1080/07060660509507230}
}

@article{Peterson1948,
  author  = {Peterson, R. F. and Campbell, A. B. and Hannah, A. E.},
  title   = {A diagrammatic scale for estimating rust intensity on leaves and stems of cereals},
  journal = {Canadian Journal of Research},
  volume  = {26c},
  number  = {5},
  pages   = {496--500},
  year    = {1948},
  doi     = {10.1139/cjr48c-033}
}

@article{Jin2008,
  author  = {Jin, Y. and Szabo, L. J. and Pretorius, Z. A. and Singh, R. P. and Ward, R. and Fetch, T.},
  title   = {Detection of virulence to resistance gene Sr24 within race TTKS of Puccinia graminis f. sp. tritici},
  journal = {Plant Disease},
  volume  = {92},
  number  = {6},
  pages   = {923--926},
  year    = {2008},
  doi     = {10.1094/PDIS-92-6-0923}
}`;
  copyText(bib, 'All 9 phenotyping scale BibTeX citations copied!');
}

document.addEventListener('DOMContentLoaded', initApp);
