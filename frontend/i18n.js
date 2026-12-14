/* ==========================================================================
   RustAtlas v2.5 — Bilingual i18n Engine (English <-> 简体中文)
   Lossless DOM translation with domain-accurate wheat rust genomics terms.
   ========================================================================== */

(function () {
  const STORAGE_KEY = 'rustatlas_lang';
  let currentLang = localStorage.getItem(STORAGE_KEY) === 'zh' ? 'zh' : 'en';

  const GROUP_ZH = {
    home: '首页',
    genes: '基因',
    pangenome: '泛基因组',
    tools: '工具',
    breeding: '育种',
    resources: '资源',
  };

  // Dropdown item titles & subtitles keyed by "group/sub"
  const DROPDOWN_ZH = {
    'home/overview': ['总览与统计', '核心指标、分布图表与 Zenodo 引用'],
    'home/mission': ['科学使命', '小麦族抗病免疫与持久抗性育种目标'],
    'home/about': ['关于与审编标准', 'NCBI、InterPro 与 BLAST+ 核验规范'],
    'home/news': ['更新日志', '版本发布记录与平台功能升级'],

    'genes/cloned': ['已克隆抗病基因', '48 个经核验的已克隆 Lr / Sr / Yr 基因'],
    'genes/uncloned': ['未克隆定位位点', '34 个严格分离的定位位点 (Lr28、Lr46、Sr2 等)'],
    'genes/idiogram': ['21 条染色体图谱', '交互式 A / B / D 亚基因组染色体臂定位图'],

    'pangenome/matrix': ['56 亚基因组矩阵', '30 个直系同源群 × 56 个小麦族单倍体亚基因组'],
    'pangenome/expression': ['表达图谱', '0–120 hpi log₂(TPM+1) 与行 Z-Score 热图'],

    'tools/blast': ['NCBI BLAST+ 与基因组库', '本地 BLAST+ 2.17、站内在线 BLAST 及 .fa.gz 建库'],
    'tools/primerblast': ['Primer-BLAST 与 KASP', 'SantaLucia NN4 引物设计、虚拟电泳与 KASP 标记'],
    'tools/lic': ['全长克隆与 LIC 引物', 'pCAMBIA、pBSMV 与 pET 全长基因 LIC 引物设计'],
    'tools/vigs': ['VIGS (si-Fi21) 与上传', '21-nt 脱靶扫描、参考序列上传与定量 RT-qPCR'],
    'tools/interpro': ['InterProScan 5 注释', '一键 EBI 目录查询与三层蛋白结构域预测'],
    'tools/ems': ['EMS 变异影响检测', '野生型/突变型密码子与 P-loop 检测及 EMS 突变库'],
    'tools/workbench': ['抗病受体与效应子扫描', 'PhytoPathKit 实时 NLR / WTK / Avr 特征预测'],
    'tools/proteinsearch': ['NCBI 与 UniProt 实时检索', '实时检索 NCBI 核酸、蛋白、基因、文献与 UniProt'],

    'breeding/registry': ['分子标记登记库', 'KASP / STS / SSR / CAPS 诊断标记及 TSV 导出'],
    'breeding/pyramid': ['基因聚合与持久抗性模拟', '等位/连锁冲突诊断与 20 季双核协同进化模拟'],
    'breeding/avr': ['寄主 R – 病原 Avr 结构', '冷冻电镜 PDB (7XE0、7MQQ) 与病原逃逸机制'],

    'resources/papers': ['克隆文献库', '61 篇 CrossRef 核验文献 (2003–2026) 与 BibTeX'],
    'resources/protocols': ['抗性表型鉴定与种质库', 'Stakman 0–4、McNeal 0–9 实拍图、GRIN 与 SeedStor'],
    'resources/api': ['REST API 在线调试', '交互式 JSON 实时预览、cURL 与 Python 代码'],
    'resources/downloads': ['数据下载与提交', '核验 FASTA / CSV 数据包下载与新位点提交'],
  };

  // Dedicated standalone page headers keyed by "group/sub"
  const PAGE_META_ZH = {
    'home/overview': { title: '总览与统计', sub: '' },
    'home/mission': {
      title: '科学使命',
      sub: '连接小麦族锈病抗性基因功能克隆、多倍体泛基因组学与持久抗性分子育种。',
    },
    'home/about': {
      title: '关于与数据审编标准',
      sub: '基于 NCBI GenBank/GenPept 实时核验、EMBL-EBI InterPro 注释验证以及已克隆与未克隆位点严格分离机制。',
    },
    'home/news': {
      title: '动态与版本更新日志',
      sub: '平台版本演进、序列审计记录及生物信息学工作台功能升级。',
    },
    'genes/cloned': {
      title: '已克隆小麦锈病抗病基因目录',
      sub: '48 个经审编的已克隆叶锈、条锈和秆锈抗病基因，附 NCBI 核验登录号与一键 EMBL-EBI InterPro 链接。',
    },
    'genes/uncloned': {
      title: '已定位未克隆小麦锈病抗性位点',
      sub: '34 个已遗传定位但尚未克隆的育种抗性位点——与已克隆基因序列数据库严格分离。',
    },
    'genes/idiogram': {
      title: '六倍体小麦 21 条染色体模式图',
      sub: '交互式 A、B、D 亚基因组染色体臂分布及外源易位片段定位，支持染色体臂放大检视。',
    },
    'pangenome/matrix': {
      title: '56 亚基因组超级泛基因组 CNV 矩阵',
      sub: '涵盖 30 个抗病直系同源群与 56 个二倍体、四倍体和六倍体小麦族单倍体亚基因组的拷贝数变异图谱。',
    },
    'pangenome/expression': {
      title: '侵染阶段基因表达图谱 (0–120 hpi)',
      sub: '小麦叶锈菌、条锈菌与秆锈菌侵染时间进程下的抗病基因转录诱导动态特征。',
    },
    'tools/blast': {
      title: 'NCBI BLAST+ 2.17 与参考基因组库',
      sub: '支持本地库与站内在线 NCBI/EBI 实时比对，配备图形覆盖轨道、红/金双色错配高亮与 .fa/.fa.gz 建库。',
    },
    'tools/primerblast': {
      title: 'SantaLucia NN4 引物设计 (Primer-BLAST) 与 KASP',
      sub: '最近邻热力学计算、批量 blastn-short 电子 PCR 特异性校验、虚拟琼脂糖电泳图与 FAM/HEX KASP 引物设计。',
    },
    'tools/lic': {
      title: '全长基因克隆与 LIC 引物设计器',
      sub: '自动加载 NCBI 核验剪接 CDS，支持 pCAMBIA-LIC、pCa-γbLIC、pET-LIC 及自定义接头与降落 PCR 参数。',
    },
    'tools/vigs': {
      title: 'si-Fi21 VIGS 靶标设计与参考序列上传',
      sub: '21-nt AGO1 链不对称性评分、无空位脱靶扫描、拖拽上传高达 550 MB 参考 FASTA 及外部定量 RT-qPCR 引物设计。',
    },
    'tools/interpro': {
      title: 'InterPro / UniProt 核验与三层 InterProScan 5',
      sub: 'EMBL-EBI 实时登录号验证、48 个已克隆基因一键蛋白目录以及 UniParc MD5 + 实时 EBI 结构域扫描。',
    },
    'tools/ems': {
      title: 'EMS 突变等位基因库与编码变异影响检测',
      sub: '野生型与突变型密码子翻译对比、典型 G→A / C→T 转换核验、Walker-A P-loop 破坏检测与 EMS 等位基因目录。',
    },
    'tools/workbench': {
      title: 'PhytoPathKit 免疫受体与效应子扫描器',
      sub: '基于 Python 实时结构基序预测寄主免疫受体 (NLR、WTK、RLK) 与锈菌/卵菌效应蛋白。',
    },
    'tools/proteinsearch': {
      title: 'NCBI 与 UniProt 实时检索中心',
      sub: '实时检索 NCBI 核酸 (GenBank/RefSeq)、蛋白质、基因、PubMed 文献与 UniProtKB，并支持一键导入各分析工具。',
    },
    'breeding/registry': {
      title: '已验证诊断分子标记登记库',
      sub: '覆盖已克隆抗病基因与未克隆育种位点的 KASP、STS、CAPS 和 SSR 分子标记信息。',
    },
    'breeding/pyramid': {
      title: '基因聚合冲突诊断与 20 季持久抗性模拟器',
      sub: '等位基因及染色体臂连锁排斥冲突分析，结合 30 次重复 PhytoPathKit 双核病原协同进化模拟。',
    },
    'breeding/avr': {
      title: '寄主 R 基因 – 病原 Avr 互作与抗病小体三维结构',
      sub: '对应锈菌无毒效应子、经核验的冷冻电镜 RCSB PDB 结构 (7XE0、7MQQ、8V1J) 及体细胞交换/杂合性缺失逃逸途径。',
    },
    'resources/papers': {
      title: '小麦锈病抗性基因克隆与结构免疫核心文献库',
      sub: '61 篇经 CrossRef 实时核验的里程碑文献 (2003–2026)，支持分类筛选与一键 BibTeX 导出。',
    },
    'resources/protocols': {
      title: '抗性表型鉴定标准与国际种质资源中心',
      sub: 'Stakman (0–4) 秆/叶锈侵染型、McNeal (0–9) 条锈侵染型实拍图谱、改良 Cobb 成株分级及 GRIN / SeedStor / CIMMYT 种质库。',
    },
    'resources/api': {
      title: 'RustAtlas REST API 在线调试器',
      sub: '直接在浏览器中测试实时 JSON 接口，并一键复制即用型 cURL 与 Python 请求代码。',
    },
    'resources/downloads': {
      title: '批量数据下载与社区新位点提交',
      sub: '下载经核验的克隆基因 CDS/蛋白 FASTA、CSV 表格，或向审编队列提交新克隆的抗病基因与标记。',
    },
  };

  // Exact normalized-text English -> Simplified Chinese scientific phrase dictionary
  const PHRASE_ZH = {
    // Brand & Hero
    'Wheat Rust Resistance Genomics & Molecular Breeding Portal': '小麦锈病抗性基因组学与分子育种平台',
    'Triticeae Immunity Portal · Live NCBI & EMBL-EBI Verified': '小麦族免疫基因组平台 · NCBI 与 EMBL-EBI 实时核验',
    'Integrated Wheat Rust Resistance Genomics, Super-Pangenome & Molecular Breeding Workbench': '小麦锈病抗性基因组学、超级泛基因组与分子育种一体化工作台',
    'A live, sequence-verified atlas uniting cloned wheat leaf, stripe, and stem rust resistance genes with strictly separated mapped uncloned loci, 56-subgenome Triticeae CNV dynamics, local NCBI BLAST+ 2.17, SantaLucia NN4 Primer-BLAST, si-Fi21 VIGS/LIC design, and EMBL-EBI InterProScan 5.': '一个实时序列核验的小麦锈病抗性图谱，整合已克隆叶锈、条锈和秆锈抗病基因、严格分离的未克隆定位位点、56 亚基因组小麦族 CNV 动态、本地与在线 NCBI BLAST+、SantaLucia NN4 Primer-BLAST、si-Fi21 VIGS/LIC 设计及 EMBL-EBI InterProScan 5。',
    'Search Atlas': '检索图谱',
    'Quick Jump:': '快速跳转：',
    'Lr28 (Uncloned)': 'Lr28 (未克隆)',
    'NCBI Live Search': 'NCBI 实时检索',
    'Menu ☰': '菜单 ☰',

    // Overview KPIs & Charts
    'Cloned R-Genes': '已克隆抗病基因',
    'Full-length verified catalog (Lr, Sr, Yr)': '全长序列核验目录 (Lr、Sr、Yr)',
    'Uncloned Mapped Loci': '未克隆定位位点',
    'Strictly separated from cloned genes': '与已克隆基因严格分离',
    'NCBI-Verified CDS/Prot': 'NCBI 核验 CDS / 蛋白',
    'Exact CDS = 3×AA+3 verified': '严格核验 CDS = 3×AA + 3',
    'Assemblies / Subgenomes': '基因组组装 / 亚基因组',
    'Diploid, tetraploid & hexaploid wheat': '二倍体、四倍体与六倍体小麦族',
    'EMS & R–Avr Records': 'EMS 与 R–Avr 记录',
    'Validated mutants & cryo-EM resistosomes': '已验证突变体与冷冻电镜抗病小体',
    'Cloned R-Genes by Rust Disease': '已克隆抗病基因按锈病类型分布',
    'Structural Immunity Classes': '免疫受体结构分类统计',
    'Super-Pangenome Distribution Tiers': '超级泛基因组分布层级',

    // Common buttons & controls
    'Export Cloned CSV': '导出已克隆基因 CSV',
    'Download CDS FASTA': '下载 CDS FASTA',
    'Export Uncloned CSV': '导出未克隆位点 CSV',
    'Export All Markers TSV': '导出全部标记 TSV',
    'Export Stack MAS TSV': '导出聚合育种 MAS TSV',
    'Run BLAST+': '运行 BLAST+',
    'Copy BibTeX': '复制 BibTeX',
    'Copy BibTeX Citation': '复制 BibTeX 引用',
    'Copy Scale BibTeX': '复制分级标准 BibTeX',
    'Copy All Citations (.bib)': '复制全部标准文献 (.bib)',
    'Copy': '复制',
    'Close ✕': '关闭 ✕',
    'Click to zoom ⤢': '点击放大查看 ⤢',
    'Fetch Live JSON': '获取实时 JSON',
    'cURL Snippet': 'cURL 命令示例',
    'Python Snippet': 'Python 代码示例',
    'Select Live Endpoint': '选择实时 API 接口',
    'Reset Filters': '重置筛选',
    'Reset': '重置',
    'Search': '检索',
    'Submit': '提交',

    // Table headers
    'Gene': '基因',
    'Symbol': '基因符号',
    'Disease': '锈病类型',
    'Class': '结构类别',
    'Structural Class': '结构分类',
    'Chromosome': '染色体',
    'Arm': '染色体臂',
    'Chr': '染色体',
    'Origin': '供体来源',
    'Origin Species': '供体物种',
    'Year': '年份',
    'Accession': '登录号',
    'Method': '克隆方法',
    'Cloning Method': '克隆策略',
    'Marker': '诊断标记',
    'Diagnostic Marker': '诊断分子标记',
    'Actions': '操作',
    'Status': '状态',
    'Reaction Class': '抗性反应型',
    'Symptom Description': '症状形态描述',
    'Code': '代码',
    'Host Response': '寄主反应型',
    'CI Constant': '严重度系数 (CI)',
    'Field Phenotype Diagnostic Criteria': '田间表型诊断标准',
    '0–9 Lin.': '0–9 线性值',

    // Phenotyping scales page
    'Stakman 0–4 Seedling Infection Type (IT) Scale (Stem & Leaf Rust)': 'Stakman 0–4 级苗期侵染型 (IT) 分级标准（秆锈病与叶锈病）',
    'McNeal 0–9 Infection Type Scale (Stripe Rust — Pst)': 'McNeal 0–9 级侵染型分级标准（条锈病 — Pst）',
    'Adult-Plant Field Scoring — Modified Cobb Severity (0–100%) & Host Response (R–S)': '成株期田间评价 — 改良 Cobb 严重度 (0–100%) 与寄主反应型 (R–S)',
    'Verified Classification Citations (Stakman 0–4 Scale)': '权威分级标准参考文献（Stakman 0–4 级标准）',
    'Verified Classification Citations (McNeal 0–9 Scale)': '权威分级标准参考文献（McNeal 0–9 级标准）',
    'Verified Field Severity & Race Nomenclature Citations': '田间严重度与生理小种命名权威参考文献',
    'Verified Germplasm & Differential Stock Centers': '国际权威小麦种质与鉴别寄主资源中心',

    // Phenotype badges
    'Immune': '免疫',
    'Resistant (Fleck)': '近免疫 / 枯斑',
    'Resistant': '抗病',
    'Resistant (Low IT)': '抗病 (低侵染型)',
    'Mod. Resistant': '中抗',
    'Intermediate': '中度反应',
    'Mod. Susceptible': '中感',
    'Susceptible': '感病',
    'Susceptible (High IT)': '感病 (高侵染型)',
    'Highly Susceptible': '高感',
    'Mesothetic': '混合反应 (X)',

    // Literature page
    'All Categories': '全部分类',
    'Cloning': '基因克隆',
    'Effectors & Avr': '效应子与无毒基因',
    'Mapping & Breeding': '定位与育种',
    'Methods': '技术方法',
    'Reviews & Genomics': '综述与基因组学',

    // Footer
    'Explore & Tools': '探索与分析工具',
    'Data & Community': '数据与学术社区',
    'Partner Resources': '国际合作数据库',
    'Cloned R-Genes Catalog (48)': '已克隆抗病基因目录 (48)',
    'Uncloned Mapped Loci (34)': '未克隆定位位点 (34)',
    '21-Chr Wheat Idiogram': '小麦 21 条染色体图谱',
    '56-Subgenome CNV Matrix': '56 亚基因组 CNV 矩阵',
    'NCBI BLAST+ (Local & Remote)': 'NCBI BLAST+（本地与在线）',
    'Primer-BLAST & KASP Designer': 'Primer-BLAST 与 KASP 设计',
    'si-Fi21 VIGS & LIC Cloning': 'si-Fi21 VIGS 与 LIC 克隆',
    'NCBI & UniProt Live Search': 'NCBI 与 UniProt 实时检索',
    'Verified CDS FASTA': '核验 CDS 序列 (FASTA)',
    'Verified Protein FASTA': '核验蛋白序列 (FASTA)',
    'Cloned R-Genes CSV': '已克隆基因表格 (CSV)',
    'Uncloned Loci CSV': '未克隆位点表格 (CSV)',
    'Cloning Literature (61 Papers)': '克隆文献库 (61 篇)',
    'Live REST API Explorer': 'REST API 在线调试',
    'Submit a New Locus': '提交新抗病位点',
    'Curation Standards': '数据审编标准',
    'Open Access (CC BY 4.0)': '开放获取 (CC BY 4.0)',
    'Release Notes': '更新日志',
    'Phenotyping Scales': '抗性分级标准',
    'Back to Top ↑': '返回顶部 ↑',
  };

  const PLACEHOLDER_ZH = {
    'hero-search-input': '检索基因 (Sr35、Yr15、Lr34、Lr28)、染色体臂 (2BS、7DS)、登录号 (KC573058.1) 或结构类 (WTK)...',
  };

  function normText(s) {
    return String(s || '').replace(/\s+/g, ' ').trim();
  }

  function translateElementExact(el, toZh) {
    if (!el || el.closest('pre, code, .code-box, .alignment-box, .mono-seq')) return;
    // Only translate leaf-ish elements (no nested interactive buttons/inputs)
    if (el.querySelector('input, select, textarea, table, button, svg')) return;

    if (el.dataset.i18nEn === undefined) {
      el.dataset.i18nEn = el.innerHTML;
      el.dataset.i18nKey = normText(el.textContent);
    }
    const key = el.dataset.i18nKey;
    if (!toZh) {
      if (el.innerHTML !== el.dataset.i18nEn) {
        el.innerHTML = el.dataset.i18nEn;
      }
      return;
    }
    const zh = PHRASE_ZH[key];
    if (zh) {
      el.textContent = zh;
    }
  }

  function applyLanguage(lang) {
    currentLang = lang === 'zh' ? 'zh' : 'en';
    localStorage.setItem(STORAGE_KEY, currentLang);
    document.documentElement.lang = currentLang === 'zh' ? 'zh-CN' : 'en';

    const toZh = currentLang === 'zh';

    // 1. Update toggle pill active state
    document.querySelectorAll('.lang-opt').forEach((btn) => {
      btn.classList.toggle('active', btn.dataset.lang === currentLang);
    });

    // 2. Top 6 single-word dropdown triggers (preserve caret)
    document.querySelectorAll('.primary-nav .nav-btn[data-tab]').forEach((btn) => {
      const grp = btn.dataset.tab;
      if (btn.dataset.i18nEn === undefined) {
        btn.dataset.i18nEn = btn.innerHTML;
      }
      if (!toZh) {
        btn.innerHTML = btn.dataset.i18nEn;
      } else if (GROUP_ZH[grp]) {
        btn.innerHTML = `${GROUP_ZH[grp]} <span class="nav-caret">▾</span>`;
      }
    });

    // 3. All 24 dropdown items (title + subtitle)
    document.querySelectorAll('.dropdown-item[data-group][data-sub]').forEach((btn) => {
      const key = `${btn.dataset.group}/${btn.dataset.sub}`;
      const spans = btn.querySelectorAll('span');
      if (spans.length >= 2) {
        if (spans[0].dataset.i18nEn === undefined) spans[0].dataset.i18nEn = spans[0].innerHTML;
        if (spans[1].dataset.i18nEn === undefined) spans[1].dataset.i18nEn = spans[1].innerHTML;
        if (!toZh) {
          spans[0].innerHTML = spans[0].dataset.i18nEn;
          spans[1].innerHTML = spans[1].dataset.i18nEn;
        } else if (DROPDOWN_ZH[key]) {
          spans[0].textContent = DROPDOWN_ZH[key][0];
          spans[1].textContent = DROPDOWN_ZH[key][1];
        }
      }
    });

    // 4. Stack Builder header pill (preserve live count badge)
    const stackBtn = document.querySelector('.stack-pill-btn');
    if (stackBtn) {
      const countEl = document.getElementById('header-stack-count');
      const countVal = countEl ? countEl.textContent : '4';
      stackBtn.innerHTML = `${toZh ? '基因聚合器' : 'Stack Builder'} <span class="stack-count-badge" id="header-stack-count">${countVal}</span>`;
    }

    // 5. Active standalone Page Header & Breadcrumb
    const activeHash = (window.location.hash || '#/home/overview').replace(/^#\/?/, '');
    const parts = activeHash.split('/');
    const grp = parts[0] || 'home';
    const sub = parts[1] || 'overview';
    const metaKey = `${grp}/${sub}`;
    const pageTitle = document.getElementById('page-title');
    const pageSub = document.getElementById('page-subtitle');
    const pageBc = document.getElementById('page-breadcrumb');
    if (pageTitle && pageSub && window.PAGE_META && window.PAGE_META[metaKey]) {
      const enMeta = window.PAGE_META[metaKey];
      const zhMeta = PAGE_META_ZH[metaKey];
      if (!enMeta.hideHeader) {
        const tText = toZh && zhMeta ? zhMeta.title : enMeta.title;
        const sText = toZh && zhMeta ? zhMeta.sub : (enMeta.sub || '');
        pageTitle.textContent = tText;
        pageSub.textContent = sText;
        if (pageBc) {
          const homeLbl = toZh ? '首页' : 'Home';
          const grpLbl = toZh ? (GROUP_ZH[grp] || grp) : ((window.GROUP_LABELS && window.GROUP_LABELS[grp]) || grp);
          const defSub = (window.GROUP_DEFAULTS && window.GROUP_DEFAULTS[grp]) || sub;
          pageBc.innerHTML =
            `<a onclick="navigateTo('home','overview')">${homeLbl}</a>` +
            `<span class="breadcrumb-sep">›</span>` +
            `<a onclick="navigateTo('${grp}','${defSub}')">${grpLbl}</a>` +
            `<span class="breadcrumb-sep">›</span>` +
            `<span class="breadcrumb-current">${tText}</span>`;
        }
        document.title = toZh ? `${tText} — RustAtlas 小麦锈病抗性图谱` : `${enMeta.title} — RustAtlas`;
      } else {
        document.title = toZh
          ? 'RustAtlas — 小麦锈病抗性基因组学与分子育种平台'
          : 'RustAtlas — Wheat Rust Resistance Genomics & Molecular Breeding Portal';
      }
    }

    // 6. Placeholders
    Object.entries(PLACEHOLDER_ZH).forEach(([id, zhPh]) => {
      const inp = document.getElementById(id);
      if (!inp) return;
      if (inp.dataset.i18nPhEn === undefined) inp.dataset.i18nPhEn = inp.placeholder || '';
      inp.placeholder = toZh ? zhPh : inp.dataset.i18nPhEn;
    });

    // 7. Exact phrase pass across headings, labels, buttons, table headers, badges & footer
    const selector = [
      '.brand-sub',
      '.hero-kicker',
      '.hero-title',
      '.hero-desc',
      '.hero-search-btn',
      '.hero-quick-tags > span',
      '.hero-quick-tags .tag-pill',
      '.metric-label',
      '.metric-note',
      'h2',
      'h3',
      'h4',
      '.field-label',
      '.btn',
      '.sub-btn',
      '.badge',
      'th',
      '.phenotype-zoom-pill',
      '.footer-heading',
      '.footer-links a',
      '.footer-links button',
      '.footer-cite-btn',
      '.footer-bottom span',
      '.footer-bottom button',
      '#page-actions a',
      '#page-actions button',
      '#mobile-menu-btn',
    ].join(', ');

    document.querySelectorAll(selector).forEach((el) => translateElementExact(el, toZh));
  }

  window.setLanguage = function (lang) {
    applyLanguage(lang);
    if (typeof window.showToast === 'function') {
      window.showToast(lang === 'zh' ? '已切换为简体中文界面' : 'Switched to English interface');
    }
  };

  window.getCurrentLanguage = function () {
    return currentLang;
  };

  window.applyCurrentLanguage = function () {
    applyLanguage(currentLang);
  };

  document.addEventListener('DOMContentLoaded', () => {
    setTimeout(() => applyLanguage(currentLang), 0);
  });
})();
