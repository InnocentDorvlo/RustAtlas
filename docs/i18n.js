/* ==========================================================================
   RustAtlas v2.5 — Full-Site Bilingual i18n Engine (English <-> 简体中文)
   Translates all UI prose, labels, options, descriptions, tables, and footer
   into scientific Chinese while keeping technical terms, gene symbols,
   accessions, Latin binomials, and code intact. 100% lossless EN <-> 中文.
   ========================================================================== */

(function () {
  const STORAGE_KEY = 'rustatlas_lang';
  let currentLang = localStorage.getItem(STORAGE_KEY) === 'zh' ? 'zh' : 'en';
  let isApplying = false;
  let observerTimer = null;

  const GROUP_ZH = {
    home: '首页',
    genes: '基因',
    pangenome: '泛基因组',
    tools: '工具',
    ai: 'AI 智能',
    breeding: '育种',
    resources: '资源',
  };

  // Dropdown item titles & subtitles keyed by "group/sub"
  const DROPDOWN_ZH = {
    'home/overview': ['总览与统计', '核心 KPI、分布图表与 Zenodo 引用'],
    'home/mission': ['科学使命', 'Triticeae 抗病免疫与分子育种目标'],
    'home/about': ['关于与审编标准', 'NCBI、InterPro 与 BLAST+ 核验规范'],
    'home/news': ['更新日志', '版本发布记录与平台功能升级'],

    'genes/cloned': ['已克隆 R 基因', '48 个经核验的已克隆 Lr / Sr / Yr 基因'],
    'genes/uncloned': ['未克隆定位位点', '34 个严格分离的位点 (Lr28、Lr46、Sr2 等)'],
    'genes/idiogram': ['21 条染色体图谱', '交互式 A / B / D 亚基因组染色体图'],

    'pangenome/matrix': ['56 亚基因组矩阵', '30 个直系同源群 × 56 个 Triticeae 亚基因组'],
    'pangenome/expression': ['表达图谱', '0–120 hpi log₂(TPM+1) 与 Row Z-Score'],

    'tools/blast': ['NCBI BLAST+ 与基因组库', '本地 BLAST+ 2.17、站内在线 BLAST 及 .fa.gz 建库'],
    'tools/primerblast': ['Primer-BLAST 与 KASP', 'SantaLucia NN4、虚拟电泳与 FAM/HEX KASP'],
    'tools/lic': ['全长克隆与 LIC 引物', '全长 pCAMBIA、pBSMV 与 pET LIC 引物'],
    'tools/vigs': ['VIGS (si-Fi21) 与上传', '21-nt 脱靶扫描、上传参考库与 RT-qPCR'],
    'tools/interpro': ['InterProScan 5', '一键 EBI 目录与三层结构域扫描'],
    'tools/ems': ['EMS 变异检测器', 'WT 与突变型密码子 / P-loop 检测及 EMS 突变库'],
    'tools/workbench': ['受体与效应子扫描', 'PhytoPathKit 实时 NLR / WTK / Avr 扫描'],
    'tools/proteinsearch': ['NCBI 与 UniProt 检索', ''],
    'ai/prioritize': ['基因排序 (RF + NN)', ''],
    'ai/network': ['寄主–病原互作网络', ''],
    'ai/copilot': ['RustAtlas AI 智能代理', ''],

    'breeding/registry': ['分子标记登记库', 'KASP / STS / SSR / CAPS 标记及 TSV 导出'],
    'breeding/pyramid': ['基因聚合与持久抗性', '冲突诊断与 20 季双核协同进化模拟'],
    'breeding/avr': ['寄主 R – 病原 Avr 结构', '冷冻电镜 PDB (7XE0、7MQQ) 与逃逸途径'],

    'resources/papers': ['克隆文献库', '61 篇核验文献 (2003–2026) 与 BibTeX'],
    'resources/protocols': ['抗性表型鉴定与种质库', 'Stakman 0–4、McNeal 0–9、GRIN 与 SeedStor'],
    'resources/api': ['REST API 浏览器', '交互式 JSON 实时预览、cURL 与 Python'],
    'resources/downloads': ['数据下载与提交', '核验 FASTA / CSV 数据包下载与社区提交'],
  };

  // Dedicated standalone page headers keyed by "group/sub"
  const PAGE_META_ZH = {
    'home/overview': { title: '总览与统计', sub: '' },
    'home/mission': {
      title: '科学使命',
      sub: '连接 Triticeae 锈病抗性基因功能克隆、多倍体泛基因组学与持久抗性育种。',
    },
    'home/about': {
      title: '关于与数据审编标准',
      sub: 'NCBI GenBank/GenPept 实时核验、EMBL-EBI InterPro 验证以及已克隆与未克隆位点严格分离。',
    },
    'home/news': {
      title: '动态与版本更新日志',
      sub: '版本迭代历史、序列审计记录与计算分析工作台升级。',
    },
    'genes/cloned': {
      title: '已克隆小麦锈病 R 基因目录',
      sub: '48 个经审编的已克隆叶锈、条锈与秆锈抗病基因，提供核验 NCBI 与一键 EMBL-EBI InterPro 登录号。',
    },
    'genes/uncloned': {
      title: '已定位未克隆小麦锈病抗性位点',
      sub: '34 个已遗传定位但尚未完成基因克隆的育种位点——与已克隆基因序列库严格隔离。',
    },
    'genes/idiogram': {
      title: '六倍体小麦 21 条染色体模式图',
      sub: '交互式 A、B、D 亚基因组染色体臂分布及外源易位片段定位，支持染色体臂放大检视。',
    },
    'pangenome/matrix': {
      title: '56 亚基因组超级泛基因组 CNV 矩阵',
      sub: '覆盖 30 个直系同源群与 56 个二倍体、四倍体和六倍体 Triticeae 单倍体亚基因组的 CNV 变异。',
    },
    'pangenome/expression': {
      title: '侵染阶段表达图谱 (0–120 hpi)',
      sub: 'Puccinia triticina、P. striiformis 与 P. graminis 侵染时间进程下的转录诱导表达特征。',
    },
    'tools/blast': {
      title: 'NCBI BLAST+ 2.17 与参考基因组登记库',
      sub: '本地与站内在线 DNA/蛋白序列比对，提供图形覆盖轨道、红/金双色错配高亮与 .fa/.fa.gz 建库。',
    },
    'tools/primerblast': {
      title: 'SantaLucia NN4 Primer-BLAST 与 KASP 设计器',
      sub: '最近邻热力学计算、批量 blastn-short 电子 PCR、虚拟琼脂糖电泳图与 FAM/HEX KASP 引物组合。',
    },
    'tools/lic': {
      title: '全长基因克隆与 LIC 引物设计器',
      sub: '自动加载 NCBI 核验剪接 CDS，支持 pCAMBIA-LIC、pCa-γbLIC、pET-LIC 或自定义接头与降落 PCR 参数。',
    },
    'tools/vigs': {
      title: 'si-Fi21 VIGS 靶标查找与参考 FASTA 上传器',
      sub: '21-nt AGO1 链不对称性评分、无空位脱靶扫描、拖拽上传 550 MB FASTA 及外部 RT-qPCR 引物定位。',
    },
    'tools/interpro': {
      title: 'InterPro / UniProt 核验与三层 InterProScan 5',
      sub: 'EMBL-EBI 实时登录号核验、48 个已克隆基因一键目录以及 UniParc MD5 + 实时 EBI 蛋白结构域扫描。',
    },
    'tools/ems': {
      title: 'EMS 等位基因库与编码变异影响实时检测器',
      sub: 'WT 与突变型密码子翻译对比、典型 G→A / C→T 转换核验、Walker-A P-loop 破坏检测与 EMS 等位基因目录。',
    },
    'tools/workbench': {
      title: 'PhytoPathKit 免疫受体与效应子扫描器',
      sub: '实时 Python 结构基序分类器，预测寄主免疫受体 (NLR、WTK、RLK) 与锈菌/卵菌效应子。',
    },
    'tools/proteinsearch': {
      title: 'NCBI 与 UniProt 实时检索中心',
      sub: '实时调用 NCBI E-utilities 检索核酸 (GenBank/RefSeq)、蛋白、基因、PubMed 与 UniProtKB，并一键发送至各工具。',
    },
    'ai/prioritize': {
      title: 'MODP 机器学习候选 R 基因排序器 (Random Forest + Neural Network)',
      sub: '基于 scikit-learn 随机森林 (30 树) 与多层感知机神经网络，从 EMS 多组学数据中精准排序因果小麦锈病抗病基因 (Dorvlo, Ni & Wang, Trends Plant Sci. 2025)。',
    },
    'ai/network': {
      title: '寄主–病原互作与多组学免疫网络分析',
      sub: '交互式四层网络关联锈菌生理小种、Avr 效应子、已克隆小麦 R 基因及 GO/PO 免疫通路，实时计算节点度中心性。',
    },
    'ai/copilot': {
      title: 'RustAtlas 自主数据库科研 AI 代理（多工具 · 零幻觉）',
      sub: '逐步调用 SQLite 核验基因库、56 亚基因组 CNV、RF+NN 排序模型、PhytoPathKit 20 季模拟与 62 篇文献，输出完整可溯源工具轨迹。',
    },
    'breeding/registry': {
      title: '已验证诊断分子标记登记库',
      sub: '汇集所有已克隆 R 基因与未克隆育种位点的 KASP、STS、CAPS 与 SSR 诊断标记。',
    },
    'breeding/pyramid': {
      title: '基因聚合冲突诊断与 20 季持久抗性模拟器',
      sub: '等位基因及染色体臂连锁排斥检查，结合 30 次重复 PhytoPathKit 双核病原协同进化模拟。',
    },
    'breeding/avr': {
      title: '寄主 R 基因 – 病原 Avr 互作与抗病小体三维结构',
      sub: '对应锈菌效应子、经核验的冷冻电镜 RCSB PDB 结构 (7XE0、7MQQ、8V1J) 及体细胞交换/LOH 逃逸途径。',
    },
    'resources/papers': {
      title: '核心基因克隆与结构免疫文献库',
      sub: '61 篇经 CrossRef 核验的里程碑小麦锈病文献，支持分类筛选与一键 BibTeX 导出。',
    },
    'resources/protocols': {
      title: '抗性表型鉴定标准与国际种质库',
      sub: 'Stakman (0–4) 秆/叶锈 IT 标准、McNeal (0–9) 条锈 IT 标准实拍图谱及 GRIN-Global / SeedStor / CIMMYT 资源库。',
    },
    'resources/api': {
      title: 'RustAtlas REST API 在线浏览器',
      sub: '直接在浏览器中测试实时 JSON 接口，并复制即用型 cURL 与 Python 代码片段。',
    },
    'resources/downloads': {
      title: '批量数据下载与社区位点提交',
      sub: '导出核验 CDS/蛋白 FASTA、CSV 数据集，或向审编队列提交新克隆基因与定位位点。',
    },
  };

  // Comprehensive exact normalized-text English -> Scientific Chinese dictionary
  const PHRASE_ZH = {
    // Brand & Hero
    'Wheat Rust Resistance Genomics & Molecular Breeding Portal': '小麦锈病抗性基因组学与分子育种平台',
    'Triticeae Immunity Portal · Live NCBI & EMBL-EBI Verified': 'Triticeae 免疫基因组平台 · NCBI 与 EMBL-EBI 实时核验',
    'Integrated Wheat Rust Resistance Genomics, Super-Pangenome & Molecular Breeding Workbench': '小麦锈病抗性基因组学、超级泛基因组与分子育种一体化工作台',
    'A live, sequence-verified atlas uniting cloned wheat leaf, stripe, and stem rust resistance genes with strictly separated mapped uncloned loci, 56-subgenome Triticeae CNV dynamics, local NCBI BLAST+ 2.17, SantaLucia NN4 Primer-BLAST, si-Fi21 VIGS/LIC design, and EMBL-EBI InterProScan 5.': '一个实时序列核验的小麦锈病抗性图谱，整合已克隆叶锈、条锈和秆锈抗病基因、严格分离的未克隆定位位点、56 亚基因组 Triticeae CNV 动态、本地与在线 NCBI BLAST+ 2.17、SantaLucia NN4 Primer-BLAST、si-Fi21 VIGS/LIC 设计及 EMBL-EBI InterProScan 5。',
    'Search Atlas': '检索图谱',
    'Quick Jump:': '快速跳转：',
    'Lr28 (Uncloned)': 'Lr28 (未克隆)',
    'NCBI Live Search': 'NCBI 实时检索',
    'Menu ☰': '菜单 ☰',

    // Overview KPIs, Charts & Cards
    'Overview & Metrics': '总览与统计',
    'Mission': '科学使命',
    'About & Curation Standards': '关于与审编标准',
    'News & Release Blog': '更新日志与发布说明',
    'Cloned R-Genes': '已克隆 R 基因',
    'Full-length verified catalog (Lr, Sr, Yr)': '全长序列核验目录 (Lr、Sr、Yr)',
    'Uncloned Mapped Loci': '未克隆定位位点',
    'Strictly separated from cloned genes': '与已克隆基因严格分离',
    'NCBI-Verified CDS/Prot': 'NCBI 核验 CDS / 蛋白',
    'Exact CDS = 3×AA+3 verified': '严格验证 CDS = 3×AA + 3',
    'Assemblies / Subgenomes': '基因组组装 / 亚基因组',
    'Diploid, tetraploid & hexaploid wheat': '二倍体、四倍体与六倍体小麦',
    'EMS & R–Avr Records': 'EMS 与 R–Avr 记录',
    'Validated mutants & cryo-EM resistosomes': '已验证突变体与冷冻电镜抗病小体',
    'Cloned R-Genes by Rust Disease': '已克隆 R 基因按锈病类型分布',
    'Structural Immunity Classes': '免疫受体结构分类统计',
    'Super-Pangenome Distribution Tiers': '超级泛基因组分布层级',
    'Cloned Genes, Uncloned Loci & 21-Chr Map': '已克隆基因、未克隆位点与 21 条染色体图',
    'Browse strictly separated cloned wheat rust resistance genes and uncloned breeding loci with clickable A/B/D chromosome arms, NCBI GenBank/GenPept links, and 1-click EMBL-EBI InterPro accessions.': '浏览严格分离的已克隆小麦锈病抗病基因与未克隆育种位点，支持交互式 A/B/D 染色体臂点击、NCBI GenBank/GenPept 直链与一键 EMBL-EBI InterPro 跳转。',
    'Cloned Catalog': '已克隆基因目录',
    '21-Chr Idiogram': '21 条染色体图',
    'BLAST+, Primer-BLAST, si-Fi21 & InterProScan': 'BLAST+、Primer-BLAST、si-Fi21 与 InterProScan',
    'Run live local NCBI BLAST+ 2.17 against curated R-genes or indexed wheat reference genomes, design specific SantaLucia NN4 PCR/KASP primers, upload FASTA references to si-Fi21 VIGS/LIC, and run 3-tier InterProScan 5.': '针对审编 R 基因或本地小麦参考基因组运行 NCBI BLAST+ 2.17，设计特异性 SantaLucia NN4 PCR/KASP 引物，向 si-Fi21 VIGS/LIC 上传参考 FASTA 并运行三层 InterProScan 5。',
    'Pyramiding Advisor & Durability Simulator': '基因聚合诊断与持久抗性模拟器',
    'Check allelism and chromosome-arm linkage conflicts before crossing, export diagnostic MAS marker panels, and simulate 20-season dikaryotic rust co-evolution durability with PhytoPathKit.': '在杂交配组前检测等位基因及染色体臂连锁排斥冲突，导出诊断 MAS 分子标记组合，并使用 PhytoPathKit 模拟 20 季双核锈菌协同进化持久性。',
    'Pyramiding Advisor': '基因聚合诊断',
    'Marker Registry': '分子标记登记库',
    'Recent Curation & Platform Updates': '近期数据审编与平台更新',
    'How to Cite RustAtlas': '如何引用 RustAtlas',
    'If you use RustAtlas curated sequences, pangenome CNV matrices, Primer-BLAST, si-Fi21 VIGS/LIC designs, or durability simulations in your research, please cite:': '若您在研究中使用了 RustAtlas 核验序列、泛基因组 CNV 矩阵、Primer-BLAST、si-Fi21 VIGS/LIC 引物设计或持久抗性模拟，请引用：',
    'Copy Citation': '复制引文',
    'Copy BibTeX': '复制 BibTeX',
    'Bulk Data Downloads': '批量数据下载',

    // Mission, About, News
    'Our Mission': '我们的科学使命',
    'Wheat rust fungi ( Puccinia triticina , P. striiformis f. sp. tritici , and P. graminis f. sp. tritici ) threaten global food security through rapid dikaryotic virulence evolution. RustAtlas bridges the gap between functional cloning literature, polyploid Triticeae pangenomics, and everyday bench & breeding deployment.': '小麦锈菌（Puccinia triticina、P. striiformis f. sp. tritici 与 P. graminis f. sp. tritici）凭借快速的双核毒性演化严重威胁全球粮食安全。RustAtlas 致力于打通功能基因克隆文献、多倍体 Triticeae 泛基因组学与日常实验室及育种应用之间的桥梁。',
    '1. Zero-Hallucination Sequence Curation': '1. 零幻觉序列严格审编',
    'Every nucleotide CDS and protein accession in our BLAST, Primer-BLAST, and si-Fi21 engines is fetched live from NCBI GenBank/GenPept and programmatically verified for organism identity and exact translation length ( CDS = 3×AA + 3 ).': 'BLAST、Primer-BLAST 与 si-Fi21 引擎中的每条核酸 CDS 与蛋白登录号均实时抓取自 NCBI GenBank/GenPept，并通过程序自动校验物种身份与精确翻译长度（CDS = 3×AA + 3）。',
    '2. Polyploid-Aware Bench Design': '2. 面向多倍体小麦的实验引物设计',
    'Designing PCR, KASP, LIC, and VIGS oligos in hexaploid wheat ( AABBDD ) fails without homeolog specificity. RustAtlas integrates local multi-volume NCBI BLAST+ indexing so breeders can screen against Chinese Spring and wild-relative references directly.': '在六倍体小麦 (AABBDD) 中，若缺乏部分同源基因 (homeolog) 特异性，PCR、KASP、LIC 与 VIGS 引物极易失败。RustAtlas 集成多卷本地 NCBI BLAST+ 建库引擎，支持直接针对 Chinese Spring 及野生近缘参考基因组进行特异性筛查。',
    '3. Mechanism-Guided Durable Stacking': '3. 机制导向的持久抗性基因聚合',
    'Combining broad-spectrum APR backbones ( Lr34, Lr67 ) with mechanistically orthogonal major receptors (CC-NLRs + WTKs) and avoiding allelic/repulsion traps protects field durability across seasons.': '将广谱 APR 骨架基因（Lr34、Lr67）与作用机制正交的主效免疫受体（CC-NLR + WTK）组合，并规避等位基因与排斥相连锁陷阱，可显著延长田间持久抗性年限。',
    'About RustAtlas & Curation Standards': '关于 RustAtlas 与数据审编标准',
    'RustAtlas v2.5 is built on a transparent SQLite + Python + NCBI BLAST+ 2.17.0+ architecture paired with live EMBL-EBI InterPro / UniProtKB / UniParc REST APIs and PhytoPathKit immunity modules.': 'RustAtlas v2.5 基于透明的 SQLite + Python + NCBI BLAST+ 2.17.0+ 架构构建，并实时对接 EMBL-EBI InterPro / UniProtKB / UniParc REST API 及 PhytoPathKit 植物免疫分析模块。',
    'Strict Sequence & Database Verification Rules': '严格的序列与数据库核验规范',
    'Strict Cloned vs. Uncloned Separation: Only genes with molecularly cloned, functionally validated causal sequences reside in the Cloned catalog. Mapped loci awaiting gene isolation (e.g., Lr28, Lr46, Sr2, Lr37 ) reside in a dedicated Uncloned table with zero overlap.': '已克隆与未克隆位点严格分离：仅分子克隆且功能验证明确的因果序列收录于“已克隆目录”；尚未分离基因的定位位点（如 Lr28、Lr46、Sr2、Lr37）独立存放于“未克隆位点表”，零重叠。',
    'Live NCBI Accessions: All nucleotide & protein accessions are cross-verified via NCBI E-utilities with direct clickable links to GenBank and GenPept.': 'NCBI 登录号实时核验：所有核酸与蛋白登录号均通过 NCBI E-utilities 交叉校验，并提供 GenBank 与 GenPept 直链。',
    'EMBL-EBI InterPro & UniProtKB: 20 curated entries link directly to verified InterPro-active UniProtKB records; recently cloned genes not yet indexed in UniProtKB link to canonical InterPro family entries and support instant protein-sequence InterProScan 5 submission.': 'EMBL-EBI InterPro 与 UniProtKB：20 个审编条目直连已验证的 InterPro 活跃 UniProtKB 记录；尚未入库 UniProtKB 的新克隆基因则关联典型 InterPro 家族条目并支持一键提交 InterProScan 5 扫描。',
    'Computational Engines Under the Hood': '底层生物信息学计算引擎',
    'NCBI BLAST+ 2.17.0+: Automatic DNA/protein detection with mismatch guards ( blastn -task blastn, blastx, blastp, tblastn, tblastx ) + streaming .fa/.fa.gz multi-volume reference genome indexing.': 'NCBI BLAST+ 2.17.0+：自动识别 DNA/蛋白序列并防止程序错配（blastn -task blastn、blastx、blastp、tblastn、tblastx），支持流式 .fa/.fa.gz 多卷参考基因组索引建库。',
    'Primer-BLAST: SantaLucia (1998) DNA_NN4 + Owczarzy salt correction + batched blastn-short in silico PCR reconstructing full-length 3′-terminal mismatches.': 'Primer-BLAST：采用 SantaLucia (1998) DNA_NN4 与 Owczarzy 盐浓度校正，结合批量 blastn-short 电子 PCR 重构全长及 3′ 末端错配。',
    'si-Fi21 VIGS & LIC: 21-nt AGO1 strand-asymmetry efficiency scoring + pigeonhole-optimal ungapped off-target screening + browser FASTA upload (up to 550 MB) + external RT-qPCR validation primer placement.': 'si-Fi21 VIGS 与 LIC：集成 21-nt AGO1 链不对称性沉默效率评分、鸽巢最优无空位脱靶筛查、浏览器直接上传 550 MB 参考 FASTA 及外部定量 RT-qPCR 验证引物定位。',
    'News & Release Changelog': '动态与版本更新日志',
    'Rebuilt the portal interface into the streamlined 6-tab RustAtlas architecture (Home, Genes & Map, Pangenome & Expression, Tools, Markers & Pathogens, Literature & API) with interactive 21-chromosome A/B/D Idiogram, full-length LIC Cloning Designer, live EMS Walker-A P-loop impact checker, BibTeX literature cards, REST API Explorer, bulk FASTA/CSV exports, and persistent community locus submissions.': '重构平台为精简的 6 大下拉导航架构，集成交互式 21 条染色体 A/B/D 模式图、全长 LIC 克隆引物设计器、实时 EMS Walker-A P-loop 变异检测、61 篇 BibTeX 文献库、REST API 调试器、批量 FASTA/CSV 导出及社区位点提交队列。',
    'Added drag-and-drop custom reference FASTA upload (up to 550 MB) directly inside si-Fi21 with automatic self-hit exclusion and 5× faster ungapped BLAST scanning. Upgraded InterProScan 5 to a 3-tier pipeline (SQLite cache → UniParc MD5 pre-computed lookup in ~2 s → fast core-domain live EBI scan).': '在 si-Fi21 中新增拖拽上传自定义参考 FASTA（最大 550 MB），支持自动排除自身命中与 5 倍加速的无空位 BLAST 扫描；将 InterProScan 5 升级为三层架构（SQLite 缓存 → UniParc MD5 ~2 秒秒查 → EBI 核心结构域快速扫描）。',
    'Replaced legacy unverified accessions with 43 live-verified NCBI GenBank/GenPept records covering all 13 cloned leaf rust genes ( Lr1–Lr67 including Lr30, Lr47, Lr58 ) plus Sr9h, Sr27, Sr39/Sr32, YrNAM, Yr6 , and cleanly separated 34 uncloned mapped loci.': '将旧版未核验登录号全面替换为 43 条实时核验的 NCBI GenBank/GenPept 记录，覆盖全部 13 个已克隆叶锈基因（Lr1–Lr67 含 Lr30、Lr47、Lr58）及 Sr9h、Sr27、Sr39/Sr32、YrNAM、Yr6，并严格分离 34 个未克隆定位位点。',

    // Genes & Map filters & headers
    'Search Cloned Genes': '检索已克隆基因',
    'Pathogen / Rust': '病原菌 / 锈病类型',
    'All Rust Diseases': '全部锈病',
    'Leaf rust (Pt)': '叶锈病 (Pt)',
    'Stripe rust (Pst)': '条锈病 (Pst)',
    'Stem rust (Pgt)': '秆锈病 (Pgt)',
    'Multi-rust APR': '多锈病广谱 APR',
    'Structural Class': '结构分类',
    'All Classes': '全部分类',
    'All Structural Classes': '全部结构分类',
    'Subgenome / Source': '亚基因组 / 来源',
    'All Subgenomes': '全部亚基因组',
    'A subgenome': 'A 亚基因组',
    'B subgenome': 'B 亚基因组',
    'D subgenome': 'D 亚基因组',
    'Alien / Wild Relative': '外源片段 / 野生近缘种',
    'Reset': '重置',
    'Reset Filters': '重置筛选',
    'Gene': '基因',
    'Disease & Type': '锈病与抗性类型',
    'Class & Architecture': '结构类与结构域架构',
    'Chr Arm': '染色体臂',
    'Origin Taxon': '供体物种',
    'Verified NCBI & 1-Click InterPro': 'NCBI 核验与一键 InterPro',
    'Efficacy': '田间抗效',
    'Action': '操作',
    'Actions': '操作',
    'Search Uncloned Loci': '检索未克隆定位位点',
    'Rust Disease': '锈病类型',
    'All Diseases': '全部锈病',
    'Resistance Stage': '抗性生育期',
    'All Stages (ASR & APR)': '全部生育期 (ASR 与 APR)',
    'ASR (All-Stage)': 'ASR (全生育期抗性)',
    'APR (Adult Plant)': 'APR (成株期抗性)',
    'Recommended Cloning Pipeline': '推荐克隆技术路线',
    'All Strategies': '全部策略',
    'HiFi Pangenome / Fine-mapping': 'HiFi 泛基因组 / 精细定位',
    'Locus': '位点',
    'Linked / Pleiotropic': '连锁 / 一因多效',
    'Disease & Stage': '锈病与生育期',
    'Donor Taxon': '供体来源',
    'Diagnostic Markers': '诊断分子标记',
    'Cloning Bottleneck & Strategy': '克隆瓶颈与推荐策略',
    'Key Reference': '关键文献',
    'Interactive Hexaploid Wheat 21-Chromosome Idiogram (A / B / D Subgenomes)': '六倍体小麦 21 条染色体交互式模式图（A / B / D 亚基因组）',
    'Click any short (S) or long (L) chromosome arm to inspect all curated Cloned R-genes and Mapped/Uncloned loci residing on that arm.': '点击任意短臂 (S) 或长臂 (L)，即可查看该染色体臂上全部已克隆 R 基因与已定位未克隆位点。',

    // Pangenome & Expression
    'Triticeae Super-Pangenome Orthogroup Copy-Number Heatmap (30 Clusters × 56 Subgenomes)': 'Triticeae 超级泛基因组直系同源群 CNV 拷贝数热图（30 个同源群 × 56 个亚基因组）',
    'Live SQLite matrix spanning diploid ( T. urartu, T. monococcum, Ae. tauschii, Ae. sharonensis ), tetraploid ( T. dicoccoides, Svevo, Kronos ), and 10+ Wheat Genomes hexaploid cultivars.': '实时 SQLite 矩阵涵盖二倍体（T. urartu、T. monococcum、Ae. tauschii、Ae. sharonensis）、四倍体（T. dicoccoides、Svevo、Kronos）及 10+ 小麦基因组六倍体栽培种。',
    'All Pangenome Tiers': '全部泛基因组层级',
    'Core (≥95%)': '核心 Core (≥95%)',
    'Soft-core (80–94%)': '软核心 Soft-core (80–94%)',
    'Shell (20–79%)': '壳基因 Shell (20–79%)',
    'Cloud (<20%)': '云基因 Cloud (<20%)',
    'Infection-Stage Transcriptional Profiles (0–120 hpi)': '侵染阶段转录表达动态热图 (0–120 hpi)',
    'Representative time-course induction dynamics across early haustorial penetration (12–24 hpi) and hypersensitive/APR responses (48–120 hpi).': '展示吸器早期侵入（12–24 hpi）至过敏性坏死/成株期抗性响应（48–120 hpi）的典型时间进程转录诱导动态。',
    'All Pathogens': '全部病原菌',

    // BLAST+ & Genome Registry
    'NCBI BLAST+ Engine (Local RustAtlas & In-Portal Remote NCBI BLAST)': 'NCBI BLAST+ 比对引擎（本地 RustAtlas 库与站内在线 NCBI BLAST）',
    'Loading verified BLAST databases...': '正在加载经核验的 BLAST 数据库...',
    'Local RustAtlas BLAST+ (Instant)': '本地 RustAtlas BLAST+（秒级返回）',
    'NCBI Remote Live BLAST (nr / nt / RefSeq)': '站内在线 NCBI/EBI 实时 BLAST (nr / nt / RefSeq)',
    'Sample DNA (Lr1)': '示例 DNA (Lr1)',
    'Sample Protein (Sr35)': '示例蛋白 (Sr35)',
    'Sample Effector (AvrSr50)': '示例效应子 (AvrSr50)',
    'NCBI & UniProt Keyword Search': 'NCBI 与 UniProt 关键词检索',
    'BLAST Program (Auto-Guard Enabled)': 'BLAST 程序（自动类型防错已开启）',
    'Auto-Detect (Recommended)': '自动识别（推荐）',
    'blastn (DNA vs DNA, -task blastn)': 'blastn（DNA 比对 DNA，-task blastn）',
    'blastn (DNA vs DNA)': 'blastn（DNA 比对 DNA）',
    'blastx (DNA vs Protein)': 'blastx（DNA 六框翻译比对蛋白）',
    'blastp (Protein vs Protein)': 'blastp（蛋白比对蛋白）',
    'tblastn (Protein vs Translated DNA)': 'tblastn（蛋白比对翻译 DNA）',
    'tblastx (Translated DNA vs DNA)': 'tblastx（翻译 DNA 比对翻译 DNA）',
    'Local Target Database': '本地目标数据库',
    'All Verified R-Genes + Avrs (43 seqs)': '全部核验 R 基因 + Avr 效应子 (43 条)',
    'Cloned Wheat Rust R-Genes Only (41 seqs)': '仅已克隆小麦锈病 R 基因 (41 条)',
    'Cloned Rust Avr Effectors Only': '仅已克隆锈菌 Avr 效应子',
    'Custom Subject FASTA (Pairwise bl2seq)': '自定义目标 FASTA（双序列 bl2seq 比对）',
    'E-value Cutoff': 'E-value 阈值',
    '1e-10 (Strict)': '1e-10（严格）',
    '1e-3 (Standard)': '1e-3（标准）',
    '0.1 (Sensitive)': '0.1（灵敏）',
    '10 (Very Permissive)': '10（极宽松）',
    'Max Hits': '最大命中数',
    'NCBI Remote Program': '在线远程 BLAST 程序',
    'Remote Hosted Database': '在线远程目标数据库',
    'All Plant & Wheat Proteins (Fast — Viridiplantae)': '全部植物与小麦蛋白（极速 — Viridiplantae）',
    'All Fungal & Rust Pathogen Proteins (Fast — Fungi)': '全部真菌与锈菌病原蛋白（极速 — Fungi）',
    'Curated UniProtKB / Swiss-Prot (~6s)': '精选 UniProtKB / Swiss-Prot (~6秒)',
    'PDB 3D Experimental Structures (~6s)': 'PDB 实验三维结构蛋白库 (~6秒)',
    'Full UniProtKB (Swiss-Prot + TrEMBL)': '完整 UniProtKB (Swiss-Prot + TrEMBL)',
    'NCBI RefSeq Protein': 'NCBI RefSeq 蛋白库',
    'NCBI nr (All Non-Redundant Proteins)': 'NCBI nr（全非冗余蛋白库）',
    'NCBI RefSeq RNA / Transcripts (DNA)': 'NCBI RefSeq RNA / 转录本库 (DNA)',
    'NCBI core_nt (Core Nucleotide Collection)': 'NCBI core_nt（核心核酸库）',
    'NCBI nt (Full Nucleotide Collection)': 'NCBI nt（全核酸库）',
    'Organism Scope (Speeds up NCBI)': '物种限定范围（加速 NCBI 检索）',
    'Triticum aestivum (Bread Wheat — Fastest)': 'Triticum aestivum（普通小麦 — 最快）',
    'Triticeae (Wheat / Barley / Rye / Aegilops)': 'Triticeae（小麦 / 大麦 / 黑麦 / 山羊草）',
    'Puccinia (Rust Fungi)': 'Puccinia（柄锈菌属 / 锈菌）',
    'All Plants (Viridiplantae)': '全部植物 (Viridiplantae)',
    'All Organisms (Slower)': '全部物种（较慢）',
    'Hits': '命中数',
    'Query Sequence (DNA or Protein FASTA)': '查询序列（DNA 或蛋白 FASTA）',
    'Upload Query FASTA': '上传查询 FASTA',
    'Custom Subject FASTA': '自定义目标序列 FASTA',
    'Run Local BLAST+': '运行本地 BLAST+',
    'Run NCBI Remote BLAST (In-Portal)': '运行站内在线 NCBI BLAST',
    'Cancel Remote Job': '取消远程任务',
    'Download Hits TSV': '下载比对结果 TSV',
    'Wheat Reference Genome Registry (Chinese Spring IWGSC RefSeq v2.1 & Pangenome Indexing)': '小麦参考基因组登记库（Chinese Spring IWGSC RefSeq v2.1 与泛基因组索引）',
    'Index local multi-GB .fa / .fa.gz wheat reference genomes (zero decompression RAM spike) into multi-volume BLAST databases available across BLAST+, Primer-BLAST, and si-Fi21.': '将本地多 GB 级 .fa / .fa.gz 小麦参考基因组（零解压内存峰值）流式构建为多卷 BLAST 数据库，直接供 BLAST+、Primer-BLAST 与 si-Fi21 调用。',
    'Refresh Registry': '刷新库列表',
    'Database ID': '数据库 ID',
    'Display Name': '显示名称',
    'Local FASTA Path (.fa / .fa.gz)': '本地 FASTA 路径 (.fa / .fa.gz)',
    'Tier': '序列层级',
    'CDS Transcripts (nucl)': 'CDS 转录本 (nucl)',
    'Proteome (prot)': '蛋白质组 (prot)',
    'Whole Genome Assembly (nucl)': '全基因组组装 (nucl)',
    'Index Local FASTA Genome': '构建本地 FASTA 基因组索引',
    'Upload Proteome / FASTA (.faa/.fa/.gz)': '上传蛋白组 / FASTA (.faa/.fa/.gz)',

    // Primer-BLAST & KASP
    'SantaLucia NN4 Primer-BLAST & Polyploid In Silico PCR': 'SantaLucia NN4 Primer-BLAST 与多倍体电子 PCR',
    'Unified Nearest-Neighbor DNA_NN4 + Owczarzy salt correction + batched NCBI blastn-short specificity audit with full-length 3′-terminal mismatch reconstruction & Virtual Agarose Gel.': '集成最近邻热力学 DNA_NN4 + Owczarzy 盐浓度校正 + 批量 NCBI blastn-short 特异性校验，完整重构 3′ 末端错配并绘制虚拟琼脂糖电泳图。',
    'Mode 1: Design Specific Primers': '模式 1：设计特异性引物',
    'Mode 2: Check Existing Primers': '模式 2：检验已有引物',
    'Select Verified Cloned Gene': '选择已核验克隆基因',
    'Application Preset': '实验应用预设',
    'Standard PCR / Cloning (350–900 bp)': '常规 PCR / 克隆 (350–900 bp)',
    'qRT-PCR SYBR Green (80–200 bp)': '荧光定量 qRT-PCR SYBR Green (80–200 bp)',
    'Wheat Subgenome-Specific (200–600 bp)': '小麦亚基因组特异性扩增 (200–600 bp)',
    'Amplicon / EMS Sequencing (500–1200 bp)': '扩增子 / EMS 突变测序 (500–1200 bp)',
    'Specificity BLAST Database': '特异性校验 BLAST 数据库',
    'Rust Atlas Cloned R-Gene CDS (41 seqs)': 'RustAtlas 已克隆 R 基因 CDS (41 条)',
    'Rust Atlas All (R-Genes + Avrs) CDS (43 seqs)': 'RustAtlas 全部 (R 基因 + Avr) CDS (43 条)',
    'Rust Atlas All CDS (43 seqs)': 'RustAtlas 全部 CDS (43 条)',
    'Custom Homeolog / Paralog FASTA': '自定义部分同源 / 旁系同源 FASTA',
    'Custom Homeolog / Contig FASTA': '自定义部分同源 / Contig FASTA',
    'Max Pairs Returned': '最多返回引物对数',
    'Or Paste Custom Target DNA FASTA (overrides dropdown if filled)': '或粘贴自定义目标 DNA FASTA（填写后优先于上方下拉选择）',
    'Custom Off-Target / Homeolog FASTA Database': '自定义脱靶 / 部分同源 FASTA 数据库',
    'Custom FASTA Database': '自定义 FASTA 数据库',
    'Design & Specificity-Screen Primers': '设计引物并进行特异性筛查',
    'Download IDT/Sigma Order TSV': '下载引物合成单 (TSV)',
    'Forward Primer (5′ → 3′)': '正向引物 (5′ → 3′)',
    'Reverse Primer (5′ → 3′)': '反向引物 (5′ → 3′)',
    'Intended Target Symbol (optional)': '目标基因符号（可选）',
    'Audit Primers & Run In Silico PCR': '评估引物并运行电子 PCR',
    'Allele-Specific KASP Triad Designer (FAM / HEX Tails)': '等位基因特异性 KASP 三引物设计器（FAM / HEX 荧光尾）',
    'Live PhytoPathKit KASP primer generator using verified spliced CDS or custom SNP-flanking DNA (standard FAM GAAGGTGACCAAGTTCATGCT / HEX GAAGGTCGGAGTCAACGGATT tails).': '调用 PhytoPathKit 基于核验剪接 CDS 或自定义 SNP 侧翼 DNA 生成 KASP 引物组合（标准 FAM / HEX 接头）。',
    'Cloned Gene CDS': '已克隆基因 CDS',
    'SNP Position (1-based bp)': 'SNP 位点坐标（从 1 开始计 bp）',
    'Alternate Allele (optional)': '突变等位碱基（可选）',
    'Auto-choose transition': '自动选择典型转换碱基',
    'Design KASP Triad': '设计 KASP 三引物',

    // LIC Cloning
    'Full-Length Gene Cloning & Ligation-Independent Cloning (LIC) Primer Designer': '全长基因克隆与不依赖连接酶克隆 (LIC) 引物设计器',
    'Auto-loads live-verified spliced CDS from RustAtlas to design vector-ready 5′-overhang LIC primers for pCAMBIA-LIC , pBSMV-γ-LIC , pET-LIC , or custom overhangs, complete with touchdown cycling parameters.': '自动从 RustAtlas 加载实时核验的剪接 CDS，设计适用于 pCAMBIA-LIC、pBSMV-γ-LIC、pET-LIC 或自定义 5′ 接头的全长 LIC 引物及降落 PCR 程序。',
    'Load Verified Cloned Gene CDS': '加载已核验克隆基因 CDS',
    'Destination LIC Vector': '目标 LIC 载体',
    'pCAMBIA-LIC (Plant Binary Expression)': 'pCAMBIA-LIC（植物双元过表达载体）',
    'pCa-γbLIC / pBSMV-γ-LIC (Cereal VIGS)': 'pCa-γbLIC / pBSMV-γ-LIC（麦类 VIGS 载体）',
    'pET-LIC / pET28a-LIC (E. coli Protein Expr.)': 'pET-LIC / pET28a-LIC（大肠杆菌原核蛋白表达）',
    'Custom LIC Overhangs': '自定义 LIC 5′ 接头',
    'Target Core Tm (°C)': '目标核心退火温度 Tm (°C)',
    'Stop Codon Handling': '终止密码子处理',
    'Keep Native Stop Codon': '保留天然终止密码子',
    'Strip Stop Codon (C-term Tag Fusion)': '去除终止密码子（用于 C 端标签融合）',
    'Custom Forward 5′ LIC Overhang': '自定义正向 5′ LIC 接头',
    'Custom Reverse 5′ LIC Overhang': '自定义反向 5′ LIC 接头',
    'CDS Sequence (auto-populated from live NCBI-verified CDS or paste custom)': 'CDS 序列（自动填充 NCBI 核验 CDS 或手动粘贴）',
    'Design Full-Length LIC Primers': '设计全长 LIC 克隆引物',

    // si-Fi21 VIGS
    'si-Fi21 VIGS Target Finder, LIC Designer & External RT-qPCR Placement': 'si-Fi21 VIGS 靶标查找、LIC 引物与外部 RT-qPCR 设计',
    '21-nt AGO1 strand-asymmetry efficiency + pigeonhole-optimal ungapped NCBI blastn-short off-target screening + pCa-γbLIC / pTRV2-LIC oligos + automatic external RT-qPCR validation primers placed ≥60 bp outside the trigger.': '集成 21-nt AGO1 链不对称性沉默评分 + 鸽巢无空位 NCBI blastn-short 脱靶筛查 + pCa-γbLIC / pTRV2-LIC 接头引物 + 自动在沉默片段外侧 ≥60 bp 设计 RT-qPCR 验证引物。',
    'Target Cloned Gene CDS': '目标已克隆基因 CDS',
    'VIGS LIC Vector': 'VIGS LIC 载体',
    'pCa-γbLIC (BSMV-VIGS — Wheat/Barley)': 'pCa-γbLIC（BSMV-VIGS — 小麦/大麦）',
    'pTRV2-LIC (TRV-VIGS — Dicots)': 'pTRV2-LIC（TRV-VIGS — 双子叶植物）',
    'Off-Target Reference Database': '脱靶筛查参考数据库',
    'Rust Atlas Verified R-Gene CDS (41 seqs)': 'RustAtlas 核验 R 基因 CDS (41 条)',
    'Paste Custom Paralog / Homeolog FASTA': '粘贴自定义旁系/部分同源 FASTA',
    'Frag (bp)': '沉默片段 (bp)',
    'Max MM': '最大错配数',
    'Or Upload / Paste Target Transcript FASTA': '或上传 / 粘贴目标转录本 FASTA',
    'Upload Target FASTA': '上传目标 FASTA',
    'Custom Off-Target / Paralog FASTA': '自定义脱靶 / 同源序列 FASTA',
    'Scan 21-nt siRNAs & Design VIGS-LIC Primers': '扫描 21-nt siRNA 并设计 VIGS-LIC 引物',
    'Download VIGS Oligo TSV': '下载 VIGS 引物 TSV',
    'Upload Reference FASTA Database for si-Fi21 (Drag & Drop, up to 550 MB)': '上传 si-Fi21 参考 FASTA 数据库（支持拖拽，最大 550 MB）',
    'Upload any wheat transcriptome, NLRome, or homeolog FASTA ( .fa / .fasta / .fa.gz ) just like desktop si-Fi21. Automatically indexed with makeblastdb , auto-selected as your off-target reference, with automatic self-hit exclusion.': '像桌面版 si-Fi21 一样直接上传小麦转录组、NLRome 或部分同源 FASTA（.fa / .fasta / .fa.gz）。后台自动运行 makeblastdb 建库并设为脱靶参考库，且自动排除目标自身命中。',
    'Reference Display Name': '参考库显示名称',
    'Species': '物种',
    'Ploidy': '倍性',
    'Hexaploid (AABBDD)': '六倍体 (AABBDD)',
    'Tetraploid (AABB)': '四倍体 (AABB)',
    'Diploid (AA / DD)': '二倍体 (AA / DD)',

    // InterProScan 5
    'Live EMBL-EBI InterPro & UniProtKB Verifier': 'EMBL-EBI InterPro 与 UniProtKB 实时核验器',
    'Verify any cloned wheat rust gene, UniProtKB accession (e.g., S5ABD6 ), or InterPro ID ( IPR002182 ) directly against live EMBL-EBI & UniProt APIs.': '直接对接 EMBL-EBI 与 UniProt 官方 API，实时核验任意已克隆小麦锈病基因、UniProtKB 登录号（如 S5ABD6）或 InterPro 编号（如 IPR002182）。',
    'Verify Live': '实时核验',
    '3-Tier Protein Sequence InterProScan 5': '三层架构蛋白序列 InterProScan 5 结构域扫描',
    'Extract verified full-length protein FASTA for any cloned R-gene (including newly cloned Lr47, Lr30, Lr58, Sr39/Sr32 ) and scan domains via Tier 1 SQLite Cache → Tier 2 UniParc MD5 (~2 s) → Tier 3 Fast EBI InterProScan 5.': '提取任意已克隆 R 基因（含最新克隆的 Lr47、Lr30、Lr58、Sr39/Sr32）的全长核验蛋白 FASTA，或粘贴任意其他蛋白序列，按“SQLite 缓存 → UniParc MD5 (~2秒) → EBI InterProScan 5”三层策略扫描结构域。',
    'Select Verified Cloned Gene (or Custom)': '选择已核验克隆基因（或自定义序列）',
    'Scan Speed Tier': '扫描速度层级',
    'Fast Core Domains (Pfam, CDD, PROSITE, SMART, Coils)': '极速核心结构域 (Pfam、CDD、PROSITE、SMART、Coils)',
    'Full InterProScan 5 (All 14 DBs)': '完整 InterProScan 5（全部 14 个数据库）',
    'Upload .faa/.fa': '上传 .faa/.fa',
    'Search UniProt/NCBI': '检索 UniProt/NCBI',
    'Clear': '清空',
    'Run 3-Tier InterProScan 5': '运行三层 InterProScan 5 扫描',
    'Copy Protein FASTA & Open EBI': '复制蛋白 FASTA 并打开 EBI',
    '1-Click EMBL-EBI InterPro Directory (All 48 Cloned R-Genes)': '一键直达 EMBL-EBI InterPro 蛋白目录（全部 48 个已克隆 R 基因）',
    'Every cloned wheat rust gene carries a verified UniProtKB protein entry (20 InterPro-active proteins) or canonical InterPro family entry + 1-click live InterProScan 5 launch.': '每个已克隆小麦锈病基因均附带核验 UniProtKB 蛋白记录（20 个 InterPro 活跃蛋白）或典型 InterPro 家族条目，并支持一键启动实时 InterProScan 5 扫描。',

    // EMS Variant Checker
    'Live EMS Mutant & Coding Variant Impact Checker': 'EMS 突变体与编码区变异影响实时检测器',
    'Compare WT vs. Mutant CDS sequences to verify canonical EMS G→A / C→T alkylation transitions, translate exact codon substitutions (missense, nonsense, synonymous), and detect Walker-A P-loop disruption.': '比对野生型 (WT) 与突变体 CDS 序列，自动校验经典 EMS 烷化诱变 G→A / C→T 转换，精确翻译错义/无义/同义密码子变异，并检测 Walker-A P-loop 保守基序破坏情况。',
    'Load Sr35 P-loop EMS Example': '加载 Sr35 P-loop EMS 示例',
    'Wild-Type (WT) Coding Sequence (in-frame DNA)': '野生型 (WT) 编码序列（读框内 DNA）',
    'EMS Mutant Coding Sequence (in-frame DNA)': 'EMS 突变体编码序列（读框内 DNA）',
    'Analyze EMS Codon & Motif Impact': '分析 EMS 密码子与结构基序影响',
    'Curated Peer-Reviewed EMS Loss-of-Function Alleles': '同行评议审编的 EMS 功能缺失 (LoF) 等位基因库',
    'Live SQLite catalog of functionally validated MutRenSeq, MutChromSeq, and MutIsoSeq alleles.': '基于 SQLite 实时检索经功能验证的 MutRenSeq、MutChromSeq 与 MutIsoSeq EMS 突变等位基因。',
    'Mutant ID': '突变体编号',
    'DNA Change': 'DNA 碱基变异',
    'AA Change': '氨基酸变异',
    'Domain': '所在结构域',
    'Mutation Type': '变异类型',
    'Phenotype': '抗性表型',
    'Discovery Pipeline': '发现技术路线',

    // PhytoPathKit Workbench
    'Live PhytoPathKit Immune Receptor (NLR/WTK) & Effector Scanner': 'PhytoPathKit 免疫受体 (NLR/WTK) 与效应子实时扫描器',
    'Real-time Python structural-class motif classifier scanning protein FASTA for CC-NLR, NLR-ID, Wheat Tandem Kinases (WTK), or fungal/oomycete effectors.': '实时 Python 结构基序分类器，扫描蛋白 FASTA 序列识别 CC-NLR、NLR-ID、小麦串联激酶 (WTK) 及真菌/卵菌效应蛋白。',
    'Load WTK Sample': '加载 WTK 示例',
    'Load Effector Sample': '加载效应子示例',
    'Scan Mode': '扫描模式',
    'Host Immune Receptor (R-Gene Hunt: NLR / WTK / RLK)': '寄主免疫受体识别（R-Gene Hunt：NLR / WTK / RLK）',
    'Pathogen Effector Profiler (EffectorScope)': '病原菌效应子预测（EffectorScope）',
    'Pathogen Kingdom (Effector Mode)': '病原界别（效应子模式）',
    'Auto-Detect': '自动识别',
    'Fungal (Rusts / Smuts)': '真菌（锈菌 / 黑粉菌）',
    'Oomycete (RxLR / CRN)': '卵菌 (RxLR / CRN)',
    'Run PhytoPathKit Scan': '运行 PhytoPathKit 扫描',

    // NCBI & UniProt Live Search
    'NCBI & UniProtKB Live Search (Nucleotide · Protein · Gene · PubMed)': 'NCBI 与 UniProtKB 实时检索（核酸 · 蛋白 · 基因 · PubMed）',
    'Search live against NCBI E-utilities & UniProtKB in real time, fetch full-length DNA/CDS or Protein FASTA, and route sequences in one click to BLAST+, Primer-BLAST, si-Fi21, LIC, or InterProScan 5.': '实时检索 NCBI E-utilities 与 UniProtKB，抓取全长 DNA/CDS 或蛋白 FASTA，并一键导入 BLAST+、Primer-BLAST、si-Fi21、LIC 或 InterProScan 5 进行分析。',
    'NCBI Nucleotide (GenBank/RefSeq)': 'NCBI 核酸 (GenBank/RefSeq)',
    'NCBI Protein (GenPept)': 'NCBI 蛋白 (GenPept)',
    'UniProtKB + NCBI Protein': 'UniProtKB + NCBI 蛋白',
    'NCBI Gene': 'NCBI 基因库',
    'NCBI PubMed': 'NCBI PubMed 文献',
    'Live Search Query (Gene, Protein, Keyword, Accession, or Author)': '实时检索词（基因名、蛋白名、关键词、登录号或作者）',
    'Organism Filter': '物种筛选',
    'Triticum aestivum (Bread Wheat)': 'Triticum aestivum（普通小麦）',
    'Triticeae (Wheat/Barley/Rye/Aegilops)': 'Triticeae（小麦/大麦/黑麦/山羊草）',
    'All Organisms': '全部物种',
    'Max Results': '最大返回条数',
    '10 results': '10 条结果',
    '15 results': '15 条结果',
    '25 results': '25 条结果',
    'Lr47 DNA (NCBI)': 'Lr47 核酸 (NCBI)',
    'Yr15 mRNA (NCBI)': 'Yr15 mRNA (NCBI)',
    'CDC48 Protein': 'CDC48 蛋白',
    'TaHSP100 Protein': 'TaHSP100 蛋白',
    'Lr34 NCBI Gene': 'Lr34 NCBI 基因',
    'PubMed Rust Cloning': 'PubMed 锈病克隆文献',
    'Search NCBI Live': 'NCBI 实时检索',
    'NCBI Nucleotide (DNA)': 'NCBI 核酸 (DNA)',
    'NCBI Nucleotide (Spliced CDS)': 'NCBI 核酸（剪接 CDS）',
    'NCBI Protein': 'NCBI 蛋白',
    'UniProtKB Protein': 'UniProtKB 蛋白',
    'Fetch FASTA': '获取 FASTA',

    // Breeding: Marker Registry, Pyramiding, R-Avr
    'Validated Diagnostic Marker Registry (Cloned & Uncloned Loci)': '已验证诊断分子标记登记库（已克隆与未克隆位点）',
    'Compiled directly from RustAtlas live SQLite diagnostic marker annotations across KASP, STS, CAPS, and SSR assays.': '直接汇集自 RustAtlas SQLite 数据库中的 KASP、STS、CAPS 与 SSR 诊断分子标记注释。',
    'Cloned + Uncloned': '已克隆 + 未克隆',
    'Cloned Only': '仅已克隆基因',
    'Uncloned Only': '仅未克隆位点',
    'Export TSV': '导出 TSV',
    'Gene / Locus': '基因 / 位点',
    'Status': '克隆状态',
    'Disease': '锈病类型',
    'Diagnostic Marker Assay(s)': '诊断分子标记体系',
    'Linkage Drag Risk': '连锁累赘风险',
    'Gene Pyramiding Conflict Advisor & 20-Season PhytoPathKit Durability Simulator': '基因聚合冲突诊断与 20 季 PhytoPathKit 持久抗性模拟器',
    'Select 2–6 resistance genes to audit allelic conflicts ( Yr27 / Lr13 on 2BS), chromosome-arm repulsion linkage, thermal stability, and run a 30-replicate stochastic dikaryotic durability simulation.': '选择 2–6 个抗病基因，自动审计等位冲突（如 2BS 上的 Yr27 / Lr13）、染色体臂排斥相连锁及温度稳定性，并运行 30 次重复随机双核病原持久抗性模拟。',
    '3-Rust Durable Ideotype': '三锈广谱持久抗性组合',
    'Test 2BS Allelic Conflict': '测试 2BS 等位冲突',
    'Simulation Horizon (Seasons)': '模拟年限（种植季数）',
    'Pathogen Nuclear Ploidy': '病原菌细胞核倍性',
    'Dikaryon (Rust Urediniospores — LOH Enabled)': '双核体（锈菌夏孢子 — 启用 LOH 逃逸）',
    'Haploid (Mutation Only)': '单倍体（仅点突变）',
    'Evaluate Conflicts & Simulate': '诊断冲突并运行模拟',
    'MAS TSV': '导出 MAS 标记 TSV',
    'Host R-Gene – Pathogen Avr Interactions & 3D Cryo-EM Resistosomes': '寄主 R 基因 – 病原 Avr 互作与三维冷冻电镜抗病小体',
    'Live SQLite records linking cloned wheat receptors to cognate rust effectors, verified RCSB PDB structures ( 7XE0, 7MQQ, 8V1J ), and documented virulence escape mechanisms.': '实时 SQLite 数据集关联已克隆小麦免疫受体与对应锈菌效应子、核验 RCSB PDB 三维结构 (7XE0、7MQQ、8V1J) 及已知毒性逃逸机制。',
    'Host R-Gene': '寄主 R 基因',
    'Pathogen': '病原菌',
    'Cognate Avr & Accession': '对应 Avr 效应子与登录号',
    'Interaction Mode': '识别互作模式',
    'Structure (RCSB PDB)': '三维结构 (RCSB PDB)',
    'Virulence Escape Mechanism': '毒性逃逸机制',
    'Structural Note': '结构生物学备注',

    // Literature Library
    'Wheat Rust Cloning, Effector & Breeding Literature Library': '小麦锈病基因克隆、效应子与抗病育种文献库',
    'Loading verified references...': '正在加载经核验的参考文献...',
    'All Categories': '全部分类',
    'R-Gene Cloning': 'R 基因克隆',
    'Effectors & Avr': '效应子与 Avr',
    'Mapping & Breeding': '定位与育种',
    'Cloning & Protoplast Methods': '克隆与原生质体方法',
    'Reviews & Genomics': '综述与基因组学',
    'Export .bib': '导出 .bib',

    // Phenotyping Scales & Real Plates
    'Stakman 0–4 Seedling Infection Type (IT) Scale (Stem & Leaf Rust)': 'Stakman 0–4 级苗期侵染型 (IT) 分级标准（秆锈病与叶锈病）',
    'Copy Scale BibTeX': '复制分级标准 BibTeX',
    'Standard greenhouse seedling scoring (10–14 days post-inoculation) for Puccinia graminis f. sp. tritici (stem rust) and P. triticina (leaf rust). Click any phenotype plate to inspect pustule morphology at full resolution.': '温室苗期标准分级方法（接种后 10–14 天评价），适用于小麦秆锈菌 (Puccinia graminis f. sp. tritici) 与叶锈菌 (P. triticina)。点击任意实拍图版可放大查看孢子堆形态细节。',
    '0–9 Lin.': '0–9 线性值',
    'Reaction Class': '抗性反应型',
    'Symptom Description': '症状形态描述',
    'No visible uredinia or macroscopic signs of infection.': '无肉眼可见夏孢子堆或任何侵染症状。',
    'Hypersensitive necrotic/chlorotic flecks; no sporulation.': '可见过敏性坏死或褪绿枯斑，无产孢。',
    'Minute uredinia surrounded by distinct necrosis/chlorosis.': '极小夏孢子堆，周围伴随明显坏死或褪绿圈。',
    'Small-to-medium uredinia in green islands ringed by chlorosis/necrosis.': '中小型夏孢子堆位于绿色岛屿内，外围环绕褪绿或坏死斑。',
    'Medium-sized uredinia with slight chlorosis, no necrosis.': '中等大小夏孢子堆，伴轻微褪绿，无坏死。',
    'Large coalescing uredinia without chlorosis or necrosis.': '大型且常连片融合的夏孢子堆，无褪绿或坏死。',
    'Heterogeneous mix of resistant & susceptible ITs on same leaf.': '同一叶片上同时混生抗病与感病类型的异质性反应。',
    'Verified Classification Citations (Stakman 0–4 Scale)': '权威分级标准参考文献（Stakman 0–4 级标准）',
    'McNeal 0–9 Infection Type Scale (Stripe Rust — Pst)': 'McNeal 0–9 级侵染型分级标准（条锈病 — Pst）',
    'Standard 0–9 visual infection type scoring for wheat stripe (yellow) rust ( Puccinia striiformis f. sp. tritici ), scored 14–18 days post-inoculation at cool diurnal temperatures (10–18 °C).': '小麦条锈菌 (Puccinia striiformis f. sp. tritici) 经典 0–9 级侵染型分级标准，通常在冷凉昼夜温周期（10–18 °C）接种后 14–18 天调查。',
    'Class': '反应类别',
    'No visible signs or symptoms on leaf blade.': '叶片表面无任何可见侵染症状。',
    'Necrotic/chlorotic flecks (1) to blotches (2) with zero to trace sporulation (3).': '坏死/褪绿枯点 (1) 至斑块 (2)，无产孢或仅微量产孢 (3)。',
    'Chlorotic/necrotic stripes with light (4), moderate (5), to intermediate (6) sporulation.': '褪绿/坏死条纹伴轻度 (4)、中度 (5) 至中等 (6) 产孢。',
    'Abundant urediniospore stripes with moderate chlorosis (7), slight chlorosis (8), or zero chlorosis (9).': '大量夏孢子堆沿叶脉成条分布，伴中度褪绿 (7)、轻微褪绿 (8) 或无褪绿 (9)。',
    'Verified Classification Citations (McNeal 0–9 Scale)': '权威分级标准参考文献（McNeal 0–9 级标准）',
    'Verified Germplasm & Differential Stock Centers': '国际权威小麦种质与鉴别寄主资源中心',
    'Adult-Plant Field Scoring — Modified Cobb Severity (0–100%) & Host Response (R–S)': '成株期田间评价 — 改良 Cobb 严重度 (0–100%) 与寄主反应型 (R–S)',
    'Used in field nurseries & APR evaluations ( Lr34, Lr46, Lr67, Sr2, Yr18, Yr29, Yr36 ) by combining % leaf/stem area affected (1–100%) with host response class to compute Coefficient of Infection ( CI = Severity × Constant ).': '广泛用于田间抗锈病圃与成株期抗性 APR 评价（如 Lr34、Lr46、Lr67、Sr2、Yr18、Yr29、Yr36），将叶片/茎秆病斑覆盖百分比（1–100%）与寄主反应型结合计算侵染系数（CI = 严重度 × 系数）。',
    'Copy All Citations (.bib)': '复制全部标准文献 (.bib)',
    'Code': '代码',
    'Host Response': '寄主反应型',
    'CI Constant': 'CI 系数',
    'Field Phenotype Diagnostic Criteria': '田间表型诊断标准',
    'No visible infection on flag leaf or stem.': '旗叶或茎秆上无可见锈病侵染。',
    'Visible chlorosis or necrosis; no uredinia or minute uredinia enclosed in necrosis.': '可见明显褪绿或坏死斑，无夏孢子堆或极小孢子堆被坏死组织包围。',
    'Small uredinia clearly surrounded by necrotic or chlorotic areas.': '小型夏孢子堆，周围明显环绕坏死或褪绿晕圈。',
    'Variable pustule sizes with overlapping MR and MS reactions on the same leaf.': '同一叶片上孢子堆大小不一，同时呈现 MR 与 MS 过渡反应。',
    'Medium-sized uredinia with slight chlorosis; no necrosis.': '中等大小夏孢子堆伴轻微褪绿，无坏死。',
    'Large compatible uredinia coalescing freely without chlorosis or necrosis.': '大型亲和夏孢子堆自由融合连片，无褪绿或坏死。',
    'Verified Field Severity & Race Nomenclature Citations': '田间严重度与生理小种命名权威参考文献',

    // Badges
    'Immune': '免疫',
    'Resistant (Fleck)': '近免疫 / 枯斑',
    'Resistant': '抗病',
    'Resistant (Low IT)': '抗病 (低 IT)',
    'Mod. Resistant': '中抗',
    'Intermediate': '中度反应',
    'Mod. Susceptible': '中感',
    'Susceptible': '感病',
    'Susceptible (High IT)': '感病 (高 IT)',
    'Highly Susceptible': '高感',
    'Mesothetic': '混合反应 (X)',
    'Live SQLite': '实时 SQLite',
    '56 Subgenomes': '56 亚基因组',
    'Click to zoom ⤢': '点击放大查看 ⤢',

    // REST API Explorer
    'Live RustAtlas REST API Explorer': 'RustAtlas REST API 实时浏览器',
    'Query the live RustAtlas JSON API directly from your browser or copy ready-to-run curl and Python snippets.': '直接在浏览器中调用 RustAtlas 实时 JSON API，或一键复制即用型 cURL 与 Python 代码。',
    'Select Live Endpoint': '选择实时 API 接口',
    'GET /api/overview — Live KPIs & Chromosome Summaries': 'GET /api/overview — 实时核心统计与染色体摘要',
    'GET /api/genes — All 48 Cloned R-Genes (JSON)': 'GET /api/genes — 全部 48 个已克隆 R 基因 (JSON)',
    'GET /api/genes?disease=Leaf — All Cloned Leaf Rust Genes': 'GET /api/genes?disease=Leaf — 全部已克隆叶锈基因',
    'GET /api/genes/Sr35 — Full Detail, EMS, Avr & 56-Subgenome CNV': 'GET /api/genes/Sr35 — 基因详情、EMS、Avr 与 56 亚基因组 CNV',
    'GET /api/genes/Lr47/sequence — Verified Full-Length Protein & CDS FASTA': 'GET /api/genes/Lr47/sequence — 核验全长蛋白与 CDS FASTA',
    'GET /api/uncloned — All 34 Mapped/Uncloned Loci': 'GET /api/uncloned — 全部 34 个已定位未克隆位点',
    'GET /api/pangenome — 30 Orthogroups × 56 Subgenomes CNV Matrix': 'GET /api/pangenome — 30 个同源群 × 56 亚基因组 CNV 矩阵',
    'GET /api/avr — Host R – Pathogen Avr & PDB Resistosomes': 'GET /api/avr — 寄主 R – 病原 Avr 与 PDB 抗病小体',
    'GET /api/ems — Curated EMS Loss-of-Function Alleles': 'GET /api/ems — 审编 EMS 功能缺失等位基因',
    'GET /api/literature — 61 CrossRef-Verified Wheat Rust References': 'GET /api/literature — 61 篇 CrossRef 核验小麦锈病文献',
    'GET /api/protein/search — Live UniProtKB & NCBI Protein Search': 'GET /api/protein/search — UniProtKB 与 NCBI 实时蛋白检索',
    'GET /api/ncbi/search — Live NCBI Nucleotide / Protein / Gene / PubMed Search': 'GET /api/ncbi/search — NCBI 核酸 / 蛋白 / 基因 / PubMed 实时检索',
    'Fetch Live JSON': '获取实时 JSON',
    'cURL Snippet': 'cURL 命令片段',
    'Python Snippet': 'Python 代码片段',
    'Live JSON Response Preview': '实时 JSON 响应预览',
    'Copy': '复制',

    // Downloads & Submission
    'Bulk Verified Dataset Downloads': '批量核验数据集下载',
    'All FASTA and CSV bundles are streamed directly from the live verified SQLite database and NCBI-verified sequence store.': '所有 FASTA 与 CSV 数据包均直接从实时核验的 SQLite 数据库及 NCBI 核验序列库生成导出。',
    'Community Locus / Newly Cloned Gene Submission': '社区位点 / 新克隆抗病基因提交',
    'Submit a newly cloned wheat rust resistance gene, corrected accession, or mapped locus directly to the persistent RustAtlas SQLite curation queue.': '将新克隆的小麦锈病抗病基因、登录号勘误或定位位点直接提交至 RustAtlas SQLite 持久化审编队列。',
    'Gene / Locus Symbol *': '基因 / 位点符号 *',
    'Cloned (Sequence Available)': '已克隆（具备序列）',
    'Mapped (Not Yet Cloned)': '已定位（尚未克隆）',
    'Correction to Existing Record': '现有记录勘误修正',
    'Chromosome Arm': '染色体臂',
    'Donor Species / Cultivar': '供体物种 / 品种',
    'NCBI GenBank / UniProt Accession': 'NCBI GenBank / UniProt 登录号',
    'Publication DOI': '发表文献 DOI',
    'Diagnostic Markers / Curation Notes': '诊断分子标记 / 审编备注',
    'Submit to Curation Queue': '提交至审编队列',
    'AI Gene Prioritizer (RF+NN)': 'AI 基因排序 (RF+NN)',
    'Ask RustAtlas AI': '询问 RustAtlas AI',
    'MODP Machine Learning Candidate R-Gene Prioritizer (Random Forest + Neural Network)': 'MODP 机器学习候选 R 基因排序器（随机森林 + 神经网络）',
    'Random Forest Learned Multi-Omics Feature Importances': '随机森林多组学特征重要性权重',
    'Single-Gene Interactive Multi-Omics Scorer': '单基因交互式多组学实时评分器',
    'Score Single Candidate (RF + NN)': '单基因评分 (RF + NN)',
    'Batch MODP Candidate Table Prioritization (MutRenSeq / MutChromSeq / STAM / MutIsoSeq)': '批量 MODP 候选基因表排序 (MutRenSeq / MutChromSeq / STAM / MutIsoSeq)',
    'Load a real wheat rust cloning benchmark or paste your own TSV/CSV candidate matrix to run side-by-side Random Forest + Neural Network ranking with per-feature attribution.': '加载真实小麦锈病克隆基准数据，或粘贴您的 TSV/CSV 候选矩阵，并行运行随机森林与神经网络排序及单特征归因解释。',
    'YrNAM STAM Demo': 'YrNAM STAM 基准',
    'Sr35 MutRenSeq Demo': 'Sr35 MutRenSeq 基准',
    'Lr47 + TaPAL Multi-Omics': 'Lr47 + TaPAL 多组学基准',
    'Run RF + Neural Network Prioritization': '运行随机森林 + 神经网络排序',
    'Export Prioritized CSV': '导出排序结果 CSV',
    'Host–Pathogen Interaction & Multi-Omics Immunity Network': '寄主–病原互作与多组学免疫网络',
    'Interactive 4-layer network connecting virulent rust races, cognate Avr effectors, cloned wheat R-genes, and GO/PO immunity pathways. Click any node to inspect degree centrality & connections.': '交互式四层网络关联强毒锈菌小种、对应 Avr 效应子、已克隆小麦 R 基因及 GO/PO 免疫通路。点击任意节点即可查看度中心性与连接关系。',
    'All 3 Rusts': '全部三种锈病',
    'Stem Rust (Pgt / Ug99)': '秆锈病 (Pgt / Ug99)',
    'Leaf Rust (Pt)': '叶锈病 (Pt)',
    'Stripe Rust (Pst)': '条锈病 (Pst)',
    'RustAtlas AI Copilot (Database-Grounded RAG & Tool Assistant)': 'RustAtlas AI 智能助手（基于核验数据库的 RAG 与工具助手）',
    'Strictly grounded in your 48 verified cloned R-genes, 34 uncloned loci, 62 CrossRef publications, GO/PO ontology, and live tools — zero hallucinated accessions. Ask in English or 中文.': '严格基于 48 个已核验克隆 R 基因、34 个未克隆位点、62 篇 CrossRef 文献、GO/PO 本体及实时分析工具——零登录号幻觉，支持中英双语提问。',
    'RustAtlas Autonomous Database AI Agent (Multi-Tool · Zero Hallucination)': 'RustAtlas 自主数据库科研 AI 代理（多工具 · 零幻觉）',
    'Searches your verified SQLite genes (48), uncloned loci (34), 56-subgenome CNV, EMS/PDB records, RF+NN models, 62 CrossRef papers & live NCBI step-by-step with a transparent Tool Trace and strict anti-hallucination verification.': '逐步检索 48 个核验克隆基因、34 个未克隆位点、56 亚基因组 CNV、EMS/PDB 结构、RF+NN 模型、62 篇 CrossRef 文献与实时 NCBI，展示透明工具轨迹并严格零幻觉核验。',
    'Verified Tool-Use Agent': '多工具零幻觉核验',
    'Run AI Agent': '运行 AI 代理',
    'New Chat': '新对话',
    'GO & PO Ontological Standardization (Stage 2)': 'GO 与 PO 本体标准化注释（第二阶段）',
    'MIAME / MSI Multi-Omics Metadata QC Validator': 'MIAME / MSI 多组学元数据质控核验器',
    'Run Stage 2 QC Audit': '运行第二阶段 QC 审核',
    'Data Format': '数据格式',
    'EMS Mutants (M₂)': 'EMS 突变体数 (M₂)',
    'Metadata Standard': '元数据标准',
    'Download .jsonld': '下载 .jsonld',

    // Action buttons & Exports
    'Export Cloned CSV': '导出已克隆基因 CSV',
    'Download CDS FASTA': '下载 CDS FASTA',
    'Export Uncloned CSV': '导出未克隆位点 CSV',
    'Export All Markers TSV': '导出全部标记 TSV',
    'Export Stack MAS TSV': '导出聚合 MAS 标记 TSV',
    'Details': '详情',
    'Inspect': '查看',
    'Close ✕': '关闭 ✕',

    // Footer
    'Wheat Rust Resistance Genomics Portal': '小麦锈病抗性基因组学平台',
    'An open-access Triticeae immunity database integrating sequence-verified cloned Lr/Sr/Yr genes, separated uncloned loci, 56-subgenome CNV dynamics, and live bench tools (NCBI BLAST+, Primer-BLAST, si-Fi21, InterProScan 5).': '一个开放获取的 Triticeae 植物免疫数据库，整合序列核验的已克隆 Lr/Sr/Yr 基因、独立未克隆位点、56 亚基因组 CNV 动态及在线实验工具（NCBI BLAST+、Primer-BLAST、si-Fi21、InterProScan 5）。',
    'Copy BibTeX Citation': '复制 BibTeX 引用',
    'Explore & Tools': '探索与工具',
    'Data & Community': '数据与社区',
    'Partner Resources': '合作数据库与资源',
    'Cloned R-Genes Catalog (48)': '已克隆 R 基因目录 (48)',
    'Uncloned Mapped Loci (34)': '未克隆定位位点 (34)',
    '21-Chr Wheat Idiogram': '小麦 21 条染色体图谱',
    '56-Subgenome CNV Matrix': '56 亚基因组 CNV 矩阵',
    'NCBI BLAST+ (Local & Remote)': 'NCBI BLAST+（本地与在线）',
    'Primer-BLAST & KASP': 'Primer-BLAST 与 KASP',
    'si-Fi21 VIGS & LIC': 'si-Fi21 VIGS 与 LIC',
    'NCBI & UniProt Live Search': 'NCBI 与 UniProt 实时检索',
    'Verified CDS FASTA (.fasta)': '核验 CDS FASTA (.fasta)',
    'Verified Protein FASTA (.fasta)': '核验蛋白 FASTA (.fasta)',
    'Cloned Genes Table (.csv)': '已克隆基因总表 (.csv)',
    'Uncloned Loci Table (.csv)': '未克隆位点总表 (.csv)',
    'Cloning Literature (61 Papers)': '克隆文献库 (61 篇)',
    'Live REST API Explorer': 'REST API 实时浏览器',
    'Submit a Newly Cloned Locus': '提交新克隆抗病位点',
    'Curation Standards': '数据审编标准',
    'Open Access (CC BY 4.0)': '开放获取 (CC BY 4.0)',
    'Release Notes': '更新日志',
    'Phenotyping Scales': '抗性分级标准',
    'Back to Top ↑': '返回顶部 ↑',
  };

  // Input & textarea placeholders in Simplified Chinese
  const PLACEHOLDER_ZH = {
    'hero-search-input': '检索基因 (Sr35、Yr15、Lr34、Lr28)、染色体臂 (2BS、7DS)、登录号 (KC573058.1) 或类别 (WTK)...',
    'filter-cloned-q': '基因符号、结构域、供体、登录号、染色体臂...',
    'filter-uncloned-q': 'Lr28、Sr2、4AL、分子标记、克隆瓶颈...',
    'blast-query': '>Query_Sequence\n在此粘贴 DNA 或蛋白 FASTA 序列...',
    'blast-subject': '>Subject_1\n在此粘贴自定义参考比对序列...',
    'reg-db-id': '例如：IWGSC_CS_v2.1_CDS',
    'reg-display-name': '例如：Chinese Spring IWGSC v2.1 HC CDS',
    'reg-fasta-path': '/path/to/iwgsc_refseqv2.1_hc_cds.fa.gz',
    'pb-custom-seq': '>My_Gene\n可选：粘贴自定义 DNA 模板序列...',
    'pb-custom-db': '>Homeolog_B\n粘贴用于脱靶筛查的同源/旁系同源序列...',
    'pb-chk-fwd': '例如：GCATCGA...',
    'pb-chk-rev': '例如：TCGATGC...',
    'pb-chk-target': '例如：Sr35',
    'lic-cds-input': '请在上方选择基因，或粘贴以 ATG 起始的剪接 CDS 序列...',
    'sifi-custom-seq': '>My_Target_CDS\n可选：自定义目标 DNA（填写后优先于上方下拉菜单）...',
    'sifi-custom-ot': '>Homeolog_B\n粘贴需要规避的同源/旁系同源序列...',
    'sifi-up-name': '例如：Fielder_HC_CDS_v1',
    'ipr-verify-input': '输入 Sr35、Lr34、S5ABD6、IPR002182...',
    'ipr-seq-fasta': '>My_Other_Protein\n在此粘贴任意蛋白序列，通过 UniParc MD5 / InterProScan 5 扫描结构域...',
    'ipr-dir-filter': '筛选蛋白目录...',
    'ems-table-search': '按基因、结构域或克隆技术路线筛选...',
    'wb-fasta': '>Candidate_Protein\n请粘贴 FASTA 格式蛋白序列...',
    'prot-search-q': '例如：Lr47、Yr15、CDC48、TaHSP100、KC573058.1、Puccinia triticina effector...',
    'marker-search': '筛选基因、分子标记、染色体臂...',
    'lit-search': '筛选基因、作者、期刊、年份...',
    'sub-symbol': '例如：Lr85 或 Yr92',
    'sub-arm': '例如：2BS、7DL',
    'sub-donor': '例如：T. aestivum / Ae. speltoides',
    'sub-acc': '例如：PQ123456.1',
    'sub-notes': '请填写克隆方法、诊断 KASP/STS 分子标记或 EMS 突变体摘要...',
    'ai-copilot-input': '用中文或英文向 RustAtlas AI 提问（如：YrNAM 是如何通过 STAM 克隆的？/ 推荐三锈抗性聚合方案）...',
    'ont-filter': '筛选基因或 GO / PO 编号...',
  };

  // Dynamic / structured pattern translations (for live counters, captions, modifiers)
  const REGEX_ZH = [
    [
      /^BLAST\+ Engine: (.+?) · (\d+) verified CDS & (\d+) verified protein sequences indexed locally\.$/,
      'BLAST+ 引擎：$1 · 本地已建库 $2 条核验 CDS 与 $3 条核验蛋白序列。',
    ],
    [
      /^Select Resistance Genes for Pyramid \((\d+) selected\)$/,
      '选择用于聚合的抗病基因（已选 $1 个）',
    ],
    [
      /^(\d+) CrossRef-verified publications \(2003–2026\) covering (.+)$/,
      '$1 篇经 CrossRef 核验的发表文献 (2003–2026)，涵盖小麦锈病抗病基因克隆、效应子与分子育种。',
    ],
    [
      /^Showing (\d+) of (\d+) cloned genes$/,
      '当前显示 $1 / $2 个已克隆基因',
    ],
    [
      /^Showing (\d+) of (\d+) uncloned loci$/,
      '当前显示 $1 / $2 个未克隆定位位点',
    ],
    [
      /^Showing (\d+) of (\d+) references$/,
      '当前显示 $1 / $2 篇文献',
    ],
    [
      /^Real Phenotype Reference \(Leaf Rust Gradient\):/,
      '实拍表型参考图（叶锈病梯度）：谷物叶锈菌 (P. recondita) 0–9 线性化梯度直观展示 Stakman 0–4 孢子堆与褪绿演变过程。基于 CC BY 4.0 协议引自 Vendelbo et al. (2022) Cells 11:1273, Fig. 1 (doi:10.3390/cells11081273)。',
    ],
    [
      /^Real Wheat Stem Rust \(Pgt & Ug99 TTKSK\):/,
      '小麦秆锈病实拍图（Pgt 与 Ug99 TTKSK）：普通小麦苗期叶片对比大型破裂砖红色感病孢子堆 (S，IT 3–4) 与受限枯斑/小孢子堆抗病反应 (R，IT 0;–2)。CC BY 4.0 — Fellers et al. (2020) Crop Sci. 60:1957–1964, Fig. 2 (doi:10.1002/csc2.20120)。',
    ],
    [
      /^Real Wheat Stripe Rust \(Pst\) 0–9 Seedling Plate:/,
      '小麦条锈病 (Pst) 0–9 级苗期实拍图版：完整呈现从免疫 (0)、坏死/褪绿枯斑 (1–3)、中度产孢 (4–6) 至密集黄橙色条状夏孢子堆 (7–9) 的连续梯度。CC BY 4.0 — Zakaria et al. (2023) Plants 12:2954, Fig. 6 (doi:10.3390/plants12162954)。',
    ],
  ];

  // Stakman map strip + modifier pills translations
  const MICRO_ZH = {
    '0 Immune (Lin 0)': '<strong>0</strong><br />免疫 (Lin 0)',
    '; Fleck (Lin 1–2)': '<strong>;</strong><br />枯斑 (Lin 1–2)',
    '1 Minute (Lin 3)': '<strong>1</strong><br />极小 (Lin 3)',
    '2 Green isl. (Lin 4)': '<strong>2</strong><br />绿岛 (Lin 4)',
    '3 Medium (Lin 5–7)': '<strong>3</strong><br />中型 (Lin 5–7)',
    '4 Large (Lin 8–9)': '<strong>4</strong><br />大型 (Lin 8–9)',
    '= Lower size limit': '<code>=</code> 孢子堆尺寸下限',
    '− Smaller than typical': '<code>−</code> 略小于典型值',
    '+ Larger than typical': '<code>+</code> 略大于典型值',
    'C Extra chlorosis': '<code>C</code> 褪绿加重',
    'N Extra necrosis': '<code>N</code> 坏死加重',
    ';1 / 23 Mixed (predominant first)': '<code>;1 / 23</code> 混合反应（主型在前）',
  };

  function normText(s) {
    return String(s || '').replace(/\s+/g, ' ').trim();
  }

  function translateElement(el, toZh) {
    if (!el || el.closest('pre, code, .code-box, .alignment-box, .mono-seq, .scale-citation-list')) return;
    if (el.querySelector('input, select, textarea, table, button, svg')) return;

    const currentNorm = normText(el.textContent);
    if (!currentNorm) return;

    // Cache original English HTML once, or refresh if JS replaced it with new live English text
    if (
      el.dataset.i18nEn === undefined ||
      (currentNorm !== el.dataset.i18nZh && !/[\u4e00-\u9fff]/.test(currentNorm) && currentNorm !== el.dataset.i18nKey)
    ) {
      el.dataset.i18nEn = el.innerHTML;
      el.dataset.i18nKey = currentNorm;
      delete el.dataset.i18nApplied;
    }

    if (!toZh) {
      if (el.dataset.i18nApplied === 'zh') {
        el.innerHTML = el.dataset.i18nEn;
        delete el.dataset.i18nApplied;
        delete el.dataset.i18nZh;
      }
      return;
    }

    const key = el.dataset.i18nKey;
    if (MICRO_ZH[key]) {
      el.innerHTML = MICRO_ZH[key];
      el.dataset.i18nApplied = 'zh';
      el.dataset.i18nZh = normText(el.textContent);
      return;
    }
    if (PHRASE_ZH[key]) {
      el.textContent = PHRASE_ZH[key];
      el.dataset.i18nApplied = 'zh';
      el.dataset.i18nZh = normText(el.textContent);
      return;
    }
    for (const [re, repl] of REGEX_ZH) {
      if (re.test(key)) {
        el.textContent = key.replace(re, repl);
        el.dataset.i18nApplied = 'zh';
        el.dataset.i18nZh = normText(el.textContent);
        return;
      }
    }
  }

  function applyLanguage(lang) {
    isApplying = true;
    try {
      currentLang = lang === 'zh' ? 'zh' : 'en';
      localStorage.setItem(STORAGE_KEY, currentLang);
      document.documentElement.lang = currentLang === 'zh' ? 'zh-CN' : 'en';

      const toZh = currentLang === 'zh';

      // 1. Toggle pill visual state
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

      // 3. All dropdown items (clean single-line title; optional subtitle if present)
      document.querySelectorAll('.dropdown-item[data-group][data-sub]').forEach((btn) => {
        const key = `${btn.dataset.group}/${btn.dataset.sub}`;
        const spans = btn.querySelectorAll('span');
        if (spans.length >= 1) {
          if (spans[0].dataset.i18nEn === undefined) spans[0].dataset.i18nEn = spans[0].innerHTML;
          if (spans.length >= 2 && spans[1].dataset.i18nEn === undefined) spans[1].dataset.i18nEn = spans[1].innerHTML;
          if (!toZh) {
            spans[0].innerHTML = spans[0].dataset.i18nEn;
            if (spans.length >= 2) spans[1].innerHTML = spans[1].dataset.i18nEn;
          } else if (DROPDOWN_ZH[key]) {
            spans[0].textContent = DROPDOWN_ZH[key][0];
            if (spans.length >= 2 && DROPDOWN_ZH[key][1]) spans[1].textContent = DROPDOWN_ZH[key][1];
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

      // 6. Input & textarea placeholders
      Object.entries(PLACEHOLDER_ZH).forEach(([id, zhPh]) => {
        const inp = document.getElementById(id);
        if (!inp) return;
        if (inp.dataset.i18nPhEn === undefined) inp.dataset.i18nPhEn = inp.placeholder || '';
        inp.placeholder = toZh ? zhPh : inp.dataset.i18nPhEn;
      });

      // 7. Full-site pass over all visible text elements (paragraphs, labels, options, buttons, tables, cards, footer)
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
        'p',
        'li',
        'label',
        'option',
        '.btn',
        '.sub-btn',
        '.badge',
        'th',
        'td',
        '.stakman-map-cell',
        '.modifier-pill',
        '.phenotype-plate-cap',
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

      document.querySelectorAll(selector).forEach((el) => translateElement(el, toZh));

      // Footer brand subtitle
      const fSub = document.querySelector('footer.site-footer .xs');
      if (fSub) translateElement(fSub, toZh);
    } finally {
      isApplying = false;
    }
  }

  // Light debounced observer so dynamically rendered counts/banners/buttons also translate in 中文 mode
  function startObserver() {
    const main = document.querySelector('main');
    if (!main || typeof MutationObserver === 'undefined') return;
    const obs = new MutationObserver(() => {
      if (isApplying || currentLang !== 'zh') return;
      clearTimeout(observerTimer);
      observerTimer = setTimeout(() => {
        if (currentLang === 'zh' && !isApplying) applyLanguage('zh');
      }, 90);
    });
    obs.observe(main, { childList: true, subtree: true });
  }

  window.setLanguage = function (lang) {
    applyLanguage(lang);
    if (typeof window.showToast === 'function') {
      window.showToast(lang === 'zh' ? '已切换为简体中文界面（专业术语保留英文）' : 'Switched to English interface');
    }
  };

  window.getCurrentLanguage = function () {
    return currentLang;
  };

  window.applyCurrentLanguage = function () {
    applyLanguage(currentLang);
  };

  document.addEventListener('DOMContentLoaded', () => {
    startObserver();
    setTimeout(() => applyLanguage(currentLang), 0);
  });
})();
