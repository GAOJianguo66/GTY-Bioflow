# 结果导航 | GTY Bioflow 0.5.3

从项目的 `output_dir` 开始找，默认是 `results/`。下文用 M 和 C 缩写两个目录。以 `run_id: run05` 为例，M 表示 `results/run05/`，C 表示 `results/run05_contig/`。M 和 C 是阅读简写，实际文件夹名由配置决定。只有完成完整模式后才会有 C。硬盘交付路径见末表。

## 常用结果

| 想找什么 | 相对位置 | 怎么读 |
|---|---|---|
| 所有组装 contig，长度过滤前 | `M/tasks/normalize_<组装名>/state.json` 的 `inputs[0]` 指向对应 FASTA | 默认 metaSPAdes 在 `M/tasks/assemble_<组装名>/spades/contigs.fasta`。如做了长读长纠错，过滤前输入为纠错结果 |
| 每个组装保留的 contig | `M/tasks/normalize_<组装名>/contigs.fa`、`contig_map.tsv` | 标准 ID、原始 ID、长度。单样品二代的组装名如 `short_s_Example` |
| 所有通过过滤的 contig，合并为一份 | `C/tasks/all_contigs/reference.fa` | 包含未分箱和 dRep 未选中 MAG 的 contig。RNA 全 contig 比对用这份参考 |
| 每条 contig 的 MAG 去向 | `C/deliver/contig_origin.tsv` | `candidate_MAGs` 是候选集合，`genome` 是实际代表 MAG，未入选为 NA |
| 全部预测基因与蛋白，聚类前 | `C/tasks/genes_mags/genes.fna`、`proteins.faa`、`proteins.clean.faa`、`genes.gff` | 这里的 `genes_mags` 是内部任务名。以 C 为根目录时覆盖全 contig。原始蛋白及清理后的蛋白均保留 |
| 全部预测基因坐标 | `C/deliver/all_gene_coordinates.tsv` | 通过 `contig_id` 连接 contig，坐标从 1 开始、两端包含 |
| 非冗余代表基因与蛋白 | `C/deliver/genes.fna`、`proteins.faa`、`gene_coordinates.tsv` | 功能注释用代表蛋白，Salmon 用对应代表 CDS |
| 聚类和简码 | `C/deliver/cluster_members.tsv`、`cluster_origins.tsv`、`short_IDs.tsv` | 分别给出逐成员关系、每簇来源汇总和短名。原始聚类结果在 `C/tasks/cdhit_mags/genes.fna.clstr` |
| 功能注释 | `C/deliver/functional_relations.tsv`、`eggnog.tsv`、`interpro.tsv` | 第一张按代表 ID 和功能条目展开，后两张按启用情况提供。用 `annotation_inputs.tsv` 核实实际输入与状态 |
| 各文库 DNA 和 RNA 基因定量 | `C/deliver/dna_TPM.tsv`、`dna_NumReads.tsv`、`rna_TPM.tsv`、`rna_NumReads.tsv` | 每行一个代表 CDS，列为文库 ID。无 RNA 时不生成 RNA 矩阵 |
| 相对转录指标 | `C/deliver/RNA_DNA_TPM_ratio.tsv`、`RNA_DNA_pairing.tsv` | 仅有明确配对时提供。分母不高于配置下限时为 NA |
| RNA 回贴全部 contig | `C/tasks/map_rna_<RNA文库ID>/alignment.bam`、`alignment.bam.bai`、`flagstat.txt` | `C/deliver/rna_mapping.tsv` 逐文库列出相对 C 的参考和文件路径 |
| RNA、DNA 回贴代表 MAG | `M/tasks/map_rna_<RNA文库ID>/`、`M/tasks/map_dna_mags_<DNA文库ID>/` | 各有 BAM、索引与 flagstat。参考为 `M/01_MAG/reference.fa`。两个目录的 RNA BAM 是同一批 reads 分别比对，不能把结果相加 |
| 代表 MAG 质量、分类与各文库丰度 | `M/01_MAG/MAG_integrated.tsv`、`M/01_MAG/abundance/` | CheckM2 完整度与污染、可选 GTDB-Tk 分类、CoverM 指标。RNA 覆盖表示转录贡献 |
| 候选 MAG 和筛选记录 | `M/tasks/collect_bins/bins/`、`M/tasks/collect_bins/bin_sources.tsv`、`M/tasks/checkm2/checkm2/quality_report.tsv`、`M/tasks/drep/drep/data_tables/` | 候选 MAG 由 DAS Tool 汇总。`Wdb.csv` 为入选记录，可用时结合 `Cdb.csv` 查簇 |
| 各代表 MAG 的组装与 contig | `M/01_MAG/genomes/<MAG>.fa`、`M/01_MAG/contig_genome.tsv` | 单个 MAG 的 FASTA 和跨 MAG 总对照表。使用 `original_contig_id` 连接 C 目录 |
| 各代表 MAG 的全部基因和蛋白 | `M/01_MAG/members/index.tsv` 和 `M/01_MAG/members/<MAG>/` | 详见下节。旧版项目单独补跑时，如主目录缺少这份导出，改查 `C/deliver/MAG_members/` |
| MAG 内基因与聚类总表 | `M/02_genes/gene_coordinates.tsv`、`nonredundant/cluster_members.tsv`、`nonredundant/short_IDs.tsv` | 聚类前的全体 MAG 序列在 `M/02_genes/genes.fna` 与 `proteins.clean.faa`。聚类原表在 `M/tasks/cdhit_mags/genes.fna.clstr` |
| 所有候选 MAG 及每条 contig 的基因 | `C/deliver/candidate_contig_genes.tsv` | 含未入选候选 MAG。在全 contig 预测中未找到 CDS 的 contig 也保留一行 NA |
| 两个目录之间的准确对应 | `C/deliver/MAG_gene_links.tsv` | 按原始 contig、起止坐标和链匹配。`no_exact_coordinate_match` 表示没有精确对应，不据此否定基因存在 |
| 质控、异常、实际命令和引用 | `M/03_qc/`、`M/reports/empty_bins.json`、`M/reports/` 和 `C/reports/` | 两个任务目录各自有执行记录和引用。查看 `C/deliver/summary.json` 确认关联数量与注释任务 |

## 例子一　从 MAG 查到每个基因和蛋白

以 `MAG_000173` 为例，先在 `M/01_MAG/members/index.tsv` 查 contig、基因与蛋白数量，再打开 `M/01_MAG/members/MAG_000173/`。

| 文件 | 内容 |
|---|---|
| `contigs.tsv` | 包括未预测出基因的 contig。可查 MAG 参考编号、原始编号、组装来源和长度。联合组装请结合 assembly_codes.tsv 查样品 |
| `genes.tsv` | 每个基因的 contig、坐标、链、蛋白 ID 和 MAG 目录内的 CDS 簇代表 |
| `genes.fna` | 这个 MAG 的全部预测 CDS，保留同簇不同拷贝 |
| `proteins.faa` | 全部对应的清理后蛋白。针对单个 MAG 查找蛋白家族时优先使用此文件 |

蛋白沿用对应 CDS 的成员 ID，CD-HIT-EST 的核酸簇可以追溯到蛋白成员。本版未额外执行蛋白相似性聚类。某个 MAG 的簇代表可能来自另一个 MAG，直接搜索全项目代表蛋白会漏掉本 MAG 的非代表成员。

## 例子二　从一个功能条目查到宿主和各文库丰度

1. 在 `C/deliver/functional_relations.tsv` 按 `kind`、`value` 筛选 KO、EC、GO 或 IPR，取 `gene_id`。
2. 以这个 ID 对应 `cluster_members.tsv` 的 `representative_gene`，展开全部 `member_gene` 和 `contig_id`。查 `contig_origin.tsv` 区分直接归属、候选归属和未分箱。用 `MAG_gene_links.tsv` 的 `contig_gene` 继续追溯到 MAG 的预测基因。
3. 用原代表 ID 查 TPM 或 NumReads 矩阵。一个簇跨多个 MAG 时，只统计一次该簇丰度，不能向每个 MAG 各记一份。MAG 层面的证据另查 `MAG_integrated.tsv`。

## 逐 MAG 补充文件

主流程完成后，在 `M/01_MAG/members/<MAG>/` 查看 `genome.fa`、`genes.gff`、`summary.tsv` 和 `proteins.raw.faa`。保留 0.5.2 命名，`proteins.faa` 是清理后的版本。所有序列采用与坐标表一致的标准 ID。

补跑只写 C 目录。全 contig 注释完成后，`C/deliver/MAG_annotations/<MAG>/` 内的 `gene_clusters.tsv` 和 `annotations.tsv` 分别记录聚类对应及功能。硬盘导出时自动合入各 MAG 文件夹。旧版运行缺失的原始数据可能限制导出范围。

按同 contig、坐标和链关联。cluster_annotation 表示继承代表蛋白注释，no_exact_coordinate_match 表示无精确对应，no_function_record 表示无功能记录（含未启用注释）。均保留原始 MAG 基因。共享丰度不分摊给单个 MAG。

## 统计口径

- `M/01_MAG/MAG_mapping_summary.tsv` 给出 CoverM 的 100 − unmapped 和 unmapped。缺行时填 NA。
- `C/deliver/gene_MAG_assignment_summary.tsv` 按每簇直接关联的不同代表 MAG 数分为 Others、Single_MAG 和 Multiple_MAGs。单 MAG 关联不表示物种独有。
- `gene_MAG_abundance_summary.tsv` 按文库分别汇总 TPM 和 NumReads，每簇计一次，分母为该列可用值之和。比例不能解释为原样绝对拷贝数、所有 reads 的比对率或某个 MAG 的独立贡献。
- `others_members.tsv` 按原始成员计数，D 为进入聚类的非代表候选，X 为其他候选，U 为未收集入候选的 contig。各类成员之和与基因簇数量口径不同。
- `quant_components.tsv` 记录各组分状态。`unquantified.tsv` 列出所有实际定量文件均缺失的目标，需检查索引记录。整库无输入时看组分状态表。

## 硬盘交付时的目录

| 目录 | 内容 |
|---|---|
| `00_Summary/` | 上述统计、样品质量信息、缺失记录和 summary.json |
| `01_MAG/` | MAG 表、序列、members 下的每个 MAG 及其注释和聚类对应 |
| `02_MAG_genes/` | MAG 原始与聚类后基因、蛋白和坐标 |
| `03_qc/` | 质控与比对统计 |
| `04_Assemblies/` | 按组装分目录，含过滤前后序列与 ID 对照 |
| `05_Contig_genes/` | all_filtered_contigs.fa、before_clustering、全部坐标和 RNA 回贴 |
| `06_Nonredundant/` | 全 contig 代表序列、功能注释、DNA/RNA 定量 |
| `07_Relationships/` | MAG_gene_links.tsv、cluster_members.tsv、cluster_origins.tsv、contig_origin.tsv、短名、候选和 dRep 记录 |
| `08_Methods/` | 主分析与补跑的方法、文献及版本信息 |

加 `--include-bam` 才复制两套 RNA BAM 及索引，加 `--include-candidate-mags` 才附带候选基因组。源目录内 rna_mapping.tsv 记录的路径用于原项目追溯。
