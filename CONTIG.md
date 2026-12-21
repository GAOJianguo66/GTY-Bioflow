# 从组装到跨样品基因目录

## 新项目

在软件目录用 `bash RUN.sh run --workdir "$PROJECT" --site "$SITE" --until rnaseq` 启动完整分析。`PROJECT` 为软件目录以外的项目根目录，`SITE` 为本机配置文件绝对路径。可先将 `run` 换成 `plan`，检查 `reports/plan.json` 和 `reports/contig_plan.json`。完整运行默认启用 `contigs.enabled: true`，需要有可用的代表 MAG，且开启 DNA 定量。没有 RNA 文库时只生成 DNA 矩阵。通过 `--until annotation` 等提前停止的运行不会启动第二套目录。

主运行导出后顺序运行全 contig 分析，复用组装、已质控 reads 和可用的去 rRNA 结果。每套目录内仅聚类一次，保留全部成员与代表的关系。功能注释和 Salmon 仅使用全 contig 代表序列。RNA 分别回贴代表 MAG 和全 contig，生成各自的 BAM。主运行的 `reports/scheduler.json` 只概括 MAG 主线。完整成功还应有 `<run_id>_contig/deliver/summary.json` 和补跑目录下的 `reports/scheduler.json`。

## 已完成 MAG 项目

可用于保留原任务目录和配置快照的兼容 0.4 项目。用现有 launcher 环境，在旧项目根目录运行。按实际位置修改软件路径和原 run_id。

```bash
APP=/opt/GTY_Bioflow_v0.5.3
SOURCE=run01
bash "$APP/RUN.sh" contigs --workdir "$PWD" --source "$SOURCE" --check
```

检查通过后确认磁盘容量和原配置里的环境、数据库仍然可用。预检只读取计划与输入元数据，不测试数据库、版本兼容性或内存峰值。指定不同输出根目录时，两次都加 `--output-dir 项目内相对目录`。

```bash
nohup bash "$APP/RUN.sh" contigs --workdir "$PWD" --source "$SOURCE" --run \
  > "contigs_$(date +%Y%m%d_%H%M%S).log" 2>&1 < /dev/null &
```

- 读取旧项目最新的 `reports/configuration_*.json` 和 `samples.resolved.tsv`，沿用其中的注释开关。只使用可信的项目快照，它含可执行文件和环境路径。
- 原目录需有 `run.lock`、组装、候选 MAG、定量输入及基因坐标等完整文件。不会重做分箱和 dRep，不覆盖主结果。仅有最终交付表不能补跑。
- 结果落在相邻的 `<run_id>_contig/`。相同命令重试会校验已完成任务的代码、参数与文件指纹，并归档未完成任务。指纹以路径、大小和修改时间为依据。遇到旧脚本创建的同名目录请先保留并另行归档，不要修改状态文件。
- 保留足够空间用于全 contig RNA 比对的排序与 BAM。全量任务可能消耗更多内存、存储空间和注释时间。全部样品均无可用 bin 时，本版会在收集步骤停止，尚不支持脱离 MAG 的独立建库。

## 结果检索

[完整输出表](OUTPUTS.md) 包含代表 MAG 蛋白、候选 MAG、RNA 回贴和硬盘交付的目录说明。

结果位于 `<run_id>_contig/deliver/`。

| 想知道什么 | 文件与查询方式 |
|---|---|
| 某个基因簇在各文库有多少 reads | 用 `representative_gene` 匹配 `dna_NumReads.tsv`、`dna_TPM.tsv` 和可用的 `rna_*.tsv` 中的 `gene_id`。列名是文库 ID |
| 哪些样品组装出了该簇 | `cluster_origins.tsv` 汇总成员数、来源编码和直接关联的代表 MAG。查 `assembly_codes.tsv` 与 `sample_codes.tsv` 区分联合组装及单样品组装 |
| 哪一条基因属于哪个 MAG | `short_IDs.tsv` 和 `cluster_members.tsv` 保留每个成员。`MAG_gene_links.tsv` 按原 contig、起止坐标、链精确连接两套预测，并标出未匹配的 MAG 基因。不要仅凭短名或簇代表推断 |
| 是否在候选集合中 | `contig_origin.tsv` 包含每个 contig 的长度、候选 MAG、实际代表 MAG 与归属状态。未进入候选集合的 contig 仍参与预测 |
| 注释是否覆盖 | `annotation_inputs.tsv` 记录执行，`eggnog.tsv` 和 `interpro.tsv` 记录工具输出。是否有命中按代表 ID 核实 |
| 原始坐标与序列 | `all_gene_coordinates.tsv` 保留预测基因，`gene_coordinates.tsv`、`genes.fna`、`proteins.faa` 对应非冗余代表 |

`M0173_B2_D000328_G012` 中的 M0173 指原始候选 `MAG_000173`，B2 是样本代码，000328 是标准化 contig 序号，012 是该 contig 上的基因序号。

| 标记 | 含义 |
|---|---|
| C | contig 确实出现在保留的代表 MAG 中 |
| D | 所属候选进入 dRep 聚类但未被选为代表。不能据此说代表 MAG 含该基因 |
| X | 存在候选，但缺少足够的聚类信息来确定去向 |
| U | 未进入已收集的候选 MAG 集合 |

`M0000` 表示没有唯一可标注的 MAG。一个簇可以有多个实际 MAG 来源。DNA/RNA 定量不能完整复制到每个来源 MAG。组装来源和跨文库比对检出是不同证据。组装未检出也不能直接解释为样品中不存在。

原九列 TSV 或 Excel 的 `samples` 工作表仍可使用。新增选填 `sample_code` 和 `quality_note`。代码以字母开头，限 2–6 位英文字母和数字，统一转大写。未填写时按样品首次出现顺序分配 A1、B1 至 Z1，然后 A2、B2，跳过已占用编码。同一样品多文库共用编码。跨项目保持一致请显式填码。联合组装使用 GROUP 加编号，长读长加 ONT 或 HIFI 后缀。质量备注写入 `reports/sample_quality.tsv`，仅供人工审阅，不自动剔除。短名用于检索，原 ID 仍为文件关联键。MAG 主目录可用 `RUN.sh query --gene` 检索对应短名。

## 分箱与空结果

MetaBAT2 正常退出且明确报告零个 bin 和完成时记录空结果，DAS Tool 同步移除对应空表及标签。仅在没有可用表时跳过该样品的 DAS Tool。DAS Tool 如果明确报告没有超过配置分数线的 bin，保存原退出码和原因。查看 `reports/empty_bins.json` 与任务日志。程序不会降低分数阈值或补造 FASTA。其他异常仍按失败处理。

## 硬盘交付

在两套目录完成后，先看清单，再指定项目外已挂载的硬盘目录。下面命令与补跑示例使用相同变量。首次检查不复制文件。

```bash
python3 "$APP/export_disk.py" --workdir "$PWD" --source "$SOURCE"
python3 "$APP/export_disk.py" --workdir "$PWD" --source "$SOURCE" --copy /media/disk
(cd "/media/disk/GTY_$SOURCE" && sha256sum -c SHA256SUMS.txt)
```

默认包含两套 RNA 比对统计。如需同时复制两套 RNA 的 BAM 和索引，在检查和复制命令中都加 `--include-bam`。

如需候选基因组 FASTA，在预览和复制命令中均加入 `--include-candidate-mags`。默认交付含代表 MAG、候选质量和筛选记录、基因目录、质控、标准化前后的组装、可用的组装附加文件、全 contig 分析和方法资料。复制工具复核 SHA-256，重复执行会核验已有文件，有差异时停止。请用空目标目录，核对客户是否有权接收样品名称、文件路径和序列。交付目录、数据库、项目配置和样品表均不应随软件提交到公开仓库。
