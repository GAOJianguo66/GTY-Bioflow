# GTY Bioflow 0.5.2 运行逻辑

[配置说明](INPUTS.md) · [输出和检索](OUTPUTS.md) · [补跑与交付](CONTIG.md)

## 主线与全 contig 分支

1. 主线按项目范围运行质控、可选去 rRNA、组装、长度过滤、分箱和 MAG 筛选。主线在 `reports/plan.json` 中展开，完整模式另写 `reports/contig_plan.json`。默认 `max_tasks: 1`。调度资源是预留预算，不能由线程行数推断任务数量。
2. 代表 MAG 用于 GTDB-Tk 和 CoverM。对各代表 MAG 的原序列进行基因预测，汇总后聚类，保留每个成员的实际坐标及完整蛋白。完整运行的主线不调用功能注释或 Salmon。`reports/annotation_inputs.tsv` 在 MAG 主线显示 `not_run` 符合预期。
3. 主线成功导出后，全 contig 分支收集每个组装长度过滤后的序列，包含未分箱和未入选 MAG 中的 contig。重新预测基因并统一聚类。注释只针对这套代表蛋白。Salmon 把 DNA 和 RNA 定量到该套代表 CDS。两个文库类型分别建索引，输入 CDS 文件相同。
4. 每个 RNA 文库在主线回贴代表 MAG，在全 contig 分支回贴全部保留的 contig。两次比对均使用预处理后的 reads 和按配置保留的孤端。Bowtie2 输出经 samtools 排序、检查、建立索引和统计。只有 MAG 基因组比对用于 CoverM 估计 MAG 转录贡献。
5. 两套预测通过原始 contig ID、起止坐标和链精确关联。每个目录内都可从聚类代表回查所有实际成员。没有精确对应的 MAG 基因单列。全 contig 代表的聚类归属与 MAG 成员的独立命中证据应分开解释。

## 查找功能和宿主

从 `functional_relations.tsv` 查得全 contig 代表 ID 后，在 `MAG_gene_links.tsv` 按 `contig_catalog_rep` 查询。一个代表可匹配多个 MAG，各 MAG 的真实成员可在 `01_MAG/members/` 核对。使用 `query --mag` 结合 `--ko`、`--ec` 或 `--keyword` 时，来源前缀 `contig_cluster/` 标识通过簇代表关联的功能信息。该查询限 MAG 成员，未分箱基因要直接查全 contig 表。

## 运行边界

默认总预算 32 线程、256 GiB，普通任务 16 线程、128 GiB，工具预算见 `task_resources`。只有一个任务运行也可能启动多个辅助线程。主线沿用原调度器，全 contig 分支顺序执行。整个流程需要保留原项目任务文件、配置和状态，不能只靠交付表续跑。若所有样品均无可用候选 MAG，本版会在汇总处停止。
