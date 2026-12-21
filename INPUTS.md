# 样品表与项目配置

[返回 README](README.md) · [结果导航](OUTPUTS.md) · [已完成项目补跑](CONTIG.md)

## 1. 建立项目

软件目录保留通用代码。每个项目在独立工作目录放 `project.yml`、`samples.tsv` 和自己的数据目录。`site.yml` 保存服务器上的 Conda、工具与数据库路径，同一服务器可复用。下面从软件根目录执行，示例路径按实际位置替换。

```bash
APP="$PWD"
PROJECT="$HOME/bioflow_demo"
SITE="$APP/deployment_plan/site.yml"
mkdir -p "$PROJECT/reads"
cp -n project/project.yml project/samples.tsv "$PROJECT/"
```

填写真实路径后再做预检。示例文库没有附带测序数据。

## 2. 填写样品表

每行一个文库。`project/samples.tsv` 是可复制的模板，使用制表符和 UTF-8。若使用 Excel，将 `samples` 改为 `samples.xlsx` 并把工作表命名为 `samples`。第一行是表头，禁止合并单元格和公式。编号建议设为文本。前九列保留列名，值按规则可留空。最后五列为选填扩展列，兼容原九列模板。

| 列 | 填写方式 | 示例 |
|---|---|---|
| `sample_id` | 生物样品 ID。同一个样品的不同文库可以重复，独立平行样品使用不同 ID | `Reactor01` |
| `library_id` | 全项目唯一的文库 ID，是矩阵列名。建议以 DNA、RNA 等标记区分，避免以 `_U1` 或 `_U2` 结尾，这两个后缀用于孤端任务 | `Reactor01_DNA` |
| `data_type` | 短读长双端 DNA、双端 RNA、Nanopore、PacBio HiFi | `DNA_PE`、`RNA_PE`、`ONT`、`HIFI` |
| `file1` | 必填。双端 R1 或长读长文件，按项目工作目录解析相对路径 | `reads/R01_D_R1.fastq.gz` |
| `file2` | 双端 R2 必填。长读长留空 | `reads/R01_D_R2.fastq.gz` |
| `strandedness` | 仅 RNA 填，依据建库记录选择。`unknown` 可登记，完整运行前必须确认 | `unstranded`、`forward`、`reverse` |
| `input_stage` | `raw` 原始输入，`clean` 已质控，`non_rrna` 仅用于已去 rRNA 的 RNA。`unknown` 或空值不能直接执行 | `raw` |
| `assembly_group` | 仅 DNA_PE，启用联合组装时，同组文库共用一个名。空值按 sample_id 组装 | `Group1` |
| `notes` | 原始备注，可空 | `第二批` |
| `sample_code` | 可空。2–6 位，字母开头，使用英文字母和数字，转为大写。一个样品对应一个代码 | `A1` |
| `quality_note` | 可空。记录客户质量报告信息，不更改过滤阈值，不自动排除样品 | `未提供报告` |
| `concentration_ng_ul` | 选填，原液浓度，ng/µL | 1.25 |
| `volume_ul` | 选填，回收体积，µL | 20 |
| `total_ng` | 选填，实测总量，ng | 25 |

可选数字请填写非负有限数。缺失时留空。reports/sample_quality.tsv 单列浓度乘体积的计算值，实测量与计算值偏差超过 1% 时提示 check_total，仅用于核对录入，不做样品剔除或绝对定量。

`sample_id`、`library_id`、`assembly_group` 以英文字母或数字开头，可含点、下划线、短横线，不允许连续两个点。路径不要包含制表符、换行或逗号。一个文件不能重复用于不同文库。`.gz` 文件需真实压缩。

同一样品的 DNA 与 RNA 可这样填写。下表为展示而省略部分空列，实际表格请保留模板列名。

| sample_id | library_id | data_type | file1 | file2 | strandedness | input_stage | sample_code |
|---|---|---|---|---|---|---|---|
| Reactor01 | Reactor01_DNA | DNA_PE | reads/R01_D_R1.fastq.gz | reads/R01_D_R2.fastq.gz | | raw | A1 |
| Reactor01 | Reactor01_RNA | RNA_PE | reads/R01_R_R1.fastq.gz | reads/R01_R_R2.fastq.gz | reverse | raw | A1 |
| Reactor02 | Reactor02_DNA | DNA_PE | reads/R02_D_R1.fastq.gz | reads/R02_D_R2.fastq.gz | | clean | B1 |

`reverse` 仅为示例。样品代码留空时按样品首次出现顺序生成 A1、B1 到 Z1，再到 A2、B2，跳过已指定代码。跨项目比对时请显式填写，避免重新排序后变号。最终以 `reports/samples.resolved.tsv` 为准。

## 3. 修改 project.yml

建议从完整模板逐项改。以下只展示常改项，示例里的文库名对应上表。使用空格缩进，布尔值用小写 `true` 和 `false`，不要给数字、布尔值加引号。避免重复一级键。

```yaml
schema_version: 1
samples: samples.tsv
run_id: run05
output_dir: results
contigs:
  enabled: true
assembly:
  coassembly: false
  min_contig_length: 500
binning:
  coverage: all_dna
annotation:
  eggnog: true
  interproscan: true
quantification:
  dna: true
rnaseq:
  enabled: true
  remove_rrna: true
  reference: dereplicated_mags
  salmon: true
activity:
  pairs:
    Reactor01_RNA: Reactor01_DNA
  minimum_dna_tpm: 0
```

| 配置 | 含义与选择 |
|---|---|
| `run_id`、`output_dir` | 结果位于项目内的 `<output_dir>/<run_id>/` 和 `<output_dir>/<run_id>_contig/`。换代码、参考或关键参数请使用新的 run_id |
| `contigs.enabled` | 默认 true，完整运行时在 MAG 主线后启动全 contig 分析。false 只保留主线，不会改成在 MAG 上做功能注释和 Salmon |
| `resources`、`scheduler` | 默认普通任务 16 线程、128 GiB，总预算 32 线程、256 GiB，`max_tasks: 1`。核对服务器实际资源。工具内部线程数可能不同 |
| `task_resources` | 按工具分别指定 `threads` 和 `memory_gb`。普通任务和任何单个工具的预留均不得超过调度总预算 |
| `qc.keep_unpaired` | 默认保留 fastp 产生的孤端 reads。输入已清洗的双端文件时，无法恢复上一步已丢弃的孤端 |
| `assembly`、`polishing` | 默认 metaSPAdes 单样品组装，可选 megahit。`min_contig_length` 为进入后续分析的长度下限。ONT 模式应按实际数据确认。长读长纠错限同一样品 |
| `binning.coverage` | `all_dna` 对各组装使用全部 DNA_PE 文库，`same_sample` 仅用组装来源样品，或填 DNA library_id 列表。它控制分箱深度，独立于最终基因定量 |
| `semibin` | 预训练模式的 coverage 需为 `same_sample`，默认环境 wastewater，按实际样品核对 |
| `mag` | 模板完整度 50、污染度 10、dRep 二级 ANI 0.95。`taxonomy` 控制 GTDB-Tk |
| `annotation` | 全 contig 目录的两个功能注释工具可分别关闭。InterProScan 启用时需另备本体和数据库。两个目录都保留 CDS 聚类，默认一致性 0.95、双向覆盖 0.90。请保留 `cdhit: true` |
| `quantification.dna` | 完整流程保持 true。DNA_PE 用于基因定量，长读长文库不作 Salmon 输入 |
| `rnaseq` | 无 RNA 可设 `enabled: false`，完整分析仍用 `--until rnaseq` 启动。`reference: dereplicated_mags` 是 MAG 主线的固定配置。全 contig 分支自行选择对应参考，无需改成 contig。保留 `salmon: true` |
| `rnaseq.strandedness` | 可用 `{Reactor01_RNA: reverse}` 按文库覆盖样品表。优先读取此处明确填写的值 |
| `activity.pairs` | RNA 文库 ID 对应 DNA 文库 ID，按真实配对填写，未配对用 `{}`。相对指标为 RNA TPM 除以 DNA TPM，分母小于等于指定下限时记 NA |

## 4. 正式运行前

在已安装 Python 3.10+ 和 PyYAML 的 launcher 环境执行。`validate` 检查文件表，`plan` 展开任务，`doctor` 检查软件环境与配置。三步均通过后再按 README 的后台命令运行。

```bash
bash "$APP/RUN.sh" validate --workdir "$PROJECT" --site "$SITE" --check-files
bash "$APP/RUN.sh" plan --workdir "$PROJECT" --site "$SITE" --until rnaseq
bash "$APP/RUN.sh" doctor --workdir "$PROJECT" --site "$SITE" --until rnaseq
```

正式运行前对照 `reports/plan.json` 和 `reports/contig_plan.json`。前者有 MAG 预测、聚类、比对及 CoverM，后者有功能注释、Salmon 和全 contig RNA 比对。提前停在 `--until annotation` 只完成 MAG 侧基因预测和聚类。
