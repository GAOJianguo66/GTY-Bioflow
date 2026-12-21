# GTY Bioflow 0.5.3

作者 Tianyu Gao（高天宇） · [GitHub](https://github.com/GAOJianguo66) · [引用信息](CITATION.cff) · [版本变更](CHANGELOG.md) · [全 contig 补跑与硬盘交付](CONTIG.md)

## 软件功能

GTY Bioflow 面向多样品宏基因组和宏转录组项目。可以只处理 DNA，也可以加入 RNA 文库，比较同一基因簇在不同样品中的 DNA 丰度和 RNA 表达量。

| 想了解什么 | 软件提供的结果 |
|---|---|
| 各样品拼出了哪些序列 | 质控、组装、长度过滤后的 contig 和样品来源 |
| 哪些基因组可以恢复 | 多工具分箱、MAG 质量评估、去冗余、分类和覆盖度 |
| 全部组装序列中有哪些功能 | 跨样品非冗余基因目录、功能注释、DNA 和 RNA 定量矩阵，包含未分箱 contig 上的基因 |
| 某个 MAG 携带哪些基因 | 每个代表 MAG 的 contig、CDS、蛋白、聚类成员和全目录关联表 |
| RNA 读段落在哪里 | 分别以全 contig 和代表 MAG 为参考的 BAM、索引及统计 |

可分阶段运行，并在中断后复用已完成的任务。准备项目时查看[样品表与 project.yml 填写指南](INPUTS.md)，交付时查看[输出文件与检索指南](OUTPUTS.md)。

## 0.5.3 使用提示

已有任务请继续使用原版本及原配置。新版本会改变任务签名，开始新项目时使用新目录和新 run_id。当前调度策略和默认聚类阈值保持不变。

从软件目录运行以下只读命令，查看主流程和已建立计划的全 contig 分支。

```bash
python3 status.py /项目路径/results/run05
```

统计依据 plan.json、state.json 和最近一次调度记录。empty 单列，running 表示上次写入的状态，异常断电后需核对进程。串行补跑发生错误时，未执行的任务显示为 pending。

功能定量只使用全 contig 目录。查看 [每个 MAG 的注释和交付目录](OUTPUTS.md)、[空文库处理](QUANTIFICATION_METHODS.md) 和 [硬盘导出](CONTIG.md)。默认交付筛选与聚类记录，候选基因组 FASTA 按需添加。

## 如何引用

如果使用 GTY Bioflow 处理了论文中的数据，请注明实际使用的版本。以 v0.5.3 为例，方法部分可写为

> Metagenomic and metatranscriptomic data were processed using GTY Bioflow (v0.5.3), a custom analysis workflow developed by Tianyu Gao and available at https://github.com/GAOJianguo66/GTY-Bioflow/tree/v0.5.3.

**请同时引用实际使用的分析工具和数据库的原始文献。** 默认启用 `report.references: true`。完整分析后，请合并以下两处文献清单，去重并按实际分析步骤核对。

| 分析范围 | 文献目录（默认输出路径） |
|---|---|
| 主流程，包括质控、组装、分箱及 MAG 分析 | `results/<run_id>/reports/` |
| 全 contig 分支，包括功能注释和基因定量 | `results/<run_id>_contig/reports/` |

每个目录的 `references.txt` 可直接阅读，`references.ris` 可导入 EndNote 或 Zotero。清单依据成功任务中调用的工具生成，可能未覆盖全部数据库及依赖。请按所用数据库版本补充相应引文。

## 生信处理流程

### 从组装到 MAG 和全 contig 基因目录

```mermaid
flowchart TD
    D["DNA 文库质控"] --> A["组装及长度过滤"]
    A --> C["所有样品保留的 contig"]
    C --> B["MetaBAT2 / MaxBin2 / SemiBin2"]
    B --> H["DAS Tool 汇总候选 MAG"]
    H --> Q["CheckM2 质量评估与 dRep 筛选"]
    Q --> M["代表 MAG"]
    M --> T["GTDB-Tk 分类"]
    M --> P["MAG 基因预测与 CDS 聚类"]
    P --> F["按 MAG 保存全部 CDS、蛋白和簇成员"]
    C --> G["全 contig 基因预测与跨样品 CDS 聚类"]
    G --> L["按原 contig、坐标和链关联基因"]
    P --> L
    L --> V["基因簇、样品和 MAG 来源表"]
```

图中的箭头表示数据来源。程序先导出 MAG 结果，再从组装阶段保留的全部 contig 建立跨样品基因目录。未分箱的 contig 和未入选代表 MAG 的 contig 仍参与基因预测。若所有样品都没有可用候选 MAG，当前版本会在汇总时停止。

### 功能注释、基因定量与 RNA 回贴

**全项目只有一套 Salmon 基因定量参考。** DNA 和 RNA 分别使用同一批全 contig 代表 CDS。功能注释使用与这些 CDS 对应的代表蛋白。MAG 保留自己的聚类成员供追溯和蛋白检索。

```mermaid
flowchart TD
    G["全 contig 基因预测与 CDS 聚类"] --> P["代表蛋白"]
    P --> E["eggNOG-mapper / InterProScan"]
    G --> C["代表 CDS"]
    C --> S["Salmon 基因定量"]
    D["质控后 DNA reads"] --> S
    R["质控及按需去 rRNA 后的 RNA reads"] --> S
    S --> T["DNA 与 RNA 基因矩阵"]
    R --> A["Bowtie2 回贴全 contig"]
    A --> B["RNA 对 contig 的 BAM"]
    R --> M["Bowtie2 回贴代表 MAG"]
    D --> M
    M --> H["按文库保存 MAG 比对 BAM"]
    H --> V["CoverM 汇总 MAG 丰度和转录贡献"]
```

Salmon 直接读取处理后的 reads。两种 RNA 回贴使用不同的参考坐标，两个 BAM 不能相加，也不会传给 Salmon。CoverM 的每行对应基因组，Salmon 的每行对应代表基因。详见[流程细节](WORKFLOW.md)和[定量定义](QUANTIFICATION_METHODS.md)。

查看计划时请留意上级目录。全 contig 分支沿用了内部任务名 `cdhit_mags`。例如 Salmon 的参考是 `run05_contig/tasks/cdhit_mags/genes.fna`，可在 `run05/reports/contig_plan.json` 中核对。

CD-HIT-EST 默认以核酸一致性 95%、双向覆盖 90% 聚类。蛋白 ID 与成员 CDS 对应，未另做蛋白相似性聚类。功能注释只取全 contig 目录的代表蛋白，输入和实际执行状态见 `run05_contig/deliver/annotation_inputs.tsv`。按 MAG 做蛋白家族检索时，使用 `run05/01_MAG/members/<MAG>/proteins.faa`，其中包含非代表成员。某个成员所属的簇有功能注释，并不保证每个成员都能独立命中。

## 安装与部署

**支持目标：Linux x86_64 服务器。部署入口需要 Python ≥3.10 和 Conda，以及可访问 conda-forge / bioconda 的网络。** 不自动安装 Conda，不修改系统 Python，不修改全局 `.condarc`，不覆盖已有环境。其他架构能否解析取决于软件包支持，不在本版验收范围。

### 1. 检查新服务器

解压后，在软件目录运行：

```bash
bash DEPLOY.sh scan --out deployment_check
```

可在同一命令添加 `--conda /实际路径/bin/conda`。默认依次使用 `CONDA_EXE`、PATH 中的 conda。

| 输出 | 用途 |
|---|---|
| `deployment_check/tool_versions.tsv` | 当前 PATH 和相关 Conda 环境的软件路径、版本命令输出、探测状态 |
| `deployment_check/package_comparison.tsv` | 每个环境中主要软件的实际版本、目标版本，match / different / missing |
| `deployment_check/inventory.json` | 全部包清单、完整探测输出、当前激活环境、候选环境 |
| `deployment_check/site.candidate.yml` | 唯一版本匹配的环境自动填入；不确定项标为 MISSING |

scan 是审计操作，退出码 0 表示扫描完成，**不代表软件或数据库齐全**。工具 help/version 的非零退出码按清单允许值处理，原始输出全部保留。工具从其他环境 PATH 泄漏时标为 probe_failed。Conda 包版本匹配不等于所有工具运行成功，仍需查看 tools 状态和项目 doctor。

如果 InterProScan 不在 PATH，添加 `--interproscan /实际路径/interproscan.sh`，结果记录在 inventory.json。候选配置的数据库和 InterProScan 路径必须编辑；已有环境可以手动复用，无须强制重装。不要把 MISSING 当作真实环境名。

### 2. 解析并安装固定版本环境

在软件目录运行以下两步。第一次只求解和生成计划，不创建 Conda 环境（Conda 可能更新自身索引缓存）：

```bash
bash DEPLOY.sh plan --prefix-root "$HOME/gty-bioflow-0.5/envs" --out deployment_plan
```

只有全部求解成功，才执行：

```bash
bash DEPLOY.sh install --plan deployment_plan/plan.json
```

每个角色分别建立环境，不修改原来的 bfbin、afbin 等。清单为 `deployment/manifest.json`，对应可审阅的环境 YAML 位于 `deployment/environments/`（安装器以 manifest 为准），主要科学软件版本来自 run03 记录；launcher 的 Python/PyYAML 是本版选择的运行依赖。InterProScan profile 只安装 Java 11、Perl 和 Python 运行依赖，**不包含 InterProScan 本体及其数据库**。

版本不存在或依赖冲突时停止，详见 `deployment_plan/*.solve.json`。不会悄悄换成最新版。确需调整时复制 manifest，明确修改版本和对应 specs，以 `--manifest /路径/自定义.json` 重新生成计划。所有 profile 默认都安装；可以用 `--profiles launcher,assembly,rrna` 部署部分角色，但未安装角色不能运行相应步骤。

安装日志为 `*.install.log`，实际包锁为 `*.explicit.txt`，实际软件探测为 `*.tools.json`。主软件版本固定；传递依赖在服务器上解析，安装后导出准确 build/URL。因此本包**不是离线环境包，也不保证重新求解得到完全相同的所有依赖**。explicit 文件仅适合相同平台重建，分享前检查其中是否包含私有源令牌。

安装中断：重新执行相同 install 命令，会核查并保留有完成记录的环境；未确认的部分安装目录会被拒绝，不自动删除。核实后由管理员处理，或改用新的 prefix-root 和新的 plan 输出目录。不要同时对同一计划/环境执行多个安装进程。

### 3. 配置服务器数据库

编辑 `deployment_plan/site.yml`（JSON 写法也是合法 YAML）：

- `databases.eggnog`：eggNOG 数据库目录。
- `databases.gtdbtk`：与安装的 GTDB-Tk 版本兼容的参考库目录；记录 release。
- `databases.checkm2`：CheckM2 DIAMOND 数据库文件，或依据已正确配置的环境设为 null。
- `databases.sortmerna`：rRNA 参考 FASTA 文件的绝对路径列表。
- `executables.interproscan`：单独安装的 InterProScan 5.73-104.0 的 interproscan.sh 绝对路径。

安装器不自动下载大型数据库，不接受 /CHANGE_ME 路径用于正式运行。数据库准备、数据库与工具版本兼容性以及 InterProScan 官方自检应在新服务器完成。GTDB release、eggNOG 数据库版本和 InterPro 成员库版本改变会影响结果，即使主软件版本相同。

也可以使用扫描后编辑好的 site.candidate.yml。`site.yml` 保存**服务器安装配置**；`project.yml` 保存**项目样本、参数和资源配置**，二者用途不同。

## 运行自己的项目

### 1. 准备输入

将 [project.yml](project/project.yml) 和 [samples.tsv](project/samples.tsv) 复制到独立的项目目录，按[输入指南](INPUTS.md)填写文库路径、数据类型、链特异性、样品配对和资源预算。新项目使用独立的 `run_id`。以下示例使用模板中的 `run05`。

在项目根目录打开 Bash，修改软件目录和 launcher 路径。以下命令共用这些变量，重新登录后请重新设置。

```bash
APP=/opt/GTY_Bioflow_v0.5.3
export GTY_PYTHON="$HOME/gty-bioflow-0.5/envs/launcher/bin/python"
SITE="$APP/deployment_plan/site.yml"
ARGS=(--workdir "$PWD" --config project.yml --site "$SITE")
UNTIL=rnaseq
```

### 2. 用 `--until` 选择终点

`--until` 指定最后执行的阶段，包含该阶段和此前启用的步骤。省略时默认使用 `rnaseq`。例如只想先看组装结果，在下方预检和运行前设置 `UNTIL=assembly`。

| 参数值 | 这一阶段新增的工作 |
|---|---|
| `qc` | 按输入状态质控或复用已处理的读段 |
| `assembly` | 组装、整理和过滤 contig |
| `binning` | 分箱和 DAS Tool 整合 |
| `mag` | 汇总候选 MAG、CheckM2、dRep、构建代表参考及按配置分类 |
| `annotation` | 代表 MAG 的基因预测、蛋白整理和 CDS 聚类，尚未执行全 contig 功能注释 |
| `quant` | DNA 回贴代表 MAG 和 CoverM 汇总，尚未执行 Salmon |
| `rnaseq` | 按配置处理 RNA 并回贴 MAG，随后启动全 contig 分支，进行功能注释、Salmon 定量和全 contig RNA 回贴 |

**只有 DNA 的完整项目也选 `rnaseq`。** 无 RNA 时跳过 RNA 相关任务。全 contig 分支需要启用 `contigs.enabled` 和 `quantification.dna`，并有可用的代表 MAG。`contigs.enabled: false` 只跑 MAG 主线，不会运行 Salmon、eggNOG-mapper 或 InterProScan。`rnaseq.reference` 保持 `dereplicated_mags`，全 contig 回贴由后续分支添加。

### 3. 查看计划与预检

可先生成计划，核对阶段和任务。此命令不执行分析。

```bash
bash "$APP/RUN.sh" plan "${ARGS[@]}" --until "$UNTIL"
```

单独执行预检，检查输入、环境和数据库配置。出现 `BLOCK` 时先看 `results/run05/reports/preflight.json`，修正后重新预检。

```bash
bash "$APP/RUN.sh" doctor "${ARGS[@]}" --until "$UNTIL"
```

### 4. 正式运行

预检通过后后台启动。日志保存在项目根目录，记录的 PID 用于检查本次进程。

```bash
LOG="run_$(date +%Y%m%d_%H%M%S).log"
nohup bash "$APP/RUN.sh" run "${ARGS[@]}" --until "$UNTIL" \
  > "$LOG" 2>&1 < /dev/null &
echo "PID=$! LOG=$LOG"
tail -f "$LOG"
```

按 Ctrl+C 退出 `tail` 只会停止查看日志。看到 `Completed requested stages` 表示本次指定范围已完成。完整分析还可核对 `results/run05_contig/deliver/summary.json`。

### 5. 分阶段继续与断点续跑

**已正常跑完中间阶段**时，沿用原项目目录、配置、软件版本和 `run_id`。例如从组装继续到完整分析，先扩大预检范围。

```bash
UNTIL=rnaseq
bash "$APP/RUN.sh" doctor "${ARGS[@]}" --until "$UNTIL"
```

通过后执行普通运行命令，程序会检查并跳过已完成的任务。

```bash
nohup bash "$APP/RUN.sh" run "${ARGS[@]}" --until "$UNTIL" \
  > "continue_$(date +%Y%m%d_%H%M%S).log" 2>&1 < /dev/null &
```

**运行中断或任务失败**时，确认原进程已退出，查看 `results/run05/tasks/<任务名>/command.log` 和 `state.json`。排除故障后将 `UNTIL` 设为原目标，再执行以下命令。不要与上面的正常继续命令同时运行。

```bash
nohup bash "$APP/RUN.sh" run "${ARGS[@]}" --until "$UNTIL" --retry-failed \
  > "retry_$(date +%Y%m%d_%H%M%S).log" 2>&1 < /dev/null &
```

续跑以任务为单位。`SKIP` 表示已成功且签名、输出指纹通过核对。主线将未完成的非空任务目录移至 `failed_archive/` 后重跑该任务。全 contig 分支独立核对并归档自己的未完成任务，日志在 `results/run05_contig/tasks/` 下。请保留任务目录、输入、状态文件和配置。若成功任务的代码、命令、输入或输出发生变化，使用新的 `run_id`。旧版本项目请用原版本续跑，已完成项目的补跑方式见 [CONTIG.md](CONTIG.md)。

## 输出与验证

以 `results/run05/` 和 `results/run05_contig/` 为例。表中路径相对 `results/`。

| 结果 | 入口 |
|---|---|
| 全部通过长度过滤的 contig | `run05_contig/tasks/all_contigs/reference.fa` |
| 全部预测 CDS 和对应蛋白 | `run05_contig/tasks/genes_mags/genes.fna`、同目录 `proteins.clean.faa` |
| 唯一的功能注释和 Salmon 定量目录 | `run05_contig/deliver/`，先看 `functional_relations.tsv`、`dna_TPM.tsv` 与 `rna_TPM.tsv` |
| RNA 回贴全 contig 的 BAM 清单 | `run05_contig/deliver/rna_mapping.tsv` |
| 代表 MAG 质量、分类与丰度 | `run05/01_MAG/MAG_integrated.tsv` |
| 每个代表 MAG 的 contig、基因、蛋白及聚类归属 | `run05/01_MAG/members/index.tsv` 和 `members/<MAG>/` |
| 候选 MAG 与 contig 及预测基因 | `run05_contig/deliver/candidate_contig_genes.tsv` |
| MAG 基因与全 contig 代表基因的对应 | `run05_contig/deliver/MAG_gene_links.tsv` |

查看 `results/<run_id>/RESULTS_README.md` 及 `results/<run_id>_contig/deliver/OUTPUTS.md`。运行未全部成功时，不能把缺少最终导出误认为结果为空。详细结果及调度逻辑见 [WORKFLOW.md](WORKFLOW.md)，定量方法见 [QUANTIFICATION_METHODS.md](QUANTIFICATION_METHODS.md)。

```bash
python check_outputs.py /项目路径/results/run05
python -m unittest discover -s tests -v
```

本版不是新的资源优化算法；CPU/内存仍为原有调度预算，不会自动读取其他用户作业的未来资源占用。软件安装成功也不证明真实数据分析正确。测试范围见 [VALIDATION.md](VALIDATION.md)。

## 代码生成与修改说明

本项目代码由 OpenAI GPT 根据项目设计者提出的需求生成与修改，项目设计者负责提出分析流程、功能需求及参数要求。GPT 参与不代表 OpenAI 对本项目或分析结果的认证。实际运行结果需由使用者核验。

Code in this project was generated and modified by OpenAI GPT based on requirements provided by the project designer. GPT involvement does not imply endorsement or certification by OpenAI.

## 部署参考

- Bioconda 官方配置：https://bioconda.github.io/
- Conda create：https://docs.conda.io/projects/conda/en/stable/commands/create.html
- Conda list / explicit：https://docs.conda.io/projects/conda/en/stable/commands/list.html
- InterProScan 5 安装要求：https://interproscan-docs.readthedocs.io/en/v5/UserDocs.html
