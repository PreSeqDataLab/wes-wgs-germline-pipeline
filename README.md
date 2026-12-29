# wes-wgs-germline-pipeline

基于 Nextflow DSL2 构建的临床遗传病胚系 WES/WGS 分析流程原型。

## 背景

本项目面向疑似孟德尔遗传病的胚系短读长 WES/WGS 分析。包括读段质控、比对、去重、变异检测、注释与临床解读

> 状态：研究/教学原型（v1.0.0）。不是临床诊断流程，未完成临床性能验证。

## 手册

### 环境要求

- Nextflow `>=24.10.0`
- Pixi：开发、测试与流程运行环境管理
- Python 3.12+：临床解读层脚本仅使用标准库
- 参考资源：GRCh38 FASTA/`.fai`/`.dict`、BWA/BWA-MEM2 索引、`--target_bed`（WES）、
  VEP cache 或 GTF，以及可选的 dbSNP/known indels

### 安装

```bash
git clone https://github.com/PreSeqDataLab/wes-wgs-germline-pipeline.git
cd wes-wgs-germline-pipeline
pixi install -e <ENV_NAME>
```

将 `<ENV_NAME>` 替换为项目 `pyproject.toml` 中定义或你自行创建的 Pixi 环境名。

### 运行流程（`--step predict`）

FASTQ → 输入校验 → FastQC/fastp → 比对/去重/BQSR → 覆盖度 QC → HaplotypeCaller GVCF →

GenomicsDBImport/GenotypeGVCFs → bcftools norm → 过滤 → 可选 VEP → 临床解读/报告 → MultiQC

```bash
pixi run -e <ENV_NAME> nextflow run . \
  --step predict \
  --input samplesheet.csv \
  --assay wes \
  --fasta /path/to/reference/GRCh38/Homo_sapiens.GRCh38.dna.primary_assembly.fa \
  --fai /path/to/reference/GRCh38/Homo_sapiens.GRCh38.dna.primary_assembly.fa.fai \
  --dict /path/to/reference/GRCh38/Homo_sapiens.GRCh38.dna.primary_assembly.dict \
  --bwa_index /path/to/reference/GRCh38/bwa_index \
  --target_bed /path/to/reference/GRCh38/IDT_xGen_V2.bed \
  --vep_cache /path/to/vep_cache \
  --vep_cache_version 116 \
  --panel examples/panel_genes.txt \
  --gene_constraint examples/gene_constraint.tsv \
  --outdir <OUTDIR>
```

将 `<OUTDIR>` 替换为实际结果输出目录。

WGS 只需把 `--assay wes --target_bed ...` 换成 `--assay wgs`，QC 阈值、检测区间与联合分型行为
会自动切换。

可选功能：

- `--aligner bwa-mem2`：使用 BWA-MEM2 替代 BWA-MEM；两种比对器使用相同参数（`-K 100000000 -Y -R '<RG>'`）
- `--build_index`：根据 `--fasta` 自动构建比对索引
- `--run_bqsr`：启用 GATK4 BaseRecalibrator + ApplyBQSR（需要 `--dbsnp`/`--dbsnp_tbi`，可选
  `--known_indels`/`--known_indels_tbi`）
- `--skip_variant_filter`：跳过 GATK4 VariantFiltration 硬过滤
- `--skip_vep`：跳过 VEP 注释
- `--skip_clinical`：跳过临床解读与报告
- `--run_sv`：运行 Manta germline diploid SV 检测和 `SV_QC`；WES 需要 bgzip 的 `--sv_bed`
  与 `--sv_bed_tbi`，流程会自动附加 `--exome`
- `--run_peddy`：运行 Peddy 样本身份/亲缘/性别核对
- `--publish_alignments`：将最终坐标排序 BAM/BAI 发布到 `alignments/`，供 IGV 核查

### 输入

```csv
sample,fastq_1,fastq_2,assay,sex,status,family_id,mother_id,father_id,panel
PROBAND,/path/to/fastq/PROBAND_R1.fastq.gz,/path/to/fastq/PROBAND_R2.fastq.gz,wes,XY,affected,FAM001,MOTHER,FATHER,panel.txt
MOTHER,/path/to/fastq/MOTHER_R1.fastq.gz,/path/to/fastq/MOTHER_R2.fastq.gz,wes,XX,unaffected,FAM001,,,panel.txt
FATHER,/path/to/fastq/FATHER_R1.fastq.gz,/path/to/fastq/FATHER_R2.fastq.gz,wes,XY,unaffected,FAM001,,,panel.txt
```

- `sample`：样本唯一 ID；`fastq_1`/`fastq_2`：配对端 FASTQ（`.fastq.gz`/`.fq.gz`），predict 模式请使用绝对路径
- `assay`：`wes` 或 `wgs`（一次运行仅允许一种 assay）
- `sex`：`XX`/`XY`/`NA`（兼容 `female`/`male`/`F`/`M`/`2`/`1`）
- `status`：`affected`/`unaffected`/`unknown`（兼容 `case`/`control`/`0/1/2`）
- `family_id`/`mother_id`/`father_id`：家系关系；校验器会检查父母存在性、性别、家系一致性、
  自引用与环，并生成标准 PED 文件。无家系信息时按 singleton 处理。
- 同一批样本的多个 library × lane FASTQ 需先按样本拼接为一对 R1/R2（当前 samplesheet 中每个
  `sample` 只允许一行）
- 输入校验阶段会对每个 FASTQ 首条记录做快速检查：`@` 头、`+` 行、序列与质量长度一致、质量字符
  处于 Phred+33 可打印范围（ASCII 33–126），并在 R1/R2 首读段 ID 不一致或质量行异常时报告；
  不会扫描整个大文件

### 推荐公开测试数据

将示例中的 `/path/to/...` 替换为实际下载位置：

- **GIAB 基准样本与高置信区域**：[https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/)
- **1000 Genomes Project 数据**：[https://www.internationalgenome.org/data](https://www.internationalgenome.org/data)
- **NCBI GRCh38 参考基因组**：[https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/)
- **GATK 资源包（dbSNP、known indels 等）**：[https://gatk.broadinstitute.org/hc/en-us/articles/360035890811-Resource-bundle](https://gatk.broadinstitute.org/hc/en-us/articles/360035890811-Resource-bundle)
- **Ensembl VEP cache**：[https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html](https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html)

### WES 与 WGS 的差异

| 环节             | WES                                                                                                   | WGS                                                          |
| ---------------- | ----------------------------------------------------------------------------------------------------- | ------------------------------------------------------------ |
| 必需参考         | `--fasta --fai --dict --bwa_index`（或 `--build_index`）、`--target_bed`（可选 `--bait_bed`） | `--fasta --fai --dict --bwa_index`（或 `--build_index`） |
| 覆盖度 QC 主指标 | 靶向 mean depth、target ≥20x、target ≥30x、on-target rate、低覆盖靶区比例                           | 全基因组 mean depth、breadth ≥10x / ≥20x                   |
| 默认 QC 阈值     | target mean ≥30x、target ≥20x ≥95%、target ≥30x ≥80%、on-target ≥60%、低覆盖靶区 ≤5%           | mean ≥25x、breadth ≥20x ≥85%、breadth ≥10x ≥95%         |
| 变异检测区间     | `--target_bed`（或 `--intervals` 指定 padded targets）                                            | `--intervals` 未指定时由 `.fai` 自动生成全基因组 BED     |
| 联合分型         | `--merge-input-intervals` + 靶区间                                                                  | 全基因组区间                                                 |
| 可选 SV          | 需要 bgzip 的 `--sv_bed` + `--sv_bed_tbi`；附加 `--exome`                                       | 全基因组 Manta；输出 `variants/sv/qc/` 摘要                |
| 质控实现         | Mosdepth + Picard CollectHsMetrics                                                                    | Mosdepth + 全局深度分布                                      |

默认阈值来自常见临床经验，可通过 `--coverage_*` 参数覆盖；不是法规标准，也不应在没有本地验证的
情况下直接作为临床放行阈值。

### 临床解读层

#### 家系遗传模式过滤

- 过滤规则：`FILTER=PASS`（默认，可用 `--allow_filtered` 调整）、`QUAL>=20`、编码/剪接后果、
  `gnomAD AF<=0.01`（`--max_af`）、可选基因面板；若存在 `DP`/`GQ`，要求 affected 样本满足
  `DP>=10`、`GQ>=20`；排除原因计数写入 `filter_summary.json`
- 基于 PED 父母基因型判定遗传模式：`de_novo`、`de_novo_homozygous`、
  `autosomal_recessive_homozygous`、`compound_het_biparental`、
  `compound_het_de_novo_plus_inherited`、`compound_het_unphased`、
  `dominant_inherited_affected_parent`、`x_linked_maternal_carrier`、`x_linked_de_novo`、
  `y_linked_paternal`、singleton 等
- 复合杂合：同一家系、同一 affected 样本、同一基因出现 ≥2 个通过过滤的杂合变异，且父母来源
  符合反式兼容时标记 `compound_het_biparental`；无法确定相位时标记 `compound_het_unphased`
  并要求 `REQUIRES_PHASE`
- De novo 质量过滤：按孩子/父母 DP 与 GQ、父母 AD 中 ALT 读段数、孩子 ALT 等位基因比例
  （默认 0.3–0.7，DP 上限 120，父母 GQ ≥20）评估，输出 `DE_NOVO_QUALITY`
  （`pass`/`fail`/`uncertain`/`not_de_novo`）与 `DE_NOVO_QC_NOTES`；参数可通过
  `--de_novo_max_dp`、`--de_novo_min_ab`、`--de_novo_max_ab`、`--min_parent_gq`、
  `--keep_de_novo_failed` 调整；启发式过滤不替代 TrioDeNovo 评分、IGV 与 Sanger 验证
- VEP 注释转录本优先选择 MANE Select / MANE Plus Clinical，其次 `CANONICAL=YES`，再按后果
  严重程度选择

#### ACMG/AMP 风格分级

实现 Richards et al. 2015 组合规则的一个透明子集，只使用当前输入可推导的证据：

| 证据代码  | 触发条件（简化）                                                                            | 强度                       |
| --------- | ------------------------------------------------------------------------------------------- | -------------------------- |
| PVS1      | LoF（stop_gained/frameshift/经典剪接/start_lost 等）且基因在 constraint 中为 LoF-intolerant | Very Strong                |
| PS2       | de novo 且 `--confirmed-parentage`                                                        | Strong                     |
| PM6       | de novo 但未确认亲缘（默认）                                                                | Moderate                   |
| PM2       | gnomAD AF ≤ 0.0001 或缺失                                                                  | Moderate                   |
| PP3       | REVEL ≥ 0.7；或 REVEL 缺失时 CADD ≥ 25（或 REVEL 0.5–0.7 且 CADD ≥ 25）                 | Supporting                 |
| PP1       | 家系 ≥2 个 affected 且符合共分离模式（非 de novo）                                         | Supporting                 |
| BA1 / BS1 | AF > 5% / > 1%                                                                              | Standalone / Strong benign |
| BP4       | REVEL ≤ 0.15（或 REVEL 缺失时 CADD ≤ 15）                                                 | Supporting benign          |

输出 `ACMG_CLASS`、`ACMG_EVIDENCE`、`ACMG_RULE`、`ACMG_NOTES` 与 `PRIORITY_RANK`。ClinVar
分类仅作为外部证据展示，不会直接决定分级；缺失 gene constraint 时不应用 PVS1。

#### 变异 QC 与结构变异 QC

- `VARIANT_QC`：输出 `variants/qc/<case>.variant_qc.json` 与 `.md`，包含 Ti/Tv、变异类型
  计数、novel 比例（存在已知性注释时）、每样本基因型计数（`het`、`hom_alt`、`hemi_alt`、
  `hom_ref`、`missing`、`het_hom_ratio`）及按后果分类
- `SV_QC`：对 Manta `diploid_sv.vcf.gz` 生成 `variants/sv/qc/<sample>.sv_qc.json` 与 `.md`，
  汇总 DEL/DUP/INV/BND/INS 计数、FILTER 分布、SV 大小分箱与基因型状态
- SV 分支尚未接入 VEP 注释、临床报告、ACMG/ClinGen CNV 评分或家系遗传模式判定；候选 SV 需结合
  IGV 与正交方法验证

#### IGV 目视核查

`--publish_alignments` 将最终坐标排序 BAM/BAI 发布到 `alignments/`，可在 IGV Desktop/Web App
中加载该 BAM 与 `variants/filtered/` 或 `variants/annotated/` 下带 `.tbi` 的 VCF，核查覆盖深度、
等位基因比例、链均衡、低 MAPQ 读段、软剪切/indel 末端、旁系同源区域与变异簇。IGV 核查结论需
记录并配合正交验证，不能替代临床诊断。

#### 报告

`clinical_report.py` 生成自包含的 `clinical.report.html`、`clinical.report.md` 与
`clinical.report_data.json`，包含 QC 状态、失败检查项、按优先级排序的候选变异表、证据与备注、局限性
与出处；所有字段做 HTML 转义；`--demo` 自动添加“合成数据”横幅。

### 输出目录

```text
results/<run>/
├── pipeline_info/                   # software_versions.yml、trace/report/timeline/dag 与 provenance
├── input/
│   ├── validated_samplesheet.csv
│   ├── family.ped
│   └── validation_summary.json
├── qc/
│   ├── fastqc/
│   ├── fastp/
│   ├── markduplicates/
│   ├── mosdepth/
│   ├── hsmetrics/                   # WES
│   ├── coverage/                    # <sample>.coverage_qc.json
│   ├── peddy/                       # 可选
│   └── multiqc/
├── alignments/                      # 可选（--publish_alignments）
├── variants/
│   ├── gvcf/
│   ├── raw/
│   ├── normalized/
│   ├── filtered/
│   ├── annotated/
│   ├── qc/                          # <case>.variant_qc.json/.md
│   └── sv/                          # 可选 Manta SV + qc/<sample>.sv_qc.json/.md
└── clinical/
    ├── filter/                      # clinical_candidates.tsv、filter_summary.json
    ├── acmg/                        # acmg_variants.tsv、acmg_summary.json
    └── report/                      # clinical.report.html/.md/.json
```

## 参数

完整参数定义与校验规则见 [nextflow_schema.json](nextflow_schema.json)。主要参数：

| 参数                                   | 默认值          | 说明                                           |
| -------------------------------------- | --------------- | ---------------------------------------------- |
| `--step`                             | `predict`     | 当前只支持 `predict`                         |
| `--input`                            | `null`        | `--step predict` 的 samplesheet CSV          |
| `--assay`                            | `null`        | `wes` 或 `wgs`                             |
| `--fasta` / `--fai` / `--dict`   | `null`        | 参考序列及其索引/字典                          |
| `--bwa_index` / `--bwa_mem2_index` | `null`        | 预构建比对索引目录（或使用 `--build_index`） |
| `--target_bed` / `--bait_bed`      | `null`        | WES 靶区/探针 BED                              |
| `--vep_cache` / `--vep_gtf`        | `null`        | VEP 注释资源（或 `--skip_vep`）              |
| `--max_af`                           | `0.01`        | 临床层最大群体等位基因频率                     |
| `--min_dp` / `--min_gq`            | `10` / `20` | affected 样本最小深度/基因型质量               |
| `--skip_clinical`                    | `false`       | 跳过临床解读层                                 |
| `--run_sv` / `--run_peddy`         | `false`       | 启用 Manta SV / Peddy 检查                     |
| `--outdir`                           | `results`     | 输出目录                                       |

## 测试与验证

| 检查                                                                                                       | 结果                                                                                                                                                                                                     |
| ---------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `pytest -q tests`                                                                                        | **33 passed**（校验器与 FASTQ 首记录检查、覆盖度 QC 解析、VEP 转录本选择、变异 QC、SV QC、家系过滤、de novo 质量过滤、ACMG 规则、报告转义、hap.py 解析）                                           |
| `nextflow lint .`                                                                                        | **0 error**                                                                                                                                                                                        |
| `pixi run nextflow-test`                                                                                 | **成功**：运行完整 predict 流程冒烟测试，生成比对 QC、联合分型 VCF 与临床报告                                                                                                                                 |
| `nf-test`                                                                                                | **25 tests**（workflow、subworkflow 与 local module）                                                                                                                                              |
| GIAB 区域基准验证（NA12878/HG001 chr20，GIAB v4.2.1 高置信 BED，hap.py 0.3.15；历史预比对 BAM 入口已暂停） | SNP Recall 0.9948 / Precision 0.9922 / F1 0.9935；INDEL Recall 0.9875 / Precision 0.9900 / F1 0.9888；详见 [source/docs_backup/benchmark_na12878_chr20.md](source/docs_backup/benchmark_na12878_chr20.md) |

尚未完成的验证：真实数据 FASTQ 的规范化基准验证、全基因组/trio GIAB 基准测试、
临床队列敏感性/特异性/重复性评价。当前 ACMG 实现为透明子集；CNV、ROH/UPD、线粒体异质性、STR、
融合/可变剪接及 SV 临床解读属于后续工作。

## 开发

Pixi 任务定义在 `pyproject.toml`：

```bash
pixi run lint            # ruff check bin tests
pixi run format          # ruff format bin tests
pixi run test            # pytest tests/
pixi run hooks           # prek 提交前检查
pixi run nextflow-lint   # nextflow lint .
pixi run nextflow-test   # 运行内部冒烟测试
pixi run nf-test         # 全部 nf-test
pixi run check-versions  # 对比 Pixi 与模块环境中的工具版本
```

目录结构：

```text
wes-wgs-germline-pipeline/
├── main.nf                          # 入口
├── workflows/germline_wes_wgs.nf    # 顶层 workflow 编排
├── subworkflows/local/              # input_check、alignment_qc、germline_calling、clinical_interpretation
├── modules/nf-core/                 # 未修改的 nf-core 社区模块（MIT）
├── modules/local/                   # 项目自研包装模块
├── bin/                             # 纯标准库 Python 临床层脚本
├── conf/                            # 基础、模块与测试配置
├── assets/                          # 输入 schema、MultiQC 配置、上游许可记录
├── tests/                           # pytest 单元测试、nf-test 与 fixtures
├── examples/                        # 示例 samplesheet 与 panel
├── scripts/                         # 参考准备、演示与基准脚本
├── source/docs_backup/              # 架构、方法、验证与演示文档
├── nextflow.config                  # 默认参数与 profile
├── nextflow_schema.json             # 参数 schema
├── pyproject.toml                   # Pixi 环境与任务配置
├── pixi.lock                        # 依赖锁文件
└── .github/workflows/ci.yml         # CI：lint、pytest、Nextflow lint 与测试
```

## 许可与来源

项目代码采用 MIT License（见 [LICENSE](LICENSE)）。复用的 nf-core 社区模块保持未修改，均保留
上游 MIT 许可；逐模块来源、原始存档 SHA-256 与许可证文本记录在 [NOTICE](NOTICE) 与
`assets/upstream_metadata/`。

更多架构、方法、验证与基准说明见 [source/docs_backup/](source/docs_backup/)。关键方法引用：
Richards et al. 2015（ACMG/AMP）、McKenna et al. 2010（GATK）、Danecek et al. 2011
（VCF/bcftools）、McLaren et al. 2016（VEP）、Zook et al.（GIAB）、Pedersen et al.（Peddy）。
