# TCR-anchored detectability of rare T-cell subsets in FFPE spatial transcriptomics

**配套稿件**：*TCR-anchored assessment of rare T-cell subpopulation detectability in FFPE spatial transcriptomics: a cautionary case of MAIT-like cells in colorectal cancer*

本仓库收录该研究的全部分析代码、核心结果表/图、Methods 初稿、论文框架与系统检索查重报告。**不含 GEO 原始大文件**（需按 `data_index/GEO_INPUTS.tsv` 自行下载并放到 `MAIT_DATA_ROOT`）。

---

## 1. 一句话结论

以 canonical TCR（`TRAV1-2 + TRAJ33/12/20`，CDR3α `DSNYQLI`）为 ground truth，在配对的 scRNA/VDJ、Visium V2 与 Visium HD 8 µm 上量化 MAIT-like 细胞（约占 T 细胞 3%）的检出限与假阳性来源：signature 在单细胞层面 AUC 0.840，但在 FFPE 空间切片上无可靠热点；深度匹配后方向反转；RCTD 与 UCASpatial 风格反卷积均无法救援，而合成阳性对照证明算法本身可无偏检出 3% MAIT。→ 锅在**平台级转录本稀缺 + 背景/参考覆盖**，不在算法。

## 2. 输入数据（GEO，公开）

| Accession | 平台 | 用途 |
|---|---|---|
| GSE164522 | 10x 5' GEX + VDJ | TCR ground truth；78,647 productive TRA⁺，5,141 strict MAIT（6.5%），4,113 带 DSNYQLI |
| GSE280312 | 10x Flex GEX + VDJ（DTC 8 重复） | 独立 signature AUC 评估 + RCTD 参考（9,157 细胞，MAIT 404 / other_T 8,400 / Myeloid 324 / NK 29） |
| GSE280313 | Visium V2 FFPE CRC | P2CRC / P3NAT / P5NAT 空间诊断与 Moran's I |
| GSE280315 | Visium HD 8 µm FFPE CRC | P1CRC / P3NAT；8 µm bin → 4×4 聚合为 32 µm meta-bin |

详细文件名见 `data_index/GEO_INPUTS.tsv`。原始论文：Oliveira et al., *Nat Genet* 2025（PMID 40473992；GSE280318 及同系列）。

## 3. 环境

- Python 3.13.9：`numpy 2.3.5`、`pandas 2.3.3`、`scipy 1.16.3`、`scikit-learn 1.9.1`、`h5py 3.15.1`、`pyarrow 21.0.0`、`matplotlib 3.10.6`
- R 4.5.1：`spacexr 2.2.1`、`Seurat 6.0.1`、`SeuratObject 5.4.0`、`Matrix 1.7.6`、`data.table 1.18.6.1`
- 依赖清单：`requirements.txt`、`environment.yml`

## 4. 复现运行

所有脚本把数据根目录写成 `MAIT_DATA_ROOT` 环境变量（默认指向原工作目录 `.../data`），输出写到 `MAIT_DATA_ROOT/results`。

```bash
export MAIT_DATA_ROOT="/path/to/data"
export MAIT_PY="/path/to/python.exe"       # R 脚本内部调用 Python 的预设矩阵
export RSCRIPT="/path/to/Rscript.exe"

# ① TCR ground truth 与细胞级注释
$MAIT_PY scripts/python/analyze.py
$MAIT_PY scripts/python/part_a_refine.py

# ② Visium V2 空间诊断
$MAIT_PY scripts/python/part_c_spatial.py

# ③ Visium HD 8um / 32um 深度受控主分析（UMI 50–250，严格 T-bin）
$MAIT_PY scripts/python/part_d_hd_clean.py
$MAIT_PY scripts/python/part_d_hd_match.py     # 探索性深度匹配对照（会重现方向反转陷阱）

# ④ 统计三件套：AUC bootstrap 95% CI / Moran's I 999 置换 / BH FDR
$MAIT_PY scripts/python/add_stats.py

# ⑤ 反卷积输入准备 + RCTD + UCASpatial 风格熵权 WNNLS + 合成阳性对照
$MAIT_PY scripts/python/prep_deconv.py
$RSCRIPT scripts/R/run_deconv.R
$RSCRIPT scripts/R/run_ucasp_impl.R
$RSCRIPT scripts/R/run_posctrl.R
$MAIT_PY scripts/python/summarize_deconv.py

# ⑥ 投稿前检索查重（联网 API，需可访问 eutils / Europe PMC / OpenAlex）
$MAIT_PY scripts/python/systematic_search.py
$MAIT_PY scripts/python/targeted_search.py
$MAIT_PY scripts/python/screen.py
$MAIT_PY scripts/python/abstracts.py
```

一键脚本：`bash scripts/shell/run_all_repro.sh`（只跑 ①–⑤，不含联网检索）。

**关键随机种子**：AUC bootstrap `B=2000, seed=42`；Moran's I `999` 次置换；合成阳性对照每档 100 pseudo-spot、60 细胞/spot、20,000 UMI/spot。

## 5. 关键定义

- **Strict MAIT（TCR）**：productive TRA 链，`TRAV1-2` + `TRAJ33/12/20` + 典型 CDR3α `DSNYQLI`；barcode 截 16mer 去重以跨 GEX/VDJ 匹配（匹配率 98.0%）。
- **CORE7 signature**：`ZBTB16 / KLRB1 / SLC4A10 / IL18RAP / IL18R1 / CCR6 / CXCR6`；CORE6 去掉 ZBTB16；T-core：`CD3D / CD3E / CD3G / TRAC / CD8A / CD8B / CD247`。
- **HD 干净口径**：共同 UMI 窗口 50–250、原始 UMI（非 log CP10K），严格 T-bin = ≥2 个 CD3/TRAC 基因且 T-core UMI ≥2。
- **UCASP 风格实现**：因 UCASpatial 官方 v1.6.0 与 Seurat 6 / RcppML 0.3.7.1 不兼容且本机无 Rtools，按论文核心算法（cGEP → Shannon 熵权 → 加权 NNLS）独立实现 `scripts/R/ucasp_core.R`，**未冒充官方包输出**，Methods 中已如实披露。

## 6. 结果清单（`results/` 与 `docs/`）

- `gse164522_mait_*.csv`、`gse280312_*`、`gse280313_*`、`gse280315_*`：各阶段主表与诊断表
- `stats_supplement.txt`：统计三件套完整数值汇总
- `deconv_rescue_summary.csv`、`deconv_posctrl_summary.csv`、`deconv_rescue_figure.png`：反卷积救援与阳性对照
- `docs/Methods_draft.md`：Methods 英文初稿（2.1–2.9）
- `docs/TCR_anchored_论文框架与方法学.html`：完整框架、图表设计、红线
- `docs/系统检索查重报告.html`：检索式、命中数、6 篇近邻比对、Embase/WoS 补检式
- `docs/投稿推荐与选刊策略.html`：期刊矩阵、决策树、cover letter、审稿应对
- `results/Embase_WoS_补检操作包.txt`：Ovid Embase + WoS 检索式与 PRISMA 记录模板

## 7. 边界与未完成项（勿越线）

1. **不得主张 MAIT 在 CRC 肿瘤内/边界有特定空间生态位**：V2 与 HD 双阴性，且描述性结论已被既有文献占满。
2. **绝对反卷积比例不可解释为全组织真实占比**：参考矩阵仅含免疫细胞，缺上皮/间质；UCASP 风格 ~17% 是背景错配，RCTD 1.7%–5.2% 仅作相对比较与假阳性诊断。
3. **系统检索仅直连 PubMed / Europe PMC 全文 / OpenAlex**：Embase（Ovid）与 WoS Core Collection 商业库无机构订阅，投稿前须用学校账号按 `docs/系统检索查重报告.html` 第五节补跑；另见 `docs/投稿推荐与选刊策略.html`。
4. **代码仓库已归档**：https://doi.org/10.5281/zenodo.25572553；Data/Code Availability 见 `docs/Data_Code_Availability.md`。

## 8. License

MIT（代码）；数据与文本遵循各自 GEO / 出版商条款。
