# CAR 双 Env 表位保守性／逃逸谱分析脚本包

**适用对象**：本方案 CAR 的 CAR 侧识别域 m36.4（CD4i／辅助受体结合位点）与 mD1.22（CD4 结合位点），病毒侧位点按 HXB2 gp160 编号。数据全部来自公共序列库，无伦理审批需求。

**重要边界**：`data/example_alignment.faa`、`data/dms_fitness.csv`、`data/ddg_table.csv` 均为**合成测试数据**，只用于验证脚本可运行和输出字段，不得用于任何生物学推断或论文结果。

---

## 1. 数据分层

| 层级 | 来源 | 用途 | 入口 |
|---|---|---|---|
| 主数据 | LANL 人工校对／过滤 gp160 蛋白比对（2025 Web/Filtered ENV） | 熵值、覆盖率、糖基化、共识序列 | https://www.hiv.lanl.gov/content/sequence/NEWALIGN/align.html |
| 补充数据 | GenBank（E-utilities） | 增加中国分离株、年份与省份覆盖 | `scripts/01_fetch_genbank.py` |
| 结构模板 | PDB 8GPI / 8GPJ / 5FYK / 5UM8 / 2NY1 | 亚型 Env 与 CD4 D1 建模 | RCSB PDB |
| 功能证据 | CATNAP IC50/IC80、DMS 适合度数据 | 逃逸代价校准 | https://catnap.lanl.gov/ |

LANL 常用工具入口（均在 `https://www.hiv.lanl.gov/content/index` 可导航）：Sequence Search、Sequence Locator、Gene Cutter、Hypermut、RIP/jpHMM、ElimDupes、Analyze Align、Entropy、N-Glycosite、VESPA、Glycan Shield Mapping、Variable Region Characteristics。

## 2. 目录

```
config.json                  所有阈值、表位位点、识别域序列、模板清单
scripts/
  make_example_data.py       生成合成测试数据
  01_fetch_genbank.py        GenBank 检索（需 --email；支持 --dry-run）
  02_prepare_alignment.py    质控与去重
  03_epitope_metrics.py      熵值／频率／覆盖率／Fisher+BH
  04_glycosylation.py        PNGS 获得丢失、环区电荷
  05_escape_score.py         逃逸屏障评分
  06_structural_prep.py      ColabFold/AlphaFold3 输入与模板清单
  run_all.sh                 一键跑通示例
data/                        合成示例 + 原始下载（raw/）
outputs/                     全部分析结果
```

## 3. 运行

```bash
# 示例数据全流程（离线，约数秒）
scripts/run_all.sh

# 正式数据：先替换 data/example_alignment.faa 为 LANL 过滤比对
python3 scripts/02_prepare_alignment.py --input /path/to/filtered_ENV.faa \
  --output outputs/clean_alignment.faa --report outputs/qc_report.csv
python3 scripts/03_epitope_metrics.py --input outputs/clean_alignment.faa
python3 scripts/04_glycosylation.py  --input outputs/clean_alignment.faa
python3 scripts/05_escape_score.py --dms /path/to/dms.csv --ddg /path/to/ddg.csv
python3 scripts/06_structural_prep.py

# GenBank 补充检索（先打印检索式确认）
python3 scripts/01_fetch_genbank.py --email you@example.org --per-subtype 150 --dry-run
```

仅依赖 Python 3.9+ 标准库；Fisher 精确检验与 BH 校正已内置，无需 scipy。

## 4. 输入格式规范

蛋白 gapped FASTA，第一条记录为无 gaps 的 HXB2 参考，其残基序号即 HXB2 位置。

```
>HXB2_REF|SYNTHETIC|NA|NA|NA
MAGW...（无 gaps，长度需覆盖全部表位位点）
>B|AB123456|2020|China|P0001
MAGW...（与其他序列等长，gaps 用 - 表示）
```

字段顺序：`>SUBTYPE|ACCESSION|YEAR|COUNTRY|PATIENT_ID`。患者 ID 用于"每人一条"去重。亚型允许 `B / C / CRF01_AE / CRF07_BC / CRF08_BC`。

**正式分析前必须完成的外部步骤**（脚本不替代）：Gene Cutter 密码子比对后翻译；Sequence Locator 统一 HXB2 编号；Hypermut 去除超突变序列；RIP/jpHMM 去除重组序列；ElimDupes 去冗余。缺少这些步骤会使熵值被测序错误和重组信号污染。

## 5. 输出字段说明

| 文件 | 关键字段 | 含义 |
|---|---|---|
| `epitope/entropy_by_subtype.csv` | `shannon_entropy_bits` | H = −Σp·log₂p，逐位点、逐亚型；gaps 不计入分母，另报 `gap_fraction` |
| `epitope/key_residue_frequencies.csv` | `frequency` | 关键位点各氨基酸频率，是覆盖率与逃逸评分的共同输入 |
| `epitope/coverage_by_subtype.csv` | `reference_match_rate` | 该表位**全部**关键位点与 HXB2 参考一致的序列比例；`consensus_match_rate` 为与亚型一致序列一致的比例 |
| `epitope/dual_epitope_completeness.csv` | `dual_completeness_rate` | 两个表位同时完整的序列比例；这是"双靶点屏障"的直接指标 |
| `epitope/fisher_subtype_comparisons.csv` | `p_value`, `q_value_bh` | 亚型间完整率两两比较，BH 校正 |
| `glycosylation/*.csv` | `pngs_gained_near_epitope`, `pngs_lost_near_epitope` | 相对参考的 N-X-S/T（X≠P）获得／丢失，限定在表位窗口 ±10 aa 与热点位点 |
| `escape/escape_rank.csv` | `barrier_score`, `evidence_tier` | 得分 = −log₁₀(freq+ε) + w·DMS cost + w·|ΔΔG|；分层标记证据强度 |
| `structural/af3_jobs.json` | `templates` | 每个亚型的 Env 模板与注意事项 |

## 6. 判据与阈值

- **每个亚型建议 ≥100 条非冗余 gp160 序列**，并平衡采样年份与地区；少于 30 条时只做描述性报告，不做亚型间显著性检验。
- **关键位点优先于整段一致性**：抗体广度主要由接触残基决定，不能仅报告表位整体同一性。
- **逃逸屏障分层**：自然频率低 + DMS 适合度代价高 + ΔΔG 去稳定化 → 高屏障；仅频率证据标为 `frequency_only`，不得单独下结论。
- **mD1.22 接触集为 CD4 足迹近似**（`config.json` 中 `is_approximation: true`）；正式论文需用 CATNAP 实测接触集替换后再运行。
- **编号陷阱**：mD1.22 的 A55V 按 CD4 D1 结构域编号命名，不能按 Table S2 字符串第 55 位读取；建模时按 PDB 2NY1 对齐。8GPI/8GPJ 含 8ANC195，对接前必须移除该链。

## 7. 局限

脚本给出的是**识别屏障的序列层预测**，不包含 CAR-T 杀伤、病毒反弹或体内选择压力；不能替代细胞实验或动物／人体验证。GenBank 元数据中的亚型标注可能错误，正式分析应以 LANL 过滤比对为主、GenBank 为辅并人工抽查。

---

## 9. 真实数据运行（2026-11-27 完成）

一键复跑：`scripts/run_real.sh`。输入数据与结果：

- LANL 2025 过滤 ENV 蛋白比对：`data/lanl/HIV1_FLT_2025_env_PRO.fasta`（8,442 条）
- 转换后数据：`data/lanl/real_alignment.faa`（5,846 条）与 `dataset_metadata.csv`
- 质控后：`outputs/real/clean_alignment.faa`（5,838 条）、`outputs/real/qc_report.csv`
- 主要结果：`outputs/real/epitope/`、`outputs/real/glycosylation/`、`outputs/real/escape/`、`outputs/real/structural/`、`outputs/real/figures/`
- 论文稿件：`论文_真实数据分析.md`

新增脚本：

| 脚本 | 作用 |
|---|---|
| `prepare_lanl.py` | LANL 头文件 → 管线输入格式，重编码 `*` / `#` 为 X |
| `07_structural_contacts.py` | 从 PDB 2NY1 计算 CD4 D1 与 17b 的 gp120 接触残基（结构代理） |
| `08_prepare_dms.py` | 把 Haddox 2016 补充表 S11 的 LAI Env 偏好转换为突变代价 |
| `09_make_figures.py` | 由结果表生成 4 张 SVG 图 |
| `10_sensitivity.py` | 中国/东亚来源子集、匹配位点分布、阈值敏感性、Fisher 效应量与 CI |
| `run_real.sh` | 真实数据端到端复跑 |

真实运行与合成示例的区别：`config.json` 的 `dms_cost_file` 已指向 `data/real_dms_fitness.csv`；`ddg_file` 指向不存在的文件，因此不纳入结构 ΔΔG。合成数据仍保留在 `data/example_alignment.faa`、`data/dms_fitness.csv`、`data/ddg_table.csv`，仅用于 `run_all.sh` 的流程验证。

## 10. 审稿后补充分析（2026-11-27）

运行 `python3 scripts/10_sensitivity.py` 生成：

- `outputs/real/china_subset.faa`：CN/TW/HK 来源病毒序列 596 条（另含 HXB2_REF）
- `outputs/real/supplement/china_key_sites.csv`：中国/东亚子集关键位点频率与熵
- `outputs/real/supplement/china_match_count_distribution.csv`：逐序列匹配位点数量
- `outputs/real/supplement/china_threshold_sensitivity.csv` 与 `china_dual_threshold_sensitivity.csv`：精确/90%/70%/50% 阈值一致率及 Wilson 95% CI
- `outputs/real/supplement/fisher_effect_sizes.csv`：20 次亚型比较的 OR、RD、95% CI 与 BH q 值

DMS 伪计数敏感性：`08_prepare_dms.py --epsilon 1e-4/1e-8` 与 `05_escape_score.py` 重跑后，839 条评分排序 Spearman ρ=1.000，结果见 `outputs/real/supplement/dms_eps*/` 与 `escape_eps*/`。参考文献核验记录见 `reference_check.json`（14 个 DOI 均经 Crossref 或 EuropePMC 核验）。
