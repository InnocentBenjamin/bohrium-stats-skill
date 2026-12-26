# statistical-analysis-interpretation

玻尔挑战赛北化分站第二期「统计分析与结果解读」参赛 Skill 包（v5；v1 68、v2 防崩版 72、
v3 基线+精修后针对性改版：纯分类卡方/Fisher 主检验 + 配对设计宽/长格式正确对齐）。

一条命令先作安全打底、再强制第二步贴题精修核对，把陌生 schema
的科研表格数据变成完整、可审计的统计分析：
自动发现 case.json/task.md 与数据文件（嵌套目录、
CSV/TSV/TXT/JSON/JSONL/XLSX/SQLite，编码/分隔符/小数逗号容错）→
假设校验（Anderson-Darling 正态性含偏度/峰度/双峰系数、
Brown-Forsythe Levene 方差齐性）→ 决策表选检验并写明依据与被拒
方案 → 效应量 + 95% CI + 精确 p 强制齐全（omnibus eta²/epsilon²/
R²/Cramér's V 亦有 CI）→ 事后两两比较 Holm 校正 → 敏感性对照
（参数↔秩、去重、去离群）+ 数据质量体检 → 解读边界 → 机器校验
判定 status。任何异常仍产出契约完整的 result.json（case_id +
output_contract 全部字段实质填充，status=partial + limits，
绝不编造数字）。全程不手抄数值：报告、统计表、图、result.json
由同一脚本同一次运行从同一结果字典生成。

## 快速开始

```bash
# 案例目录一键运行（自动发现输入，永远产出 result.json）
python3 scripts/stats_analysis.py --input /input --output /app/output
python3 /app/output/validate_output.py --input /input --output /app/output

# 自检（含负例：坏 case.json、嵌套目录、GBK 分号小数逗号、xlsx、
# 多表 SQLite、空/垃圾输入、未知契约字段）
python3 scripts/stats_analysis.py --self-test
python3 scripts/validate_output.py --self-test

# 单文件模式
python3 scripts/stats_analysis.py --profile --data examples/grouped_long.csv
python3 scripts/stats_analysis.py --analyze --data examples/grouped_long.csv \
  --out-dir /tmp/stats_out --case examples/case_example.json
python3 scripts/validate_output.py --output-dir /tmp/stats_out \
  --case examples/case_example.json
python3 scripts/hypothesis_test.py --data examples/two_group_skewed.csv
python3 scripts/effect_size.py --data examples/concrete_like.csv
```

## 结构（16 个文本文件）

- `SKILL.md` — Skill 本体：第一步一条命令打底、第二步强制精修核对、
  硬规则、决策表、数值方法
- `SUBMISSION.md` — 参赛说明（好任务/好作品/好效果、v2/v3 改版与验证状态）
- `scripts/stats_analysis.py` — 零依赖（纯标准库，不用 numpy/scipy，
  各环境结果一致）主引擎：`--input/--output` 一键案例模式 /
  `--profile` / `--list-tables` / `--extract` / `--describe` /
  `--test` / `--effect` / `--analyze` / `--self-test`
- `scripts/describe.py`、`scripts/hypothesis_test.py`、
  `scripts/effect_size.py` — 独立入口（转发同一引擎，同一数字）
- `scripts/validate_output.py` — 零依赖交付校验（文件齐全、契约字段
  实质填充禁指针、case_id 一致、效应量+CI 强制、报告数字同源容差
  核对、无检验禁显著性、多重校正命名；`--fix-result` 修复为契约
  完整 partial）
- `examples/` — 合成示例（明确标注，非平台正式案例）：分组长表
  （ANOVA+Holm）、两组偏态（Mann-Whitney）、无分组回归形
  （OLS 提升为主分析）、case/result 模板、期望输出
- `LICENSE` — MIT
- `GITHUB_URL.txt` — 第一行仓库 URL、第二行 SKILL.md

## 每案例交付（/app/output）

`report.md`（Key findings 首屏直答：检验名+统计量+df+精确 p+
效应量+95% CI、方法依据+被拒方案、校正与稳健性结论；其后溯源、
描述、假设校验值、主结果、Holm 事后表、相关、回归+诊断
（VIF/BP/HC3/Cook's D）、分类关联、敏感性对照、数据质量体检、
解读边界、limits）+ `stats_table.md` + `figure.svg`（分组箱线+
均值 CI）+ `stats_results.json` + `result.json`（全部契约字段）+
`stats_analysis.py` + `validate_output.py` + `reproduce.sh`。
缺任一或降级 ⇒ status=partial 并列 limits，由校验器机械判定。

## 题面契约

输入 /input/case.json + task.md，结果 /app/output/result.json
（case_id + output_contract 全部字段）；包至多 50 个 UTF-8 文本
文件。评分：实际效果 40 / 使用增益 25 / 创新增益 15 / 可靠体验
10 / 生态贡献 10，另 GitHub 附加 5（仓库见 GITHUB_URL.txt）。
