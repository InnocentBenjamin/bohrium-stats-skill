# statistical-analysis-interpretation

玻尔挑战赛北化分站第二期「统计分析与结果解读」参赛 Skill 包（v1，
challenge-c0e1e220）。

把陌生 schema 的科研表格数据变成完整、可审计的统计分析：剖析数据 →
按确定性规则选目标列/分组列/关键变量 → 假设校验（Anderson-Darling
正态性、Brown-Forsythe Levene 方差齐性）→ 决策表选检验（t/Welch/
Mann-Whitney/ANOVA/Welch ANOVA/Kruskal-Wallis/相关/回归/卡方）并写明
被拒方案 → 效应量 + 95% CI + 精确 p 值强制齐全 → 事后两两比较
Holm 校正 → 解读边界 → 机器校验判定 status。全程不手抄数值：报告、
统计表、result.json 由同一脚本同一次运行从同一结果字典生成，
validate_output.py 逐字核对报告中的 p 值与效应量。

## 结构

- `SKILL.md` — Skill 本体（硬规则、最低完整交付、变量选择规则、方法
  选择决策表、假设校验口径、效应量分级、result.json 映射与 status
  判定表、异常处理、Harbor 精确命令序列、三案例陷阱、评分映射）
- `SUBMISSION.md` — 参赛说明（好任务/好作品/好效果、验证状态）
- `scripts/stats_analysis.py` — 零依赖（纯标准库，不用 numpy/scipy，
  各环境结果一致）主引擎：`--profile` 剖析 / `--extract` SQLite 抽表 /
  `--describe` 描述表 / `--test` 检验选择与执行 / `--effect` 效应量 /
  `--analyze` 一键完整交付 / `--self-test`
- `scripts/describe.py`、`scripts/hypothesis_test.py`、
  `scripts/effect_size.py` — 上述三个模式的独立入口（等价转发，
  保证同一引擎同一数字）
- `scripts/validate_output.py` — 零依赖交付校验（文件齐全、result
  字段与 output_contract、case_id 一致、效应量+CI 强制、报告数字与
  stats_results.json 同源逐字核对、无检验禁显著性、多重比较校正
  命名、假设/边界章节；不齐生成 partial_note.md 并判定 partial）
- `examples/` — 合成示例（明确标注，非平台正式案例）：分组长表
  （ANOVA+Holm 事后）、两组偏态（Mann-Whitney 分支）、无分组回归形
  （Concrete 形，OLS 提升为主分析）、case/result 模板、期望输出
- `LICENSE` — MIT
- `GITHUB_URL.txt` — 第一行仓库 URL（待填占位）、第二行 SKILL.md

## 快速验证

```bash
python3 scripts/stats_analysis.py --self-test      # 分布函数/决策表/三形状端到端
python3 scripts/validate_output.py --self-test     # 完整交付 + 6 个负例
python3 scripts/stats_analysis.py --profile --data examples/grouped_long.csv
python3 scripts/stats_analysis.py --analyze --data examples/grouped_long.csv \
  --out-dir /tmp/stats_out --case examples/case_example.json
python3 scripts/validate_output.py --output-dir /tmp/stats_out \
  --case examples/case_example.json
python3 scripts/hypothesis_test.py --data examples/two_group_skewed.csv
python3 scripts/effect_size.py --data examples/concrete_like.csv
```

SQLite 输入：`--analyze --data case.db --table <表> --out-dir /app/output
--case /input/case.json`，或先 `--extract` 抽表（记录表名/行数/sha256）。
Excel 不直接读：先导出 CSV 再分析，保证数值原样。

## 完整示例产出（每案例最低交付）

`report.md`（数据溯源、描述统计、假设校验值、方法选择依据+被拒方案、
主结果：检验名+统计量+df+精确 p+效应量+95% CI、Holm 校正事后表、
相关、探索性回归+诊断、分类关联、解读边界、limits、可复现说明）+
`stats_table.md`（分组 n/均值/SD/中位数/四分位/均值 CI/离群计数 +
全部数值列）+ `stats_results.json`（同源机器可读结果）+
`result.json`（全部 output_contract 字段 + case_id + status/sources/
uncertainty/change_records）+ `stats_analysis.py` + `validate_output.py`
（可独立重跑）。缺任一 ⇒ status=partial 并列 limits，由
validate_output.py 机械判定。

## 题面契约

固定 3 案例：UCI Iris / Wine / Concrete 完整快照 + SQLite 数据库，
基础 Agent 与加载 Skill 的 Agent A/B 白板对照，3 案例 × 3 重复。
Harbor 契约：Skill 在 /skills/weekly-skill，输入 /input/case.json +
task.md，工作 /app/work，结果 /app/output；预算 64 请求 / 900 秒 /
16384 token；资源至多 50 个 UTF-8 文本文件、单文件 500KB、总 2MB。
评分：实际效果 40 / 使用增益 25 / 创新增益 15 / 可靠体验 10 /
生态贡献 10，另 GitHub 附加 5（GITHUB_URL.txt 待填真实仓库后生效）。
