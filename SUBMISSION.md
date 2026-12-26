# 参赛说明：统计分析与结果解读 Skill（v4）

- 赛事：玻尔挑战赛北化分站第二期（科研数据分析方向）
- 题目：统计分析与结果解读
- GitHub 公开链接：见 GITHUB_URL.txt（第一行仓库 URL，第二行 SKILL.md）
- 一句话方法：一条命令只作安全打底（自动发现 case/task/数据 → 假设校验
  （正态含双峰系数 + 方差齐性）→ 决策表选检验并写明依据与被拒
  方案 → 效应量/95% CI/精确 p 强制齐全 + Holm 校正事后 +
  敏感性对照 + 数据质量体检 → 同源生成报告/统计表/图/result.json
  → 校验器核对），随后强制第二步精修核对：对照 task 原问题逐条
  审计变量角色/设计（不符带 flag 重跑同一引擎、校验通过才采用）、
  方向与实际意义、敏感性脆弱性判定，并把 ≤12 行贴题解读追加进
  report.md 再校验。任何异常仍产契约完整 result.json（partial +
  limits），绝不崩溃、绝不编造。

## 好任务：它解决什么问题

统计分析最常见的翻车不是算不出 p 值，而是不可信：按 p 值大小挑
检验、只报 p 不报效应量和置信区间、多组两两比较不校正、正态性/
方差齐性不查就套 t 检验/ANOVA、无检验乱写"显著"、报告数字手抄
抄错、把相关写成因果、把不显著写成"无差异"。此外在限时限步的
Agent 评测里还有一类翻车：找不到数据文件、读不了 xlsx/多表
SQLite/GBK 编码、case.json 字段填成"见 report.md"、脚本一崩
result.json 缺失整题归零。本 Skill 把「做一次可信的统计分析」
拆成一条确定性命令，让陌生 Agent 面对陌生 schema 也能稳定产出
完整、可复算、边界清楚的分析。

## 好作品：怎么做到的

评分维度 → 实现对照（实际效果40/使用增益25/创新增益15/可靠
体验10/生态贡献10，另 GitHub 附加 5）：

| 维度 | 本包实现 |
|---|---|
| 完整性 | Key findings 首屏直答 + 描述表 + 假设校验值 + 方法依据/被拒方案 + 主结果（检验/统计量/df/精确 p/效应/CI）+ Holm 事后 + 相关 + 回归诊断 + 分类关联 + 敏感性对照 + 数据质量体检 + 边界 + 图 + result；校验器机械判定 ok/partial |
| 防崩兜底 | 占位 result.json 先落盘；逐候选数据文件尝试；模块隔离（相关/回归/卡方/敏感性单模块失败只降级不拖全场）；最终契约保证（case_id + 全部字段）；紧急交付 partial + limits；JSON 消毒（NaN/Inf→null）；原子写 |
| 输入容错 | 嵌套目录自动发现；csv/tsv/txt/json/jsonl/xlsx（纯标准库解析）/sqlite（多表选最大或 task 命名并记录）；utf-8/gb18030/latin-1；分隔符嗅探；小数逗号/千分位/百分号；无表头/参差行/重复表头；坏 case.json 正则抢救 case_id 与字段；task 文本解析目标/分组/alpha/校正/配对 |
| 方法选择 | 决策表：正态（AD p + 偏度/峰度/双峰系数，堵对称双峰漏检）/方差齐性（Levene）/min n<8 转秩检验 → Student/Welch/Mann-Whitney/ANOVA/Welch ANOVA/Kruskal-Wallis/Pearson/Spearman/OLS/卡方+Fisher；无分组 OLS 总体 F 提升为主分析 |
| 效应量与 CI | 强制且无缺口：Hedges g、rank-biserial r、eta²+omega²、epsilon²、R²、Cramér's V、Cohen dz、Wilcoxon r 全部带 95% CI（bootstrap/Fisher/正态近似并声明）；事后每对亦然 |
| 多重比较 | 事后默认 Holm（Bonferroni/BH 可选），族大小 m 与方法名入报告；未校正校验不过 |
| 增益显性 | 首屏直答 + 方法理由 + 校正 + 稳健性结论；敏感性对照（参数↔秩、去重、去离群，结论是否翻转）；数据质量体检（重复/缺失/常数/零膨胀/负值/标签列/组大小）；SVG 图；reproduce.sh |
| 回归诊断 | 列缩放求解（多量纲不崩）、标准化 beta、VIF、残差正态、Breusch-Pagan、HC3 稳健 SE（异方差时显性给出）、Cook's D 高影响点；预测变量上限 min(20,n/15)，截断声明 post-selection |
| 消灭转录 | 报告/表/图/result 同源生成；校验器容差核对报告 p/效应与 stats_results.json，禁指针式契约字段、无检验显著性、因果 overclaim |
| 可复现 | 纯标准库零依赖；引擎+校验器+reproduce.sh 随交付；sha256/行数/表名溯源；bootstrap 固定种子、reps 随 n 缩放防超时 |

## v2 相对 v1 的改版（v1 得分 68/100）

经独立评审（agy）+ 自查定位扣分点后改版，文件数保持 16、
GITHUB_URL 不变：SKILL 405 行多步流程 → 158 行第一步一条命令；
新增 --input/--output 自动发现与全链路防崩兜底；xlsx 由"不读"
改为纯标准库解析；SQLite 多表由报错改为记录式自动选表；未知
契约字段由指针改为关键词实质填充；补齐全部效应量 CI（含事后
Mann-Whitney）；正态判定补峰度/双峰系数；新增敏感性对照、数据
质量体检、SVG 图、reproduce.sh、HC3/Cook's D、列缩放 OLS；
校验器加指针拦截/容差同源/坏 case 容错/--fix-result 契约修复；
README/SUBMISSION 中 GitHub"待填占位"旧话修正（仓库实际已建）。

## v3 相对 v2 的改版（v2 得分 72/100，单一假设）

诊断（agy 独立评审 + 自查一致）：v2 的防崩/容错拉高了下限
（可靠体验），但 SKILL 明说一条命令 "That is the whole job"，
Agent 不读 task 原问题就交付通用统计体检报告——变量角色靠引擎
规则猜、子问题可能漏答、解读是模板套话，卡住的正是权重最大的
实际效果 40 + 使用增益 25。v3 只改这一处打法：一条命令降为
安全打底（先保证契约完整交付存在），其后强制第二步五项精修
核对（原问题逐条对照、角色/设计审计且不符必须带 flag 重跑、
方向与实际意义、异常与敏感性脆弱性判定、贴题解读追加进
report.md 并复校验），数字只许逐字引用、禁止手算与按 p 换
检验。引擎脚本零改动、文件数保持 16、GITHUB_URL 不变，避免
堆功能引入新崩点。

## 好效果：验证状态（如实写）

已实测（2026-12-25 本地运行，v2）：
- `stats_analysis.py --self-test` 全过：分布函数已知值、Holm/BH、
  各检验、决策表三分支、事后 Holm、无分组回归提升、小样本不
  捏造、三形状端到端，及 v2 负例——嵌套目录+未知契约字段实质
  填充、坏 case.json 抢救、GBK 分号小数逗号中文表头、xlsx 标准
  库解析、多表 SQLite 选最大表、空输入 partial、垃圾文件
  partial、omnibus 效应 CI、敏感性/数据质量章节存在。
- `validate_output.py --self-test` 10/10：完整交付接受；删字段、
  CI 缺失、数字过期、无检验显著、事后未校正、缺文件、指针契约
  字段七个负例判 partial；--fix-result 把缺失 result 修复为契约
  完整 partial；坏 case.json 抢救。
- examples 三例实跑且 validate ok，数字与 v1 一致：分组长表
  ANOVA F=66.77 p<0.001 eta²=0.6055（新增 95% CI
  [0.5207, 0.7028]）；两组偏态 Mann-Whitney U=712 p=0.015
  rank-biserial r=-0.2968；无分组 OLS F=259.8 p<0.001
  R²=0.8705。

未验证 / 待确认：
- 尚未在平台固定案例真实数据上运行（本地无该数据）；变量选择
  为确定性规则 + task 命名解析，允许 --target/--group 覆盖。
- 已知近似（输出中声明）：秩检验 p 值为带结校正的正态/卡方
  近似；Spearman/Wilcoxon r/R² CI 为 Fisher-z 近似；Hedges g/dz
  CI 为正态近似；omnibus 效应 CI 为确定性 bootstrap。

版本：v3（2026-12-26；引擎与 v2 相同，仅 SKILL 打法与说明改版）。
