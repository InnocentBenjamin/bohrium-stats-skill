# 参赛说明：统计分析与结果解读 Skill

- 赛事：玻尔挑战赛北化分站第二期（科研数据分析方向）
- 题目：统计分析与结果解读（challenge-c0e1e220）
- GitHub 公开链接：待填（见 GITHUB_URL.txt，第一行仓库 URL 占位、
  第二行 SKILL.md；建仓后替换第一行即生效，附加 5 分）
- 一句话方法：剖析陌生数据 → 按确定性规则选目标列/分组列/关键变量 →
  假设校验（Anderson-Darling 正态性 + Brown-Forsythe Levene 方差齐性）
  → 决策表选检验并写明依据与被拒方案 → 一条命令生成统计表 + 报告
  （效应量/95% CI/精确 p 强制、事后 Holm 校正、相关与探索性回归+
  诊断、解读边界）+ result.json → 校验器逐字核对报告数字与机器结果
  同源。全程不手抄数值。

## 好任务：它解决什么问题

统计分析最常见的翻车不是算不出 p 值，而是不可信：按 p 值大小挑检验、
只报 p 不报效应量和置信区间、多组两两比较不校正、正态性/方差齐性
不查就套 t 检验/ANOVA、无检验乱写"显著"、报告数字手抄抄错、把相关
写成因果、把不显著写成"无差异"。本 Skill 把「做一次可信的统计分析」
拆成可执行、可机器检查的步骤，让陌生 Agent 面对陌生 schema（中文
列名、缺失值、SQLite、多量纲特征、无分组列）也能稳定产出完整、
可复算、边界清楚的分析，而不是凭习惯发挥或只交一个 p 值。

## 好作品：怎么做到的

评分维度 → 实现对照（实际效果40/使用增益25/创新增益15/可靠体验10/
生态贡献10，另 GitHub 附加 5）：

| 维度 | 本包实现 |
|---|---|
| 完整性 | 每案例最低完整交付：描述统计表（分组 n/均值/SD/中位数/四分位/均值 CI/离群计数）+ 假设校验值 + 方法选择依据与被拒方案 + 主结果（检验名/统计量/df/精确 p/效应量/95% CI）+ Holm 校正事后表 + 相关 + 探索性回归与诊断 + 解读边界 + result；validate_output.py 机械判定 ok/partial/no_analysis |
| 方法选择 | 决策表：正态（AD p + 偏度双条件）/方差齐性（Levene）/样本量（min n<8 转秩检验）→ Student t / Welch t / Mann-Whitney / ANOVA / Welch ANOVA / Kruskal-Wallis / Pearson / Spearman / OLS / 卡方+Fisher；无分组列时 OLS 总体 F 提升为主分析（Concrete 形）；配对设计单独分支 |
| 效应量与 CI | 强制：Hedges g、rank-biserial r（确定性 bootstrap CI）、eta²+omega²、epsilon²、r/rho（Fisher-z CI）、R²/标准化 beta/系数 CI、Cramér's V；只有 p 没有效应量/CI 校验不过 |
| 多重比较 | 事后两两比较默认 Holm 校正（Bonferroni/BH 可选），族大小 m 与方法名写入报告；未校正校验不过 |
| 消灭转录 | 报告/统计表/result.json 由同一脚本同一次运行从同一结果字典生成；校验器逐字核对报告中的 p 值与效应量与 stats_results.json 一致，手抄/过期数字直接判 partial |
| 显著性纪律 | "显著"只能与检验名+统计量+df+n+效应量+CI 同现；无检验禁显著性表述；精确 p（<0.001 不写 0）；因果过claim 词校验拦截 |
| 异常鲁棒性 | 缺失逐分析 listwise 并报数、重复行保留并报告（Iris bezdek 陷阱）、离群 IQR 计数保留、组 n<3 剔除出主检验并声明、零方差/共线性不硬拟合、期望频数<5 转 Fisher、中文列名、SQLite 显式选表 |
| 可复现 | 纯标准库零依赖（不用 numpy/scipy，各环境结果一致）；引擎+校验器随交付一并放入 output；源文件 sha256/行数/表名溯源；bootstrap 固定种子 |

输入输出契约、决策表、精确命令序列见 SKILL.md；合成示例在
`examples/`（明确标注：合成数据，不是平台正式测试案例）。

复现命令：

```bash
python3 scripts/stats_analysis.py --self-test
python3 scripts/validate_output.py --self-test
python3 scripts/stats_analysis.py --analyze --data examples/grouped_long.csv \
  --out-dir /tmp/stats_out --case examples/case_example.json
python3 scripts/validate_output.py --output-dir /tmp/stats_out \
  --case examples/case_example.json
```

## 好效果：验证状态（如实写）

已实测（2026-12-25 本地运行）：
- `stats_analysis.py --self-test` 34/34 全过：分布函数已知值
  （正态/t/F/卡方）、Holm/BH 已知例、Student/Welch/Mann-Whitney/
  ANOVA/Welch ANOVA/Kruskal-Wallis、Pearson/Spearman、OLS 精确解、
  AD 正态接受/指数拒绝、Levene、卡方/Fisher、决策表三分支
  （t / 偏态转 Mann-Whitney / 三组）、事后 Holm、无分组回归提升、
  小样本不捏造检验、CSV/SQLite 端到端。
- `validate_output.py --self-test` 7/7：完整交付接受；删 result 字段、
  效应量 CI 缺失、报告数字过期（同源核对）、无检验写显著、事后未
  校正、缺必需文件六个负例全部判 partial 并生成 partial_note.md。
- 与 scipy 交叉核对（仅本地验证，包内不依赖 scipy）：Student/Welch t、
  Mann-Whitney（渐近）、ANOVA、Kruskal-Wallis、Levene、Pearson、
  Spearman、卡方、Fisher 的 p 值/统计量与 scipy 一致到 1e-6 量级；
  Anderson-Darling 为 Stephens 调整统计量（与 scipy 未调整值按调整
  因子换算一致，报告中已标注 adjusted）。
- 三形状合成数据全流程（CSV Wine 形 177 行 / SQLite Iris 形 153 行
  含 3 行植入重复 / 分组长表偏态响应 120 行）：均产出 result.json
  （含 case_id + output_contract 全部字段）且 validate 判定 ok；
  分别走 ANOVA（target=flavanoids 按 eta² 选出）、ANOVA（重复行
  dup=3 报告并保留）、Kruskal-Wallis（偏态路由）+ Holm 事后。
- examples 三例实跑：分组长表 ANOVA F=66.77 p<0.001 eta²=0.6055；
  两组偏态 Mann-Whitney U=712 p=0.015 rank-biserial r=-0.2968
  CI[-0.5141,-0.07062]；无分组 Concrete 形 OLS F=259.8 p<0.001
  R²=0.8705；三例 validate 均 ok。

未验证 / 待确认：
- 尚未在平台固定 3 案例真实数据上运行（本地无该数据）；SKILL.md 已
  按 Harbor 契约写明绝对路径命令序列与三案例陷阱，变量选择为确定性
  规则并允许按数据字典 --target/--group 覆盖。
- GitHub 仓库尚未创建，GITHUB_URL.txt 第一行为占位 URL；建仓推送后
  替换即可，包内其余内容无需改动。
- 已知近似（输出中声明）：秩检验 p 值为带结校正的正态/卡方近似
  （非精确置换）、Spearman CI 为 Fisher-z 近似、Hedges g CI 为
  Hedges-Olkin 正态近似。

版本：v1（2026-12-25）。
