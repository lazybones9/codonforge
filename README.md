# CodonForge

**约束感知的密码子优化与序列分析工具**：纯 Python、零第三方运行时依赖，面向异源表达场景，在提升宿主密码子适应性的同时，显式满足 GC 含量、滑动窗口 GC、限制性酶切位点、同聚物长度和 Shine-Dalgarno 基序等多重约束。

> 本项目为福州大学“生物计算”课程期末拓展作业（开源项目 + 配套课程论文）。

## 为什么需要 CodonForge

把人类基因（如凝血因子 FVIII、胰岛素）放到大肠杆菌或酵母中表达时，仅把每个氨基酸替换为宿主最常用密码子（“贪心最大化 CAI”）会带来两个问题：

1. **GC 含量失控**：高表达密码子往往富含 G/C，长 CDS 的 GC 含量可偏离宿主基因组 10 个百分点以上；
2. **引入新的序列风险**：可能产生限制性酶切位点、>6 nt 的同聚物、核糖体结合位点附近的 Shine-Dalgarno 类似基序，干扰克隆与翻译起始。

CodonForge 把密码子优化表述为一个**带硬约束的多目标组合优化问题**，使用确定性束搜索（beam search）求解，并用局部修复阶段消除残余违规。相同输入始终产生相同输出，便于版本管理与实验复现。

## 主要特性

- **零运行时依赖**：仅使用 Python 标准库，`pip install` 后即可离线运行；
- **多目标评分**：CAI 最大化 + 整体 GC + 滑动窗口 GC + 酶切位点 + 同聚物 + SD 基序；
- **硬约束优先**：束搜索内部区分“干净路径”与“已违规路径”，优先保留满足全部硬约束的解；
- **两阶段收尾**：整体 GC 贪心微调（带局部冲突检查）+ 违规驱动的局部修复；
- **可解释输出**：返回 CAI、GC、GC3s、ENC、逐窗口 GC、位点清单与违规说明；
- **双入口**：命令行工具 + 零依赖本地 Web 界面，浏览器中即可调参、查看曲线与约束报告；
- **工程化**：FASTA/JSON 读写、自定义密码子使用表、CLI、41 项单元测试、GitHub Actions CI。

## 安装

```bash
# 在仓库根目录
python -m pip install -e .

# 可选：开发依赖（pytest）
python -m pip install -e ".[dev]"
```

要求 Python ≥ 3.9。安装后可直接使用 `codonforge` 命令；若脚本目录未加入 PATH，可用等价的 `python -m codonforge`。

## 快速开始

### 1. 查看内置密码子使用表

```bash
codonforge tables
```

### 2. 统计序列的密码子适应指标

```bash
codonforge usage benchmarks/data/cds/INS.fasta --host ecoli
```

输出包含每条序列的长度、CAI、GC、GC3s 与 ENC。

### 3. 为大肠杆菌优化胰岛素 CDS

```bash
codonforge optimize benchmarks/data/cds/INS.fasta \
  --host ecoli --gc 0.50 --window 60 --max-run 6 \
  --out INS_ecoli.fasta --report INS_ecoli.json
```

终端会打印 CAI、GC、位点数、最长同聚物、违规数与耗时；`--report` 输出完整的 JSON 审计信息。

### 4. 检查一条序列是否满足约束

```bash
codonforge check INS_ecoli.fasta --gc 0.50 --strict
```

`--strict` 在存在违规时以状态码 1 退出，便于接入 CI 或克隆前检查。

### 5. Python API

```python
from codonforge import load_table, optimize, OptimizeConfig

cds = open("benchmarks/data/cds/INS.fasta").read().split("\n", 1)[1].replace("\n", "")
table = load_table("ecoli")          # 也可传自定义 JSON 路径

result = optimize(
    cds,
    table,
    OptimizeConfig(gc_target=0.50, window=60, max_homopolymer=6, beam_width=128),
)

print(result.cai, result.gc, result.metrics["restriction_site_count"])
print(result.dna[:60])
```

输入也可以是蛋白质序列（自动识别，或用 `is_protein=True/False` 强制指定），程序会自动补加宿主偏好终止密码子。

## 本地 Web 界面

除了命令行，CodonForge 还内置一个零依赖的本地网页界面：

```bash
codonforge ui
# 等价写法：python -m codonforge ui
```

浏览器会自动打开 `http://127.0.0.1:8000/`。界面支持粘贴 DNA CDS 或蛋白质序列、切换 E. coli / 人源 / 酵母三种宿主、调整目标 GC、窗口长度、束宽等参数，并实时展示 CAI、GC、逐窗口 GC 曲线、酶切位点与违规清单。服务默认只绑定回环地址，序列不会上传到任何服务器。

![CodonForge 本地 Web 界面](docs/ui.png)

可选参数：`--host`（默认 `127.0.0.1`）、`--port`（默认 `8000`）、`--no-browser`（不自动打开浏览器）。

界面由 `webui.py`（Python 标准库 `http.server` + JSON API）和 `web/index.html`（单页 HTML/CSS/JS）组成，不引入前端框架、构建步骤或 CDN 资源，仍然保持“零第三方运行时依赖”。

## 命令行参考

| 子命令 | 作用 | 关键参数 |
| --- | --- | --- |
| `tables` | 列出内置密码子使用表 | — |
| `usage` | 计算 CAI/GC/GC3s/ENC | `--host` 或 `--table`、`--json` |
| `build-table` | 从 CDS 集合构建自定义使用表 | `--name`、`--out` |
| `optimize` | 约束感知的密码子优化 | `--host`、`--gc`、`--window`、`--window-tolerance`、`--max-run`、`--avoid`、`--beam`、`--out`、`--report` |
| `check` | 扫描约束违规 | `--gc`、`--window`、`--max-run`、`--avoid`、`--strict` |
| `ui` | 启动本地 Web 界面 | `--host`、`--port`、`--no-browser` |

`--avoid` 接受逗号分隔的酶名、`common`（默认 16 种常见酶）或 `none`。`--gc none` 可关闭整体 GC 约束。

## 算法概述

1. **候选生成**：按宿主使用频率对每个氨基酸的同义密码子排序，记录 `log(w)` 与 GC 数。
2. **束搜索**：逐位扩展，保留 `beam_width` 条最优前缀。评分同时考虑 CAI（`log(w)` 之和）、部分窗口 GC 投影、整体 GC 投影、同聚物、酶切位点与 SD 基序；完整窗口或位点违规计入持久 `hard` 计数，硬约束池优先。
3. **整体 GC 调整**：若 GC 超出目标区间，按“CAI 损失 / GC 变化量”贪心替换，并跳过会引入局部酶切位点、同聚物或 SD 基序的候选。
4. **局部修复**：按违规类型分组生成候选密码子位置（组间轮转，避免长基因前段“饿死”后段），仅接受能降低连续违规分数的同义替换；分数对偏差幅度敏感，防止“越修越偏”。

详细公式、复杂度与参数含义见 [docs/algorithm.md](docs/algorithm.md)。

## 内置数据与来源

| 表 | 物种 | 来源 | 检索日期 |
| --- | --- | --- | --- |
| `ecoli` | *Escherichia coli* | Kazusa Codon Usage Database, species 37762 | 2026-11-16 |
| `human` | *Homo sapiens* | Kazusa, species 9606 | 2026-11-16 |
| `yeast` | *Saccharomyces cerevisiae* | Kazusa, species 4932 | 2026-11-16 |

基准数据集为 10 条人类 RefSeq CDS（INS、EPO、ALB、ACTB、GAPDH、TP53、IL2、CSF2、HBA1、F8），由 `benchmarks/fetch_data.py` 从 NCBI 抓取并记录登录号与抓取日期。内置表 JSON 中保留了 `source`、`source_url`、`citation`、`retrieved` 字段，便于溯源。

## 基准结果

10 条 CDS × 3 个宿主，约束：整体 GC 目标（E. coli 0.50、人 0.55、酵母 0.38）±0.05，60 nt 窗口 ±0.20，同聚物 ≤6，16 种酶切位点，E. coli 额外规避 SD 基序，`beam_width=128`。完整数据见 `benchmarks/results/`。

| 宿主 | 方法 | 平均 CAI | 平均 GC | 窗口越界总数 | 酶切位点总数 | 违规序列数 |
| --- | --- | --- | --- | --- | --- | --- |
| E. coli | 原始序列 | 0.717 | 0.545 | 535 | 58 | 10/10 |
| E. coli | 贪心最大化 | 1.000 | 0.465 | 265 | 55 | 10/10 |
| E. coli | CodonForge (beam=1) | 0.977 | 0.476 | 0 | 0 | 0/10 |
| E. coli | CodonForge (beam=128) | **0.978** | 0.475 | **0** | **0** | **0/10** |
| Human | 原始序列 | 0.801 | 0.545 | 856 | 58 | 10/10 |
| Human | 贪心最大化 | 1.000 | 0.641 | 257 | 77 | 10/10 |
| Human | CodonForge (beam=128) | 0.963 | 0.595 | **0** | **0** | **0/10** |
| Yeast | 原始序列 | 0.597 | 0.545 | 2883 | 58 | 10/10 |
| Yeast | 贪心最大化 | 1.000 | 0.335 | 47 | 51 | 10/10 |
| Yeast | CodonForge (beam=128) | 0.982 | 0.348 | 38 | **0** | 1/10 |

说明：酵母宿主的 TP53 有 38 个 60 nt 窗口略高于 58% 上界。该区域为脯氨酸/丙氨酸富集片段，所有同义密码子均含 2–3 个 G/C，局部理论最低 GC 约 57.1%，与上界仅差 0.9 个百分点；工具选择保留可翻译序列并如实报告残余违规，而不是强行输出不可行解。所有 30 个“基因 × 宿主”组合的蛋白质序列均 100% 保持一致。

F8（7 056 bp）束宽消融：束宽 1→128 时 CAI 由 0.9746 升至 0.9778，继续增大到 256 收益趋于饱和（0.9774），运行时间约 3.7 s→17.6 s，所有设置均无违规。

## 项目结构

```
codonforge/
├── src/codonforge/          # 核心包（genetic_code, seqio, usage, tables,
│                            #   constraints, optimize, cli, webui）
│   └── web/index.html       # 本地 Web 界面的单页前端
├── benchmarks/              # 数据抓取、基准脚本、结果与图表
├── tests/                   # pytest 单元测试
├── examples/                # 可运行示例
├── docs/                    # 算法说明与界面截图
└── pyproject.toml
```

## 测试

```bash
python -m pytest -q
```

共 41 项测试，覆盖遗传密码、FASTA 读写、CAI/RSCU/ENC、约束扫描、优化结果正确性、CLI 行为，以及 Web API 与 `ui` 子命令注册。

## 已知局限

- 束搜索是启发式算法，不保证全局最优；
- 当蛋白局部组成使约束不可行时（如富含 P/A 的片段），会保留最小违规解并在报告中说明；
- 未直接建模 mRNA 二级结构、tRNA 丰度动态与密码子上下文效应，可作为后续工作；
- 内置表来源于 Kazusa 汇总数据，实际表达宿主菌株的密码子偏好可能不同，可用 `build-table` 自建。

## 许可

MIT License，见 [LICENSE](LICENSE)。
