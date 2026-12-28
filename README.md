# strokeTime

**缺血性卒中小鼠脑单细胞时序图谱的可复算元数据工具**

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Data](https://img.shields.io/badge/GEO-GSE337349-087E8B)

strokeTime 提供轻量命令行工具，帮助研究者获取公开图谱元数据，汇总研究、样本、细胞类别与卒中后时间信息，并为后续时序建模准备可追溯的样本清单。本工具基于公开的 **StrokeTime** 图谱，独立维护。原研究的分析代码和完整表达矩阵见下方来源。

## 图谱概览

本次从 GEO 元数据实际读取并核对的结果如下。

| 项目 | 数量 |
| --- | ---: |
| 细胞 | 414,359 |
| 来源研究 | 21 |
| 研究内样本标签 | 103 |
| 主要细胞类别 | 17 |

样本标签按研究编号与样本编号联合计数。开展动物层面推断时，应回溯原研究的动物身份、混池方式及对照设计。图谱适合探索细胞状态的时间分布；受控靶点干预的验证需要相应实验数据。

## 快速开始

准备 Python 3.10 或更高版本，随后在终端执行。

```bash
git clone https://github.com/shumao469/strokeTime.git
cd strokeTime
python -m venv .venv
```

激活环境。Windows PowerShell 使用以下命令。

```powershell
.\.venv\Scripts\Activate.ps1
```

macOS 或 Linux 使用以下命令。

```bash
source .venv/bin/activate
```

安装工具并下载公开元数据。

```bash
python -m pip install --upgrade pip
python -m pip install -e .
stroketime download --directory data
stroketime summarize --metadata data/GSE337349_StrokeTime_metadata.rds --out results
```

下载步骤同时获取元数据字典。已有同名文件会被复用。汇总步骤打印统计摘要，并生成以下文件。

| 文件 | 内容 |
| --- | --- |
| `results/summary.json` | 细胞、研究、样本标签、类别计数及输入文件 SHA-256 |
| `results/sample_cell_counts.csv` | 按研究、样本、模型、时间和细胞类别汇总的细胞数 |

也可使用包含相同必要列的 CSV 元数据执行 `stroketime summarize --metadata metadata.csv --out results`。必要列为 `Repository.Study.ID`、`Repository.Sample.ID`、`cellclass`、`model`、`time.point` 和 `time.group`。

## 分析流程

1. 从 [GEO GSE337349](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337349) 获取元数据及字典。
2. 读取 RDS 数据框，检查关键字段并统计缺失值。
3. 按研究和样本标签汇总细胞数，保留模型、时间与细胞类别。
4. 记录输入文件的 SHA-256，便于复核运行来源。
5. 根据原研究的生物重复和对照信息制定后续留出设计。

## 项目结构

```text
strokeTime/
├── src/stroketime/cli.py     # 下载、读取与汇总入口
├── tests/test_cli.py         # 合成数据单元测试
├── docs/                     # 数据来源与使用边界
├── examples/                 # 实测汇总示例
├── pyproject.toml            # 安装配置
└── README.md
```

运行测试。

```bash
python -m unittest discover -s tests -v
```

## 数据与引用

- [StrokeTime 原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13695117/)
- [GEO 数据与补充文件](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337349)
- [原研究代码](https://github.com/jopeptid/StrokeTime-paper-code-repository)

使用图谱时请引用原研究及相关来源研究。完整原始计数矩阵由 GEO 提供，大小约 1.8 GB。本仓库的默认流程仅获取元数据，适合先完成样本设计核查。表达分析可在取得完整矩阵后使用相应的 R 或单细胞工具开展。

## 后续应用

可基于样本清单设计按研究留出、时间留出和细胞类别分层的评估。预测群体状态分布时，可比较上一时点延续、时间回归和最优传输，并结合原研究记录核实生物重复与数据来源。
