# 银心暗星搜寻

**2026 年 12 月 12 日 · Codex Cloud · 探索性研究，未经同行评议**

**[在线阅读《在银心寻找更快的恒星》](https://asmallboy.github.io/AI-Science/)**　·　[单文件 HTML 下载入口](https://asmallboy.github.io/AI-Science/#download)　·　[分期报告和 PDF](https://asmallboy.github.io/AI-Science/archive.html)

**我们复查了 2002 至 2025 年的银心影像，没有确认此前未编目的恒星，也没有刷新速度纪录。**

M07 的两段记录相隔九年。现在还不能证明照片上是同一颗星。T01 与旁边的亮点难以分开。能反复找回的 T02 很可能是已知恒星 S0-60。

### 用同一批照片复查三个位置

第十一期共复查了 104 天。最初辨认和核对三条轨迹时用过其中 24 天。把这 24 天全部去掉，余下 80 天，三个位置逐日对照。

| 查找位置 | 通过全部检查 | 判断 |
| --- | ---: | --- |
| M07 | 0 / 80 天 | 跨年轨迹未获验证。6 AU 和 500 AU 都是拿来试算的近心距，不能当成测量值。 |
| T01 | 0 / 80 天 | 计入邻近光源后，证据不足以确认还有一颗星。 |
| T02 | 21 / 80 天 | 推算的位置和已知恒星 S0-60 吻合，用作对照。 |

未通过全部检查，仍可能有暗星被邻星遮住。这组比较使用第十一期已有的影像，没有新增观测。

[查看逐日结果，下载 CSV](https://asmallboy.github.io/AI-Science/#ledger) · [核对原始记录](data/11/review.csv)

<details>
<summary>如何从原始记录重算这 80 天</summary>

只要某天有一个目标的 `trained` 为真，就将这一天从三组中一起去掉。在剩下的日期中，对每个目标分别计算 `allpass` 为真的日期数。同一晚即使多个波段通过，也只计一次。

```python
import pandas as pd

rows = pd.read_csv("data/11/review.csv")
used = rows.loc[rows["trained"], "date"]
common = rows.loc[~rows["date"].isin(used)]
print(common["date"].nunique())
print(common.groupby(["tag", "date"])["allpass"].any().groupby(level="tag").sum())
```

</details>

[第 11 期 PDF](https://asmallboy.github.io/AI-Science/reports/GC-11.pdf) · [第 11 期网页](https://asmallboy.github.io/AI-Science/reports/11.html) · [数据与代码 ZIP](https://github.com/asmallboy/AI-Science/raw/refs/heads/main/galactic-center/data/11/GC11-data.zip) · [逐夜交互图集](https://asmallboy.github.io/AI-Science/reports/atlas.html)

### 阅读与下载

- [研究全文](https://asmallboy.github.io/AI-Science/) 通过 GitHub Pages 显示，手机或电脑均可打开。[复核结果](https://asmallboy.github.io/AI-Science/#report) 和 [资料库](https://asmallboy.github.io/AI-Science/#library) 可直接跳转。若仓库的 PDF 预览空白，请从 [报告目录](https://asmallboy.github.io/AI-Science/archive.html) 打开。
- 完整单文件约 35.6 MB。在网页点击“单文件下载”，保存后用新版浏览器打开。内置十一期图文、逐夜交互图集、四份前期 PDF、37 份 CSV 和一张运动图。资料库可按文件名和格式查找原有 81 份资料。
- 内置的分期图文将 ZIP 链接指向仓库。下载 ZIP、分期 PDF 和原始交付文件、查阅外部文献需要联网。[单文件在线副本](https://asmallboy.github.io/AI-Science/galactic-center.html) 与本目录的 `index.html` 一致。

## 第十一期的原统计

原报告对每个目标分别剔除初选时用过的观测日，所以最后一列的分母不同。

第十一期使用 4,523 份成像文件，按日期、仪器、波段与检验批次分成 122 组，覆盖 104 个观测日。每个日期最多计一次。先分别检查两半影像上的亮峰，再让两种不同的星像模型同时拟合周围恒星。表中“同时通过”要求三项检查在同一组均通过。

| 目标 | 重建通过 | 两种拟合均通过 | 同时通过 | 去除各自初选日后通过 |
| --- | ---: | ---: | ---: | ---: |
| M07 | 6 天 | 3 天 | 1 天 | 0 / 93 天 |
| T01 | 5 天 | 0 天 | 0 天 | 0 / 95 天 |
| T02（对照） | 47 天 | 48 天 | 40 天 | 28 / 91 天 |

M07 唯一同时通过的观测日是 2019 年 6 月 30 日。这一天已经用来计算轨道，不能再用来验证轨道。

- [逐组复核](data/11/review.csv) 与 [本轮调取文件清单](data/11/inventory.csv)
- [2027–2034 年候选位置](data/11/forecast.csv) 与 [台站可见时段（UTC）](data/11/slots.csv)
- [第 10 期文献轨道与速度复核表](data/10/S-stars.csv)

预报按已有的条件轨道或自行外推，单位为相对 Sgr A* 的毫角秒，东、北为正。不同设定下的通过次数共用同一批观测，不能视为独立的发现概率。

## 报告与数据

[分期下载目录](https://asmallboy.github.io/AI-Science/archive.html) 提供各期 HTML 原件。早期报告保留了当时的假设和数值。追踪同一候选时，请同时查阅后续复核。

| 期次 | 研究主题 | PDF | 网页 | 数据与复算资料 |
| --- | --- | --- | --- | --- |
| 11 | 银心的两个暗弱光点 | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-11.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/11.html) | [资料](data/11/) |
| 10 | 谁比 S301 更快？ | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-10.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/10.html) | [资料](data/10/) |
| 09 | M07 的跨年连线与轨道歧义 | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-09.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/09.html) | [资料](data/09/) |
| 08 | M07 的邻星与光谱检验 | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-08.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/08.html) | [资料](data/08/) |
| 07 | M07 的 ERIS 光谱复查 | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-07.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/07.html) | [资料](data/07/) |
| 06 | M07 与四段曝光里的光点 | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-06.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/06.html) | [资料](data/06/) |
| 05 | 银心东侧的十二夜 | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-05.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/05.html) | [资料](data/05/) |
| 04 | 第五个点还能用吗？ | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-04.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/04.html) | [资料](data/04/) |
| 03 | 五个位置，几条轨道？ | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-03.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/03.html) | [资料](data/03/) |
| 02 | 银心西北侧的光点再追踪 | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-02.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/02.html) | [资料](data/02/) |
| 01 | 在银心寻找更快的恒星 | [阅读](https://asmallboy.github.io/AI-Science/reports/GC-01.pdf) | [在线阅读](https://asmallboy.github.io/AI-Science/reports/01.html) | [资料](data/01/) |

[第 01–05 期合订本 PDF](https://asmallboy.github.io/AI-Science/reports/GC-reports-01-05.pdf) · [第 01–05 期 HTML 合集](https://github.com/asmallboy/AI-Science/raw/refs/heads/main/galactic-center/collections/GC-reports-01-05.zip)

## 第 11 期复算

[直接浏览代码与输入](reproduce/11/) · [方法、坐标和字段说明](reproduce/11/README11.txt) · [核验脚本](reproduce/11/verify11.py)

安装 Python 3、NumPy、pandas 与 SciPy 后，从仓库根目录执行以下命令。也可以只下载第 11 期 ZIP，解压后在其根目录执行后两行。

```bash
cd galactic-center/reproduce/11
python verify11.py --quick
python verify11.py
```

快速检验核对文件摘要、统计与基准预报。完整检验从 2020 年 7 月 31 日留出组的四幅配准中值图复算联合拟合、图像重建和双模板检验。重算可见时段另需 Astropy。复算包保留这组像素和其余观测的清单、逐组结果及复查方法，完整原始 FITS 需按清单从观测档案获取。

## 前期专项研究

| 内容 | 研究报告 | 附件 |
| --- | --- | --- |
| S301 的近心速度与文献复核 | [PDF](https://asmallboy.github.io/AI-Science/reports/S301.pdf) | [代码与表格](https://github.com/asmallboy/AI-Science/raw/refs/heads/main/galactic-center/earlier/S301-data.zip) |
| 银心暗弱恒星初查 | [PDF](https://asmallboy.github.io/AI-Science/reports/GC-search.pdf) | [初查资料](https://github.com/asmallboy/AI-Science/raw/refs/heads/main/galactic-center/earlier/GC-review.zip) |
| 2018–2025 年干涉观测扩展 | [PDF](https://asmallboy.github.io/AI-Science/reports/GC-extended.pdf) | [数据与程序](https://github.com/asmallboy/AI-Science/raw/refs/heads/main/galactic-center/earlier/GC-extended.zip) |
| 2002–2023 年 VLT 与 Keck 近红外影像 | [PDF](https://asmallboy.github.io/AI-Science/reports/GC-archive.pdf) | [数据与程序](https://github.com/asmallboy/AI-Science/raw/refs/heads/main/galactic-center/earlier/GC-archive.zip) · [位置表](earlier/GC-positions.csv) · [运动图](earlier/GC-motion.png) |

## 数据来源和完整性

数据来自 [Keck Observatory Archive](https://koa.ipac.caltech.edu/)、[ESO Science Archive](https://archive.eso.org/) 及各期列明的星表和论文。原始资料的引用与使用条件以相应档案及作者说明为准。主要参考包括 [Gillessen 等的轨道表](https://arxiv.org/abs/1611.09144)、[GRAVITY 多星轨道测量](https://arxiv.org/abs/2112.07478) 与 [S301 文献](https://arxiv.org/abs/2607.12664)。

[MANIFEST.csv](MANIFEST.csv) 记录 81 份原始交付文件的路径、字节数和 SHA-256。[SHA256SUMS](SHA256SUMS) 另含本目录的说明、单文件合订版与解包后的复算文件。在本目录运行 `sha256sum --check SHA256SUMS` 可逐项验证。
