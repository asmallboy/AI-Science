# 寻找逃离银河系的恒星
[第二期研究摘要与复算资料](round2/README.md) · [第二期离线网页](round2/index.html)

项目核心资料在本地维护，公开代码、方法、报告和统计表同步至 GitHub。自第二期起，Google Drive 仅用于归档下载的观测数据。未核实目标的逐源报告、复核表与指向性查询保留在本地私有目录。第一期的历史备份保持原样。

## Project Galactic Escape · 第一期 · 2026-12-12

独立项目。仓库原有 `galactic-center/` 保持原样。这里的公开部分仅包含已发表目标、方法、来源和汇总统计。第一期未核实的名单、指向这些目标的查询和影像、交互报告和离线快照仅保存在私有工作区与所有者的 Google Drive。请勿公开上传私有包或启用其网页托管。

### 研究结论

四个 Gaia DR4 查询各截取 20,000 行，合并后 75,767 源。初筛达到 400 km/s 的 51,246 源中，9,183 源通过第一版严格门槛。数量包含大量极弱视差、异常光谱和观测选择效应，不能用于估算银河系高速恒星总量。六维总速和缺径向速度时的下限分开统计。第一期没有确认新的银河系逃逸星或速度纪录。对照样本、阈值统计、算法及其局限见 [公开研究摘要](index.html)。

### 公开复算

在 Linux、Python 3.12 下，从本目录运行。联网入口会请求约 41 MB 的 Gaia 表。先移至新的工作副本，可保留不同时间的快照。

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m scripts.open_sample
.venv/bin/python -m scripts.controls
.venv/bin/python -m scripts.screen
```

`queries/` 为实际执行的公开 ADQL 子集，`manifests/open-sources.csv` 保存时间、URL、大小和 SHA-256。没有 ORDER BY 的 TOP 会随服务器执行顺序改变。脚本报告字节差异，任何变化均须视为另一次取样。私有包内的原始快照支持精确复算。使用星表时将 `source_id` 读作字符串。坐标为 ICRS 度，Gaia DR4 参考历元 2017.5，距离 kpc，自行 mas/yr，速度 km/s。对照表中的 `rv`、`v_gc`、`v_ej` 来自文献，`gc_at_literature_d` 采用 DR4 自行与文献距离和 RV 重算。未给出的量留空。

### 私有离线复算

仅适用于获得未公开快照的项目所有者。完整归档解压后从本目录运行 `python -m scripts.reproduce`。如果使用轻量复算包，从私人备份文件夹将 23 个数字分卷和 5 个 archives-*.zip 放入同一目录，再先运行 `python -m scripts.bundle restore /path/to/parts`。各分卷、每个整文件会进行 SHA-256 校验。数据校验也可单独运行 `python -m scripts.archive`。联网恢复 `python -m scripts.archive --restore` 仅尝试缺失的 GET 资源，服务端更新可能导致校验不通过。不要混用不同批次。

附加 `--report` 重建 HTML 与 PDF，需本地 Chromium、Noto Sans CJK 及 Noto Serif CJK 字体。运行明细见私有包 `research-log/`。初筛表与重点复核分层保存，最终表为 `candidates/gaia.csv.gz`，另有两个独立图像试验表。后续补充的光谱只体现在 review 列中。

### 署名和使用

AI 在 Codex Cloud 中编写流水线、访问公开档案、计算并汇总。研究仍需人工独立复核。归档内容保留原作者和各档案的权利与引用要求，正式投稿前按各巡天的政策补全致谢。主要来源包括 [ESA Gaia](https://gea.esac.esa.int/archive/)、[Euclid](https://eas.esac.esa.int/)、[MAST](https://mast.stsci.edu/)、[IRSA](https://irsa.ipac.caltech.edu/)、[LAMOST](https://www.lamost.org/)、CDS、SDSS、DESI 和 Pan-STARRS。
