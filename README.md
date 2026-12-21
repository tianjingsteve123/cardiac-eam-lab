# 心脏三维标测，颜色从哪里来？

[英文版](https://tianjingsteve123.github.io/demos/cardiac-eam/) · [在线演示](https://tianjingsteve123.github.io/cardiac-eam-lab/) · [中文报告](https://tianjingsteve123.github.io/cardiac-eam-lab/cardiac-eam.pdf) · [激动回放](https://tianjingsteve123.github.io/cardiac-eam-lab/activation.gif) · [代码和数据 ZIP](https://tianjingsteve123.github.io/cardiac-eam-lab/starter.zip)

以 CARTO 3 左心室窦律标测为例，比较电图、采样坐标和网格着色。网页不依赖外部脚本。原始地图、教学插值和非接触数值实验三个部分使用不同的输入，不能相互充当临床真值。研究资料核对至 2026-12-19。

## 快速运行

下载并解压 starter.zip，进入解压目录。如果只下载了 starter.py，首次运行会从 PhysioNet 下载所需的 17 个文件，解压包内则无需联网。用 Python 3.9 或更高版本，无需先装分析软件。

```sh
python3 starter.py
python3 explore.py
python3 starter.py --export pt1.json
python3 workbench.py --export case.json
python3 -m unittest test_workbench
```

starter.py 生成 4 条记录的简例。workbench.py 使用 checksums.txt 和 starter.py 生成网页内嵌的完整 case.json。两个导出文件须尚不存在。最后一条命令核对波形、重复采样点、偏移实验和有向图。网页的 HTML 含内嵌的完整 JSON、绘图源码、流程图及脚本。若要在项目中替换数据，须同时更新写入文案的统计数字和示例，不能只换文件。

- Pt1 有 157 个电图 ID，对应 132 个不同顶点。4,268 个顶点，8,742 个三角面，3,651 个顶点有值，617 个顶点缺值。第一个顶点的 Python 编号为 0。以 XYZ 完全相等连接，仅对当前样例验证。
- Pt1/P1003、P1007、P1011 都位于 Python 编号 2737 的顶点。峰峰值按 WFDB 头文件增益换算，时间窗为样本 1900 到 2200，含两端。原始数据经 CARTO 滤波，作者说明只有末搏可靠。标注的时间为相对记录开始、从零计的毫秒，与地图的 LAT 参考不同。
- 地图列名为 Voltage 和 LAT，没有把单位写入表头。网页按通行的 mV 和 ms 显示。教学插值在网格边上搜索 4 个最近的采样顶点，用 1/d² 加权。距离阈值 10 时显示 1,859 个顶点。缺值不会冒充 0。实际操作产生的消融点单独叠加，未标记治疗成败。
- 解析器针对 Pt1 的文件结构，已验证 157 组记录。全库研究请用 [WFDB](https://wfdb.readthedocs.io/) 并按患者划分。复核时将坐标重叠的记录放入同一组。

## 工作台与外部项目

[双记录对照](https://tianjingsteve123.github.io/cardiac-eam-lab/?record=71&compare=1003&window=80&map=pp#lab) · [两步传播路径](https://tianjingsteve123.github.io/cardiac-eam-lab/?view=graph&record=500&path=2737-2736-1040#lab) · [15 ms 临界实验](https://tianjingsteve123.github.io/cardiac-eam-lab/?delay=15#cycle)

双记录按各自记录起点对齐，每行共用毫伏刻度。实线和虚线分别对应主记录与对照记录。用鼠标、触屏或方向键读取同一时间的电压。峰峰值之差按主记录减对照记录计算。传播图按地图 LAT 排序，路径 2737 → 2736 → 1040 的累计时间差为 6.83 ms。可复制视图链接保留当前设置。

在下方实验说明指定的 OpenDGM 环境中运行 `python ring.py --sweep`，逐一比较 0–16 ms 的合成延迟。15 ms 时，网页按整数毫秒计算，3 → 4 的比值恰为 2.00 mm/ms。OpenDGM 0.5.2 存储相位时发生舍入，比值略超上限，因而剔除该边。算法剔边不能证明组织传导阻滞。

- 选 P71，将时间窗从 1900–2200 ms 缩至 2010–2090 ms，峰峰值从 1.389 变为 0.453 mV。网页用同位置中位数着色，每个位置一个点。A、P、U 分别表示异常、生理、未确定。橙色区间为专家标注，红点为窗内波峰与波谷。3 条曲线分别使用自己的电压刻度。
- 在“覆盖与定位”中选“定位偏移”。沿 X 轴平移 2 个原坐标单位，132 个位置中有 86 个的最近顶点改变。这是假设的坐标误差。[Anser EMT](https://github.com/AnserEMT) 仅用作电磁定位工程参考。
- 在“传播图”中沿网格边用 Dijkstra 寻找间距小于 7 的 314 对位置，剔除 8 对 LAT 相等的点。按 0.20 至 2.00 的距离与时间差比值筛选，得到 197 条边、100 个关联位置。方向严格按单一 LAT 递增，必然无环。该图不能识别室速靶点。
- [OpenEP](https://openep.io/) 的 Python 实验读取已转换的 MATLAB 示例 2。[OpenDGM](https://opendgm.ugent.be/) 使用独立合成八点环。[AugmentA](https://github.com/KIT-IBT/AugmentA) 仅核对其左心房样本的几何和字段。原始左室样本不用于心房建模。三个实验均有独立脚本。
- [在线实验说明](https://tianjingsteve123.github.io/cardiac-eam-lab/#tools) · [运行环境与版本](experiments.md) · [Python 工作台](workbench.py)。所有定位偏移、邻接阈值与窗口参数均用于教学，未经设备验证。

## Experiments

### 非接触反演

mfs_demo.py 是独立的同心球模型。[Shu Meng 等的原理文章](https://doi.org/10.3389/fphys.2022.873049) 采用真实几何等条件，本例仅检验解析场的衰减与正则化敏感性。可在 Python 3.9 虚拟环境中运行。完整输出见 mfs_results.txt。

```sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy==1.26.4
.venv/bin/python mfs_demo.py
.venv/bin/python -c 'from mfs_demo import demo; demo(1e-4)'
```

### MAGIC-LAT

[Hellar 等原论文](https://doi.org/10.1109/TBME.2022.3166447) 使用 4 人的 7 张地图。此处只用合成网格运行未经修改的 [上游核心函数](https://github.com/jenniferhellar/magic-lat/blob/5554944b6e9e1319007404c18da3d54d127e5534/magicLAT.py)，它按 GPL-3.0 发布，下载包不包含该上游文件。以下接续使用上面的虚拟环境。实测 macOS arm64、Python 3.9.6，原仓库要求 robust-laplacian 0.2.2，在该环境缺合适的预编译包，这里用 1.1.0。没有复现整篇论文的比较结果。

```sh
curl -fLsS https://raw.githubusercontent.com/jenniferhellar/magic-lat/5554944b6e9e1319007404c18da3d54d127e5534/magicLAT.py -o magicLAT.py
.venv/bin/python -m pip install scipy==1.13.1 robust-laplacian==1.1.0
.venv/bin/python magic_demo.py
```

5×5 平面网格只给 16 个边界值，中央 9 个点用于评估。已知线性场下，留出点 MAE 为 0.01237 ms。只修改未测中心真值，中心从 10 变成 40 ms，预测仍为 9.9887 ms。对 −40 和 +40 ms 的分段常数场，边阈值取 50 或 100 时，MAE 为 0.04321 和 19.19300 ms。这一阈值仅用于合成示例。上游实现形成稠密矩阵后求逆，大网格使用前要重新评估内存和数值稳定性。

## 署名与使用边界

代码和节选数据用于非商业学习与研究，不能用于医疗决策。原始数据版权归作者，以下条款适用于使用和再分享。配套源代码、教学文字和本项目对数据的改编按 [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/) 提供。使用时保留署名、来源及改动说明，非商业使用且以相同方式共享。所引其他代码和原论文按各自许可使用。

- Orrù M, Baldazzi G, Zirolia D, Bertagnolli L, Viola G, Solinas MG, Pani D. [Annotated dataset of post-ischemic ventricular tachycardia electrograms (ARGO), version 1.0.0](https://doi.org/10.13026/8gh2-e660). PhysioNet, 2026. [文件说明](https://physionet.org/files/argo/1.0.0/README.txt)。
- Orrù M et al. [The ARGO dataset: annotated and delineated intracardiac electrograms of post-ischemic ventricular tachycardia](https://doi.org/10.1371/journal.pone.0350993). PLOS ONE 21(6), 2026.
- Pollard T et al. [PhysioNet as a global platform for biomedical research](https://doi.org/10.1038/s44360-026-00096-z). Nature Health, 2026.
- 数据包中的 Pt1 是节选，5 个几何和标测表格、157 组 .dat、.hea 和 .annotation_consensus 均保留原始字节。使用原站点的 SHA256SUMS.txt 逐一核验。另附原始全库 README，已更名为 README-ARGO.txt。网页截取双极、单极和体表 II 导联波形并以 3D 网格、颜色、教学插值及 LAT 关键帧作二次展示。完整数据和各作者的其他记录应从 [PhysioNet](https://physionet.org/content/argo/1.0.0/) 获取。
