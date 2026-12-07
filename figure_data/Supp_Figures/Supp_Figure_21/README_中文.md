# Supplementary Figure 21：age-gap，不校正批次（覆盖 9 个组织）

生成日期：2026-12-05
上一版：`SuppFig21_noSizeLimit_20261205/`（age-gap + 全部批次校正，只有 7 个组织可估）

---

## 一、为什么去掉批次

上一版把 RIN、测序批次、unique mapped reads 全部纳入协变量。问题出在 Heart 和 Lung：

| 组织 | n | 批次数 | rank(C) | df | 结果 |
|---|---:|---:|---:|---:|---|
| Lung | 10 | 6 | 9 | **0** | 不可估 |
| Heart | 10 | 7 | **2** | 不可估 |
| Skin | 26 | — | 9 | 16 | ✓ |

设计矩阵的秩 = 截距 + age + RIN + reads + (批次数−1)。Lung 有 6 个批次，仅这一项就吃掉 5 个自由度，再加上 age/RIN/reads 正好把 10 维空间张满，残差恒为 0，偏相关变成 0/0。

而且批次在这两个组织里和年龄高度混杂：`R²(age ~ batch)` Lung **0.524**、Heart **0.182**，是所有组织里最高的两个。即使能估，批次和年龄也分不开。

**去掉批次后**：

| 组织 | rank(C) | df |
|---|---:|---:|
| Heart | 4 | **5** |
| Lung | 4 | **5** |
| 其他 7 个组织 | 4 | 21–55 |

`rank(C)` 在所有组织都恒等于 4（截距 + age + RIN + log reads），因此 **9/9 个组织全部可估**。

---

## 二、主模型的代价（必须写进论文）

主模型 `gap_noBatch` = `age + RIN + unique mapped reads`，**未控制测序批次**。

这是明确的方法学妥协：Heart 和 Lung 的批次效应没被校正，而这两个组织恰好是批次与年龄混杂最严重的。其余 7 个组织本来能控批次，现在为了统一口径也放弃了。

**可选的两套方案**：

| 方案 | 覆盖组织 | 控批次 | 建议 |
|---|---:|---|---|
| A：`gap_full`（上一版） | 7 | 是 | 统计更严谨，但只有 7 个组织 |
| B：`gap_noBatch`（本版） | **9** | 否 | 覆盖完整，但 Heart/Lung 未控批次 |
| C：分层（推荐） | 9 | 7 个组织控、2 个不控 | 二份结果并列，图中明确标注 |

本版实现的是方案 B。如果论文要写"9 个组织"，必须同时说明批次未被校正。

---

## 三、结果对比

| 指标 | `gap_full`（控批次，7 组织） | `gap_noBatch`（不控批次，9 组织） |
|---|---:|---:|
| 可估组织 | 7 | **9** |
| 显著 组织-通路 组合 | 3668 | **4613** |
| 去重显著通路 | 1943 | **2067** |
| 152 分母命中 | 139/152 | **144/152** |
| ≥2 组织显著 | 114 | **125** |
| ≥3 | 65 | **93** |
| ≥4 | 36 | **79** |
| ≥5 | 9 | **61** |
| ≥6 | 2 | **30** |
| ≥7 | 0 | **11** |

**跨组织广度提升非常明显**：≥5 组织从 9 条升到 61 条，≥7 组织从 0 条升到 11 条。原因是补回了两个组织（Heart、Lung），而这些通路原本可能就在这两个组织里显著；但因为只有 7 个组织可测，所以无法体现。

---

## 四、图

`figure/Supplementary_Figure_21_age_gap_noBatch.{pdf,png}` — **144 节点，1186 边**

编码规则不变：圆半径 = −log10 FDR（sqrt 映射，FDR 越小圆越大），填充 = 功能大类，边 = 基因集 Jaccard ≥ 0.20，节点按"≥1 个组织 FDR<0.05"纳入，跨组织不要求方向一致。

复现：

```bash
NETWORK_ROT_DEG=0 NETWORK_LEGEND_CORNER=right NETWORK_PAGE_ASPECT=1.2 \
NETWORK_CANVAS_SCALE=2.2 NETWORK_NODE_SHRINK=1.5 NETWORK_MODULE_GAP=5.0 \
NETWORK_GAP_EQ=0.45 NETWORK_VARIANT=age_gap_noBatch \
NETWORK_ROW_LIFT_MODULE="DNA replication, repair and chromatin" \
NETWORK_ROW_LIFT_DY=unalign \
NETWORK_OUT_DIR="$PWD/figure" NETWORK_INPUT_DIR="$PWD/figure/input" \
Rscript figure/Supp_Figure_21_covariate_adjusted.R
```

---

## 二·补、分类改为官方口径（2026-12-06）

上一版模块颜色查的是 `left_panel_147_major_category.csv`——旧的 147 条左图通路宇宙。
网络节点实际筛选的是 152 条 Nature 集，两套通路集不同，于是 5 条通路查不到分类，
被 `mk_nodes.R` 的兜底语句 `n[is.na(major_category), ... := "Other cellular processes"]`
静默塞进灰簇。同时旧脚本里多 topic 通路取的是 `sorted(tops)[0]`（字母序），
与它自己 README 写的"取更靠近根者"不符。

现在改为单一规则：**Reactome / KEGG 用官方层级，Hallmark 用手工归类**。

| | 规则 | 结果 |
|---|---|---|
| Reactome | 官方 `LowerLevelPathway2Topic_Human.txt`；多 topic 时按 `ReactomePathwaysRelation.txt` 的 DAG 取**图距离最近**的 topic | 逐条可重算 |
| KEGG | 官方 `br08901` L1>L2，按 **ID** 解析（`KEGG_LYSOSOME`→hsa04142、`KEGG_PARKINSONS_DISEASE`→hsa05012 是 MSigDB 改名） | 逐条可重算 |
| Hallmark | 官方无层级，沿用已确认的手工归类（证据见 `Aging_pathway_category_20261113/data/hallmark_manual_proposal.csv`） | 15 条不变 |

新表：`figure/input/left_panel_152_major_category.csv`（152 行，由
`build_major_category_152.py` 生成）。兜底语句已删除，改成查不到就 `stop()`。

### 改了哪些通路

多 topic 取最近根（5 条，全部 `Cell cycle` → `DNA replication`）：

| 通路 | 直接父节点 | 官方 topic | 图距离 |
|---|---|---|---:|
| `REACTOME_SYNTHESIS_OF_DNA` | S Phase / DNA Replication | Cell Cycle; DNA Replication | DNA Rep = 1 |
| `REACTOME_ACTIVATION_OF_THE_PRE_REPLICATIVE_COMPLEX` | DNA Replication Pre-Initiation / G1-S | 同上 | DNA Rep = 2 |
| `REACTOME_DNA_STRAND_ELONGATION` | Synthesis of DNA | 同上 | DNA Rep = 2 |
| `REACTOME_SWITCHING_OF_ORIGINS_TO_A_POST_REPLICATIVE_STATE` | Synthesis of DNA | 同上 | DNA Rep = 2 |
| `REACTOME_ORC1_REMOVAL_FROM_CHROMATIN` | Switching of origins… | 同上 | DNA Rep = 3 |

新补进 147 表缺失的 4 条（原本被兜底进灰簇）：

| 通路 | 组织数 | 新归属 |
|---|---:|---|
| `REACTOME_CELL_CYCLE` | 6 | Cell cycle and proliferation |
| `REACTOME_CELL_CYCLE_MITOTIC` | 6 | Cell cycle and proliferation |
| `REACTOME_METABOLISM_OF_RNA` | 6 | Translation and protein homeostasis |
| `REACTOME_METABOLISM_OF_LIPIDS` | 2 | Metabolism |

### 模块数变化（144 节点）

| 模块 | 旧 | 新 |
|---|---:|---:|
| Cell cycle and proliferation | 33 | **30** |
| DNA replication, repair and chromatin | 17 | **22** |
| Metabolism | 11 | **12** |
| Translation and protein homeostasis | 9 | **10** |
| Other cellular processes | 11 | **7** |
| 其余 6 类 | 不变 | 不变 |

节点总数仍 144，组织覆盖分布不变（1:19 2:32 3:14 4:18 5:31 6:19 7:11，≥k 级联
144→125→93→79→61→30→11→0 与旧版逐位一致）——改的只是归属，不是显著性。

边：1186 → **1215**。新增的 29 条是同模块判定放宽后补上的真实基因集重叠
（Jaccard ≥ 0.20 本来就成立，旧版因 `same_module` 比较被过滤），无一条消失。

### 布局参数随之改变

DNA 簇从 17 个节点变成 22 个，簇半径变了，原来那套 `ROT=-12 / GAP=6.0 / CANVAS=2.4`
把 `Development and ECM` 甩到左侧孤立位。参数改为 **`ROT=0 / GAP=5.0 / CANVAS=2.2`**。

抬升量也改为自适应：`NETWORK_ROW_LIFT_DY=unalign` 让模块回到**底行对齐之前**的高度
（`y_rot`），而不是写死 12.49——写死的数字在节点数一变就失效（22 节点时 12.49 会让
标签压在圆上，脚本直接报错）。抬升后标签会在新位置重排。

圆半径校验：`r_plot` 范围 0.367–1.467，与上一版逐位相同。

### DNA replication 簇抬离底行（`NETWORK_ROW_LIFT_*`）

底行把 4 个模块钉在同一条基线上，只有在 4 个簇尺寸相近时才读成"一排"。`DNA replication, repair and chromatin` 有 17 条通路、印刷高度约 9 单位，是底行里最高的一个；它坐在基线上时会向上插进 `Cell cycle` 与 `Translation` 之间的空隙。

`NETWORK_ROW_LIFT_MODULE` + `NETWORK_ROW_LIFT_DY` 让该模块连同它的标签**整体刚性平移**（`+12.49` 布局单位，即向上），圆点间距、簇内边、标签与本簇圆盘的相对位置全部不变。抬升在标签布局完成之后执行，因此其余 10 个标签保持布局算法给它们的位置。

- 校验：平移后重算所有圆对，重叠对 = 0；标签对圆/其他标签/图例仍全部无碰撞（脚本内 `stopifnot`）。
- 不带这两个变量时，输出与改动前逐字节一致（默认行为不变）。

**实现要点（否则会连带挪动别的标签）**：抬升必须放在 `bottom row baselines` 之后。早期版本在底行对齐**之前**就抬升，会把该模块从底行集合里剔除，使 `ROW_BASE` 重算、`Metabolism` 标签跟着下沉 6 pt。现在的做法是先让标签布局按原样跑完，再整体平移。

参数演进：`1.9/4.0/1.9/0.85` → `2.2/5.0/1.9/0.85` → `2.4/6.0/1.5/0.85` → `2.4/6.0/1.5/**1.2**`（画布/模块间距/节点缩放/页幅宽高比）。

`NETWORK_PAGE_ASPECT` 从 0.85 提到 1.2 后，标签最大离簇距从 24.2 降到 **13.7** 单位——页面变宽，水平排列的标签有更多横向落脚空间，不必再沿垂直方向远走。圆点位置不变，只是页幅变大。

---

## 五、一个已修正的布局缺陷：橙色簇贴在绿色簇上

上一版 `CANVAS=1.9 / MODULE_GAP=4.0` 里，**橙色（Cellular stress and homeostasis，3 条）几乎贴在绿色（DNA replication, repair and chromatin，17 条）上**：

| | 上一版 | 本版 |
|---|---:|---:|
| 橙绿质心距 | **5.5** 单位 | **58.9** 单位 |
| 最近节点圆心距 | **1.15** 单位 | 52.47 单位 |

这不是生物学关系，是模块打包的几何巧合：橙色只有 3 条通路且 FDR 强度低（跨 5/2/1 个组织），圆很小；小簇的圆盘半径只有约 1.5–2 单位，`spiral_place` 按"离画布中心最近"选位，就把它塞进了绿色簇旁边。把模块间距提到 5.0、画布提到 2.2 后才分开。

**注意这是纯版式问题，不改变任何数据**：橙色 3 条通路照旧，绿色 17 条照旧，只是位置分开了。

### 已修复：Cell cycle 标签离簇过远（39.4 → 15.9 单位）

最大簇 `Cell cycle and proliferation`（33 个节点）的圆盘被 33 个圆填满，标签在簇内找不到空位。上一版它被推到 39.4 单位外，落在 `Translation and protein homeostasis` 旁边。

定位到两个并存的缺陷：

1. **锚定模块只尝试 7 个固定角度**（±60° 内的 `0, ±0.35, ±0.7, ±1.05`）。33 个圆把这个扇区占满后，标签只能沿原方向一路外移。改为在首选中方向上做**全周扫描**（粗到细，`seq(0.30, pi, by=0.30)` 双侧），偏好方向仍然优先。
2. **引线（leader）计算了却从未绘制**。脚本里有完整的 `lead` 表构造、包含"引线不得穿过任何圆或其他标签"的碰撞检测，但 `ggplot` 里只有节点和边两个 `geom_segment`，缺了 `lead` 的那一个。补上后，即使标签离簇稍远，也有细线明确指向它所属的簇。

修完的效果：

| | 修正前 | 修正后 |
|---|---:|---:|
| Cell cycle 标签距质心 | **39.4** 单位 | 17.5 单位（全部标签 5.7–17.5）|
| 标签重叠 | 有（Cell cycle 与 Development and ECM） | **无** |
| 引线 | 全部缺失 | 11 条中 10 条绘出 |

（`Development and ECM` 的引线因会穿过其他标签而按设计跳过；该模块 4 个圆紧邻标签，靠邻近即可认读。）

### Development and ECM 已移到底部（旋转 −12°）

`Development and ECM` 只有 4 条通路，是第二小的模块。原来它落在画面右侧、距最近的 `Signal transduction` 22.4 单位，看起来像脱离主体。

打包算法按"离画布中心最近"逐个放模块，大簇先放占满中心，小簇必然落到外圈，所以**靠调间距和改代价函数都拉不近**（试过降到 3.0/3.5/4.0 会让布局崩塌；改成"贴近最近邻"会把 `Other cellular processes` 甩到页顶）。

真正有效的办法是**旋转**。先用各模块在旋转前的极角算出目标角度：

| | 值 |
|---|---:|
| ECM 旋转前极角（y 向上，0=右） | −78.1° |
| 要让它落到正下方（−90°） | `ROT_DEG = −12°`，即再逆时针转 98° |
| 原角度 | 70° |

`ROT_DEG = −12` 后，ECM 与 `Metabolism`、`Signal transduction`、`DNA replication` 同处底部一排，距最近簇缩到约 20 单位内。

旋转角度已参数化（`NETWORK_ROT_DEG`），标签始终保持水平，不受角度影响。

### 同时修复：图例位置未同步到碰撞检测

图例移到右上角后，`leg_box_for()` 仍按左边缘计算预留区，导致碰撞检测以为左上角被图例占用，把 `Cellular stress` 标签推到左上角、引线横穿半页。

修法：`leg_box_for()` 现在跟随 `LEG_CORNER`，右侧时从 `x_lim[2]` 反推。修完 11 个标签全部回到 5–17.5 单位以内，无长引线。

## 六、颜色与模块（11 类，144 个节点）

| 颜色 | HEX | 模块 | 节点数 |
|---|---|---|---:|
| 🟦 蓝灰 | `#6E8FB6` | Cell cycle and proliferation | 33 |
| 🟫 陶土 | `#C88E7A` | Signal transduction | 27 |
| 🟩 灰绿 | `#8AAE85` | DNA replication, repair and chromatin | 17 |
| 🟨 芥黄 | `#C5B36A` | Immune and inflammatory response | 16 |
| ⬜ 中灰 | `#B0B0B0` | Other cellular processes | 11 |
| 🟪 淡紫 | `#A08DBE` | Metabolism | 11 |
| 🟦 青绿 | `#7FB2AD` | Translation and protein homeostasis | 9 |
| 🩷 藕粉 | `#C790A6` | Disease-associated | 9 |
| 🔵 浅蓝 | `#9CBFD2` | Development and ECM | 4 |
| 🟤 棕褐 | `#B9A88F` | Transcription and gene regulation | 4 |
| 🟠 橙 | `#D9A85F` | Cellular stress and homeostasis | 3 |

颜色只编码功能归属，不编码显著性；显著性由圆的大小表示。

---

## 七、至少 k 个组织显著的通路数

分母 = **9 个组织**（本版全部可估）。

| 至少 k 个组织显著 | 唯一通路数 |
|---:|---:|
| **≥1**（图中全部节点） | **144** |
| ≥2 | 125 |
| ≥3 | 93 |
| ≥4 | 79 |
| ≥5 | 61 |
| ≥6 | 30 |
| ≥7 | 11 |
| ≥8 | 0 |
| ≥9 | 0 |

精确分布（恰好 k 个组织）：

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 通路数 | 19 | 32 | 14 | 18 | 31 | 19 | 11 |

校验：19+32+14+18+31+19+11 = **144** ✓；级联 144→125→93→79→61→30→11→0 ✓

### 各模块的组织广度

| 模块 | 总数 | ≥2 | ≥3 | ≥4 | ≥5 | ≥6 |
|---|---:|---:|---:|---:|---:|---:|
| Cell cycle and proliferation | 33 | 31 | 27 | 24 | 21 | 10 |
| Signal transduction | 27 | 22 | 17 | 13 | 7 | 2 |
| DNA replication, repair and chromatin | 17 | 16 | 4 | 2 | 2 | 2 |
| Immune and inflammatory response | 16 | 13 | 9 | 8 | 4 | 2 |
| Other cellular processes | 11 | 11 | 7 | 5 | 4 | 3 |
| Metabolism | 11 | 9 | 9 | 7 | 5 | 2 |
| Translation and protein homeostasis | 9 | 9 | 9 | 9 | 7 | 3 |
| Disease-associated | 9 | 6 | 4 | 4 | 4 | 2 |
| Development and ECM | 4 | 3 | 3 | 3 | 3 | 2 |
| Transcription and gene regulation | 4 | 3 | 3 | 3 | 3 | 2 |
| Cellular stress and homeostasis | 3 | 2 | 1 | 1 | 1 | 0 |

**值得注意**：

1. **细胞周期模块最稳**：33 条中 21 条跨 ≥5、10 条跨 ≥6。补回 Heart/Lung 后这个模块的跨组织一致性最高。
2. **DNA 修复模块依旧断裂**：17 条有 16 条跨 ≥2，但只有 4 条跨 ≥3、2 条跨 ≥5。这个模块的通路在单个组织显著，但很难跨多个组织复制。
3. **翻译与蛋白稳态最"全"**：9 条中 9 条跨 ≥4、7 条跨 ≥5。
4. **没有一条通路在全部 9 个组织显著**（≥8 为 0）。所以图注不能写"跨所有组织的共识通路"。

---

## 八、目录

```
SuppFig21_noBatch_20261205/
├── README_中文.md
├── figure/
│   ├── Supp_Figure_21_covariate_adjusted.R
│   ├── input/right_panel_network_{nodes,edges}.csv
│   ├── Supplementary_Figure_21_age_gap_noBatch.{pdf,png}
│   └── validation_results/
├── results/gsea_nobatch.csv       9 组织 × 2 模型 × 3154 通路
├── audit/model_diagnostics_nobatch.csv   自由度与可估性
└── scripts/
    ├── model_nobatch.py            偏相关（age+RIN+reads，不含批次）
    ├── gsea_nobatch.R              无尺寸限制 fgsea
    └── mk_nodes.R                  152 分母的节点/边
```

---

## 九、必须注意

1. **本版未控批次**。这是为覆盖 9 个组织付出的代价，论文中必须明确写出，不能与上一版（控批次）混为一谈。
2. **152 分母依然不是 158**。缺的 6 条（如 `REACTOME_CHROMATIN_MODIFYING_ENZYMES`）在 MSigDB 2026.1.Hs 已不存在，无法恢复。
3. **没有通路跨全部 9 个组织显著**（≥8 为 0，≥7 只有 11 条）。
