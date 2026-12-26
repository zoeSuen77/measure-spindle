# measure-spindle

从一份 Imaris `.ims` 生成纺锤体测量 Excel、逐层复核页和 Fiji ROI。适用于一个主要 Actin 腔、TPX2 与 DNA 通道可辨的 Z-stack。每次处理一个文件、一个时间点，读取原分辨率有效区域。

**第一次运行得到待复核候选。** 分期、双极归属、重复编号和局部腔缘需要看图确认。只有状态为 `confirmed` 且对应指标为 `high` 或 `medium` 的值才进入可靠读数统计。

## 安装

推荐 64 位 Python 3.12。Windows PowerShell 在仓库根目录运行以下命令。路径含空格时请保留引号。

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest -v
```

macOS / Linux 可用 `python3.12 -m venv .venv` 创建环境，后续将 `.\.venv\Scripts\python.exe` 换成 `.venv/bin/python`。测试只使用合成图，不需要实验数据。

## 从一份 IMS 开始

将下方 `D:\data\sample.ims` 换成实际文件。每次选择新建或空白的输出目录，已有结果不会被覆盖。

```powershell
.\.venv\Scripts\python.exe measure.py "D:\data\sample.ims" --out "D:\results\sample_draft"
```

1. 默认 IMS 通道按 **0 起算**，TPX2 为 0、Actin 为 1、DNA 为 3，时间点为 0。请按实际染色核对，必要时追加 `--tpx2 0 --actin 1 --dna 3 --timepoint 0`。XY 为原图左上角起算的 0 基像素，Z 按 Fiji 从 1 起算。
2. 先看 `overview.png` 和 `spindles.csv`。自动编号带 `-A`，不要和以前的人工编号按序号合并。`use` 只表示通过配对筛查。`stage_hint` 只描述 DNA 信号。重点检查 `flags` 中的 `ambiguous_poles`、`end_on`、`weak_link` 和 `z_edge`。
3. 用浏览器打开输出目录下的 `review.html`，与 `frames` 保持在同一目录。左右键切换候选，上下键切换 Z。按 1、2 点两极，3、4 点两团 DNA 中心，5、6 点同层 Actin 短切线，7 改细胞中心。跨层时每个端点保留自己的 Z。需要换层重画切线时先清除整组。页面仅显示候选附近的裁片。
4. 核对主层、首末层、分期、来源、状态、三项可信度和备注。可疑的保持 `review`，排除的填 `excluded`，重复的选 `duplicate_of` 代表编号。后两类保留行并清空测量。端面或归属不清时清除不可靠的点。单独禁用某个角度可选 `unmeasurable`。
5. 点击 **下载 points_reviewed.csv**。修改只保存在当前页面，刷新或关闭前请下载。把文件路径代入下一条命令，重新计算并生成新的 Excel、核对图和 ROI。

```powershell
.\.venv\Scripts\python.exe measure.py "D:\data\sample.ims" --points "$HOME\Downloads\points_reviewed.csv" --out "D:\results\sample_final"
```

## 已有选点时选哪种输入

| 输入 | 参数 | 对结果的影响 |
|---|---|---|
| 细胞定位清单 | `--cells cells.csv` 或 `--cells cells.xlsx` | 必填 `cell_id,x_px,y_px,z_best`，可加 `z_first,z_last,status,duplicate_of`。定位点与候选对一对一匹配。保留全部编号和原定位，旧分期及测量不会沿用。排除和重复行不抢占配对。未认领的配对可在 `spindles.csv` 查找。 |
| 已选的 TPX2 极点 | `--poles picked.csv` | 每行一个极，列名 `x,y,z`，均为整数。仅使用这些极点重新检查连接、合并及配对。可以先编辑上次输出的 `poles.csv`，也可与 `--cells` 同用。 |
| 已完成配对的端点 | `--points reviewed.csv` 或 `--points reviewed.xlsx` | 直接按端点重算，跳过寻峰和配对。可用本程序导出的 CSV 或 Excel 的“测量明细”表。保留输入的人工判定，忽略旧的计算结果。 |

例如，按原细胞编号重新配对，或在已选的极点之间配对。

```powershell
.\.venv\Scripts\python.exe measure.py "D:\data\sample.ims" --cells "D:\data\cells.csv" --out "D:\results\matched"
.\.venv\Scripts\python.exe measure.py "D:\data\sample.ims" --poles "D:\data\picked.csv" --cells "D:\data\cells.csv" --out "D:\results\paired"
```

`--points` 使用上表中的四个定位字段，以及需要测量的完整点组。两极用 `pole1_x,pole1_y,pole1_z,pole2_x,pole2_y,pole2_z`，DNA 用 `dna1_x` 至 `dna2_z`，切线用 `tangent_x1,tangent_y1,tangent_x2,tangent_y2,tangent_z`。整组缺失可留空。`angle_source` 与 `radial_axis_source` 可分别指定 `TPX2`、`DNA`、`auto` 或 `unmeasurable`。自动选择在后期或末期且有两团 DNA 时优先使用 DNA，其他情况使用 TPX2。若改了分期或新增轴，请同时复核这两个来源字段。修改 Excel 的坐标后请再次用 `--points` 计算。

## 输出文件

| 文件 | 查看内容 |
|---|---|
| `measurements.xlsx` | “目视复核”按状态及分项可信度汇总，“测量明细”含 53 列及相对文件链接。主距离为标定后的 XY 投影，跨层不加入 Z 距离。主角度相对于局部切线，0° 沿壁，90° 垂直。缺切线时主角度留空。径向法仅供对照。 |
| `measurements.csv`、`run.json` | 同一组明细字段和本次运行的图像尺寸、标定、通道与参数。 |
| `review.html`、`frames/` | 离线逐层标注。可从重新计算的结果继续复核。 |
| `overview.png`、`panels/`、`rois/` | 总图、分层核对图及每行一个 ImageJ ROI ZIP。总图编号对应文件序号。用 Fiji 打开原分辨率 Hyperstack，再从 ROI Manager 打开 ZIP。 |
| `poles.csv`、`all_pairs.csv`、`spindles.csv` | 寻峰与配对模式的候选极、连接度、选中配对、质量提示和补充三维指标。`i,j` 对应 `pole_id`。`pole_dist_um` 是三维极距，`angle_3d_deg` 是相对局部切面的角度，`dist_to_wall_um` 是同层有符号距离估计。 |
| `pass1_candidates.csv`、`alternatives.csv` | 原窗口法的查漏清单和投影端点备选。查漏清单可用 `--cells` 再跑一遍，`cand` 可代替 `cell_id`。补选新细胞时也可在定位表另加一行。 |

## 调整与限制

- `--sample demo` 指定自动编号前缀。`--center X Y` 指定腔中心像素，自动模式也以此定位腔壁。重算模式只替换径向参考中心。`--radii 5 30` 指定找壁半径范围，单位 µm。多腔、腔外区域或 Actin 断裂处要逐一确认切线。
- `--c-min 0.15` 设置连接度下限。仅在核对 `all_pairs.csv` 和原片后调整。`--z-step 2.0` 可在确认真实层距后覆盖 Z 标定，单位 µm。IMS 单位缺失时按 µm 读取，请检查 `run.json`。Z 标定会影响配对及三维指标。
- `--no-editor` 跳过复核页和帧图。`--no-legacy` 跳过旧版窗口对照。内存需容纳三个完整的 float32 通道及中间数组。较大的图像请先检查可用内存。
- `python measure.py --help` 可查看全部参数。Excel、原片和核对图应保留在本地，公开分享代码前请检查待提交文件。
