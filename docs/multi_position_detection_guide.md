# 多位置雷达目标检测技术文档

面向实测数据的实现指南

## 1. 问题定义

**输入**：N 个雷达位置的 2D 距离-方位图（每个位置独立成像）

**输出**：目标数量 M 和每个目标的 (x, y) 坐标

**核心挑战**：当两个目标在同一距离但方位间隔小于雷达波束宽度时，单张图无法分辨。本方法利用多位置观测信息实现超分辨。

## 2. 信号模型

### 2.1 雷达与目标几何

```
        y (downrange)
        ^
        |
        |   T1 (x1, R)    T2 (x2, R)
        |      \            /
        |       \          /
        |        \        /
  ------+---------+------+---> x (cross-range)
        |    P1   P2  P3    (radar positions)
```

- 雷达在位置 P_i = (p_i, 0)，沿 x 轴等间距排列
- 目标 T_j = (x_j, y_j)，RCS 为 σ_j
- 雷达观测方向：沿 +y 轴（boresight）

### 2.2 单位置成像

每个雷达位置独立执行：

```
回波 → 距离压缩(FFT) → 方位波束形成(DFFT/Capon/MUSIC) → 2D 图像
```

方位向分辨率（Rayleigh 限）：

```
θ_res ≈ 0.886 × λ / D
```

其中 λ 为波长，D 为虚拟阵列孔径。

### 2.3 关键观察

**从不同位置看，同一目标对的角度差是变化的**：

```
位置 P_i 看 T1 的角度: θ_1(p_i) = arctan((x1 - p_i) / R)
位置 P_i 看 T2 的角度: θ_2(p_i) = arctan((x2 - p_i) / R)
角度差: Δθ(p_i) = θ_2(p_i) - θ_1(p_i)
```

当 x1 ≠ x2 时，Δθ 随 p_i 变化。这种变化编码了目标位置信息，是超分辨的基础。

## 3. 检测方法

### 3.1 方法一：峰值检测 + 跨图聚类

**适用场景**：目标间隔大于波束宽度，或 SNR 较高

**流程**：

```
对每张图:
  1. 归一化到相对 dB
  2. 检测超过阈值的局部最大值（8 邻域比较）
  3. 峰值坐标转换: (range_bin, az_bin) → (x, y) 全局坐标

汇总所有图的检测:
  4. 距离阈值聚类（贪心算法）
  5. 每个聚类 = 一个目标
```

**坐标转换公式**：

```
x_global = radar_x + range_m × sin(az_rad)
y_global = range_m × cos(az_rad)
```

**聚类算法**：

```python
for each candidate (cx, cy):
    find nearest cluster center
    if distance < threshold:
        add to cluster (weighted average)
    else:
        create new cluster

cluster center = weighted_mean(x, y)  # weight = 10^(power_dB/10)
```

**参数**：

| 参数 | 默认值 | 说明 |
|------|--------|------|
| threshold_db | -10 | 检测阈值（相对峰值 dB） |
| min_spacing | 3 bins | 同一目标的最小峰间距 |
| cluster_dist | 0.5 m | 聚类距离阈值 |

**优点**：实现简单，计算快，可检测任意距离的目标

**缺点**：无法分辨间隔小于波束宽度的目标

**调用方式**：

```python
from target_detector import detect_targets
result = detect_targets(pos_dir='results/per_position',
                        threshold_db=-10.0,
                        cluster_dist=0.5)
```

### 3.2 方法二：模型选择（BIC 超分辨）

**适用场景**：目标间隔小于波束宽度，需要超分辨

**核心思想**：对给定距离单元，从所有位置提取方位谱，比较"1 个目标"和"2 个目标"模型的拟合度，用 BIC 选择最佳模型。

**流程**：

```
对指定距离 R:
  1. 从每张图提取 R 处的方位谱（一维切片）
  2. 转换为线性功率

模型拟合:
  3. 假设 1 个目标: 网格搜索最优 x1
     - 对每个 x1 候选值:
       - 计算每个位置的预测方位谱: PSF(θ = arctan((x1-p_i)/R))
       - 与观测方位谱比较，计算残差
     - 选择残差最小的 x1

  4. 假设 2 个目标: 网格搜索最优 (x1, x2)
     - 对每个 (x1, x2) 候选:
       - 预测 = PSF(θ1) + PSF(θ2)
       - 计算残差
     - 选择残差最小的 (x1, x2)

模型选择:
  5. 计算 BIC = N × log(RSS/N) + k × log(N)
     - N = 数据点数
     - RSS = 残差平方和
     - k = 参数数（1 目标 k=1, 2 目标 k=2）
  6. 选择 BIC 最小的模型
```

**BIC 原理**：

BIC 在拟合优度和模型复杂度之间权衡。当 2 目标模型的 BIC 比 1 目标模型低超过 10 时，可以强烈支持 2 目标假设。

**预测方位谱的计算**：

对于目标在 (x, R)、雷达在 p_i 的情况：

```python
true_az = arctan2(x - p_i, R)  # 真实方位角

# 阵列方向图（PSF）
a_true = exp(-j × 2π × d × sin(true_az) / λ)  # 导向矢量
A = exp(-j × 2π × d × sin(az_axis) / λ)        # 字典矩阵
PSF = |a_true^H × A|^2                           # 方向图
```

**参数**：

| 参数 | 默认值 | 说明 |
|------|--------|------|
| target_range | 3.0 m | 待检测的距离单元 |
| max_targets | 2 | 最大目标数 |
| x_search_step | 0.05 m | 网格搜索步长 |

**优点**：可以分辨间隔远小于波束宽度的目标

**缺点**：
- 需要预先知道目标的大致距离
- 每个距离单元需要单独分析
- 网格搜索计算量随目标数指数增长

**调用方式**：

```python
from target_detector import model_selection_detect
result = model_selection_detect(pos_dir='results/per_position',
                                target_range=3.0,
                                max_targets=2,
                                x_search_step=0.05)
```

## 4. 完整使用流程

### 4.1 数据准备

将每个位置的成像结果保存为 .npz 文件：

```python
np.savez_compressed('pos_XX.npz',
                    image=image_db,        # 2D 图 (n_range, n_az), dB
                    range_axis=range_axis,  # 距离轴 (n_range,), 米
                    az_axis=az_axis,        # 方位轴 (n_az,), 度
                    position=radar_x)       # 雷达 x 坐标, 米
```

### 4.2 运行检测

```bash
# 方法一：峰值检测（适合间隔大的目标）
python run_detection.py --method peak --threshold -10 --cluster-dist 0.5

# 方法二：模型选择（适合间隔小的目标）
python run_detection.py --method model --target-range 3.0 --max-targets 2
```

### 4.3 结果解读

输出格式：

```
Detected N targets:
Target  1: x=+0.00 m, y=3.00 m  (detections: 10/10)
Target  2: x=+0.60 m, y=3.00 m  (detections: 10/10)

Ground truth: M targets
  T1: x=+0.000 m, y=3.000 m
  T2: x=+0.500 m, y=3.000 m

Position error: max=0.100 m, mean=0.050 m
```

## 5. 实测数据适配指南

### 5.1 数据格式转换

实测数据需要转换为以下格式：

```python
# 从实测数据加载
# 假设已有 range-azimuth image (2D numpy array)
# 和对应的 range_axis, az_axis

import numpy as np

# 确保 image 是 dB 单位
# 如果是线性功率: image_db = 10 * np.log10(image_linear + 1e-20)
# 如果是电压: image_db = 20 * np.log10(abs(image_voltage) + 1e-20)

np.savez_compressed('pos_00.npz',
                    image=image_db,
                    range_axis=range_axis,
                    az_axis=az_axis,
                    position=radar_x_position)
```

### 5.2 参数调优

**峰值检测参数**：

- `threshold_db`：降低（如 -15）可检测更多弱目标，但虚警增加
- `cluster_dist`：增大可合并更多检测，但可能合并不同目标

**模型选择参数**：

- `target_range`：需要知道目标的大致距离（可从距离剖面峰值估计）
- `x_search_step`：减小可提高精度，但计算量增大
- `max_targets`：根据先验知识设定

### 5.3 性能预期

| 场景 | 峰值检测 | 模型选择 |
|------|---------|---------|
| 目标间隔 > 波束宽度 | ✅ 可靠检测 | ✅ 可靠检测 |
| 目标间隔 ≈ 波束宽度 | ❌ 无法分辨 | ✅ 可能分辨 |
| 目标间隔 < 波束宽度 | ❌ 无法分辨 | ⚠️ 取决于 SNR 和位置数 |
| 未知距离的目标 | ✅ 可检测 | ❌ 需要指定距离 |
| 多个距离单元的目标 | ✅ 一次性检测 | ❌ 需逐距离分析 |

### 5.4 局限性

1. **模型选择法需要已知目标距离**：如果目标距离未知，需要先用峰值检测法找到大致距离，再用模型选择法做精细分辨
2. **网格搜索精度有限**：x_search_step=0.05m 时，位置精度约 0.05-0.1m。减小步长可提高精度但增加计算量
3. **计算量**：模型选择法的网格搜索复杂度为 O(N_x^M × N_pos × N_az)，其中 N_x 为搜索点数，M 为目标数，N_pos 为位置数，N_az 为方位 bins 数
4. **只支持 1 或 2 个目标**：当前实现最多分析 2 个目标。扩展到更多目标需要更高效的搜索算法（如 EM、MCMC）

### 5.5 扩展方向

1. **多距离单元扫描**：对每个距离单元运行模型选择，实现全图超分辨检测
2. **更高效的搜索**：用梯度下降或 EM 算法替代网格搜索
3. **目标数自动确定**：扩展到 3+ 目标，用 BIC 自动选择最佳目标数
4. **与 CFAR 结合**：先用 CFAR 做粗检测，再用模型选择做精细分辨

## 6. 代码结构

```
target_detector.py
├── detect_peaks_in_image()    # 单图峰值检测
├── cluster_candidates()       # 跨图聚类
├── detect_targets()           # 方法一入口
├── _beam_response()           # 方向图计算
├── _fit_n_targets()           # N 目标模型拟合
└── model_selection_detect()   # 方法二入口

run_detection.py
├── print_results()            # 结果打印
├── plot_results()             # 可视化
└── main                       # CLI 入口
```

## 7. 依赖

- Python 3.10+
- NumPy
- Matplotlib（可视化）

无额外依赖，可直接移植到实测环境。
