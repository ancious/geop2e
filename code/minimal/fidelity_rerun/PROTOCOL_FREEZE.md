# R5-C 微尺度保真实验 · 协议冻结（2026-12-04，pilot）

目的：以全存档、可复现的新实验回答"解析残差在微尺度阈值下是否仍有效"（R5 审稿意见的根治路径）。
**不以复现旧图读数为目标，不调参凑曲线。** 结果如实进稿；若不支持主张，回退删除路线。

## 数据基底
- `deepGeoP2E/preprocessed/graphs/*.npz`（ABC 7,564 物体；Plane=0/Cylinder=1/Sphere=2；node_features 7 维 =
  plane[n(3),d,loc(3)] / cylinder[axis(3),loc(3),r] / sphere[loc(3),r,0,0,0]；support_points 每基元 64 个
  投影到解析面上的点，模型坐标系）。
- 物体选取（确定性）：按 id 排序取前 12 个满足 n_prims∈[8,40] 且全特征信息矩阵满秩（位姿六自由度可观测）；
  每物体归一化：中心化 + 除以包围盒对角线（float64）。
- 扫描源（本 pilot 无噪声）：全部 support points（M×64），解析法向（平面 n；圆柱径向；球径向）。

## 信息不对称（与论文 §4.1 一致）
- GeoP2E：只拿基元方程（features）+ 扰动后的扫描点与法向。
- ICP 基线：目标是**独立重采样**的密集点云（每基元 `generate_points(400)`，物体级种子），与扫描源不同批——
  点对点/点对面 ICP 因此带真实的对应离散限制，与论文基准同构。

## 扰动（预固定档位，非微扰起点——微尺度量是输出阈值）
rot ∈ {0.1°, 0.5°, 2.0°} × trans ∈ {0.1%, 0.5%, 2.0%} diag（同档配对）；随机轴/方向，
种子 = 1234 + stable_hash(object, level, rep)；rep=5 → 每物体 15 trial-key，12 物体共 180 key。
零迭代检查：记录初始误差并断言无一低于 1e-3°（防"起点即达标"）。

## 方法（全部同一初始 = 恒等变换；source = 扰动后的扫描点）
1. GeoP2E `register`：init_radius=2%diag, anneal=0.92, max_iter=80, k_huber=0.5, angle=30°, 解析雅可比, 全特征。
2. ICP point-to-point：threshold=2%diag, max_iter=100, tol=1e-10。
3. ICP point-to-plane：同上 + 解析目标法向。

## 判据与子集
- 成功：final RRE < 1.0° 且 RTE < 1% diag（与基准一致口径）。
- **共同成功子集**（作者设计）：三方法都成功的 trial-key 才进入精度比较——把"精度"从"成功率"剥离，公平对比。
- RRE 用 rotvec 稳定公式（float64；不用 arccos(trace)）；RTE 以 %diag 报告。

## 产物
- per-trial JSONL（物体/档位/rep/方法/初始与最终误差/迭代/耗时）+ 汇总 JSON + ECDF 数组；
- 若结果自洽：两面板 ECDF 图（旋转 1e-6..1e-2° 对数轴；平移 %diag）+ 中位数标注；
- 代码、种子、本协议、全部记录入公开仓（reproducibility）。

## 预注册判读
- 主张成立的形态：共同成功子集上 GeoP2E 的微尺度 ECDF 不劣于两种 ICP（中位数与 1e-4° 处占比）。
- 不成立（差异不显著或 ICP 更优）：如实报告，回退路线 A（删除），不换口径不调参。
