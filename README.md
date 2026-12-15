# 风力机气动外形优化（Betz / Glauert / Wilson 三种方法对比）

基于动量—叶素理论（BEM）完成小型三叶片风力机的叶片气动外形设计，对比贝茨法、Glauert 优化法与 Wilson 优化法在弦长、扭角分布上的差异，并将几何回代叶素动量程序核算功率系数，验证三种方法的一致性。

## 设计条件

| 参数 | 取值 |
|---|---|
| 额定电功率 | 6.03 kW |
| 设计风速 | 7 m/s |
| 风轮转速 | 72 r/min |
| 设计功率系数目标 | 0.43 |
| 机械 / 发电机效率 | 0.92 / 0.95 |
| 叶片数 | 3 |
| 翼型 | S825（取升阻比最大处 5° 为设计攻角） |

由功率平衡得：风轮半径 **R = 4.93 m**，设计叶尖速比 **λ = 5.31**。

## 主要结果

| 方法 | 弦长 @ r/R=0.20 (m) | 扭角 @ r/R=0.20 (°) | 回代核算 Cp |
|---|---|---|---|
| Betz | 1.277 | 27.1 | 0.426 |
| Glauert | 0.780 | 23.5 | 0.432 |
| Wilson | 0.780 | 23.5 | 0.437 |

三种方法扭角分布基本一致，差异集中在弦长：贝茨法忽略翼型阻力与旋转诱导，平均实度 0.148，比 Glauert 法（0.115）高约 29%；Wilson 法计入 Prandtl 叶尖损失后，弦长在 r/R > 0.8 迅速收窄。三种方案回代核算的 Cp 均达到 0.43 设计目标、偏差在 2% 以内。

![弦长与扭角展向分布](chord_twist_distribution.png)

## 文件说明

| 文件 | 说明 |
|---|---|
| `blade_design.py` | 主程序：三种方法的逐截面设计 + 几何回代求 Cp |
| `plot_distribution.py` | 绘制弦长与扭角的展向分布图 |
| `chord_twist_distribution.png` | 分布图输出 |
| `风力机气动外形优化_计算报告.pdf` | 完整计算报告（理论推导、结果分析、灵敏度讨论） |

## 运行

```bash
pip install numpy matplotlib
python blade_design.py          # 输出展向分布表与三种方法的 Cp
python plot_distribution.py     # 生成分布图
```

## 方法要点

- **Betz 法**：取轴向诱导因子 a = 1/3、切向 a′ = 0，忽略翼型阻力，给出理论最优弦长。
- **Glauert 优化法**：在入流角的可行区间内扫描，逐截面最大化局部功率系数，计入翼型阻力。
- **Wilson 优化法**：在 Glauert 的相容方程中引入 Prandtl 叶尖损失因子 F。
- **几何回代**：给定弦长与扭角，对每个截面迭代求解 a、a′（欠松弛系数 0.25，抑制高诱导区振荡）；沿 r/R = 0.20–1.00 共 17 个截面给出弦长与扭角，其中 r/R = 1.00 的叶尖截面 F 趋于零、叶素理论失效，不参与积分，实际数值积分取内段 16 个截面得到 Cp。

## 已知局限

- 采用二维叶素理论，未考虑三维旋转效应、失速延迟与叶尖涡的真实结构。
- 翼型升阻曲线为单一雷诺数下的插值表，未做 Re 修正。
- 理论最优外形在根部给出过大的弦长，工程上需按圆柱过渡段截断并作结构与制造修正。
- 未做气动载荷、结构强度与噪声的耦合校核。

## 参考

Burton T, et al. *Wind Energy Handbook*; Hansen M O L. *Aerodynamics of Wind Turbines*; Glauert H. *Airplane Propellers* (1935); Wilson R E, Lissaman P B S. *Applied Aerodynamics of Wind Power Machines* (1974); Shen W Z, et al. *Wind Energy*, 2005.
