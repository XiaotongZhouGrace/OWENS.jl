# SNL34m 运行结果与问题记录

本轮运行了 6 个算例，5 个完成。H 型风机完成了时域求解和基本绘图，但疲劳后处理报错。本轮最初用副本试跑。兼容性修复随后合回了 [SNL34m 原算例](../examples/SNL34m)，两份转换过的 [H 型诊断翼型](Example34mHVAWTConfiguration/diagnostic-airfoils) 单独保存在运行结果目录。

| 算例 | 报错或限制 | 本轮结果 |
| --- | --- | --- |
| 紧急停机 | 一段未使用的扭矩插值把相对时间传给了绝对时间轴，触发 `OverflowError`。副本移除了这一行，实验扭矩仍从原始 CSV 读取。 | 完成，生成叶片应力和扭矩对照图。[日志](Fig5_11_EmergStop_torque_flatwise/Earlier%20Run/Run%20Log.txt) |
| 2way 双向耦合 | 网格初始化时报 `BoundsError`。副本显式传入与叶片形状采样点等长的零偏移数组 `shapeY`。 | 完成 99 个时间步。计算段约 5 秒，短于图上的实验时间范围。[日志](TSR_CP_2way_Aerostructural/Earlier%20Run/Run%20Log.txt) |
| 重力与离心载荷 | 同样修正了 `shapeY`。`deformTurb` 还因旧回调签名报 `MethodError`，副本让这个空回调接受求解器传入的额外关键字。TNB 旋转工况耗时较长，分开执行。 | TNB 和 GXBeam 的 0、28、40 rpm 都完成。TNB 各工况返回 0–17.94 秒。28 rpm 另有 11 帧 [ParaView 预览](Fig4.1Gravity_Fig4.4_Steady40RPMCentrifugalGX/Earlier%20Run/Gravity%2028%20rpm%20-%20VTK%20Preview/28%20rpm%20Preview.pvd)。 |
| YAML 正常运行 | 本地缺少 [3.6.csv](../examples/SNL34m/SNL34mVAWTNormalOperation.jl#L220)、[3.7.csv](../examples/SNL34m/SNL34mVAWTNormalOperation.jl#L240)、[3.8.csv](../examples/SNL34m/SNL34mVAWTNormalOperation.jl#L260)，读取时中断。副本跳过了对应的实验点。脚本打印了 VTK 导出提示，但实际写文件的调用是注释。 | 20 个稳态风速点和后续时域仿真均完成。相应稳态图仅含模拟曲线。[日志](SNL34mVAWTNormalOperation/Earlier%20Run/Run%20Log.txt) |
| `34mSetup` | 材料文件提示缺少 S–N 曲线数据，但建模流程继续执行。 | 完成并生成 [结构网格](34m%20Setup/SNL34m.vtu)，脚本报告总质量约 18,847 kg。 |
| H 型风机 | 先出现同样的网格长度错误，随后 AeroDyn 无法解析原翼型表。副本修正数组、转换翼型表、创建 `vtk-ADI`，并从网格读取塔顶节点。时域计算警告有涡点落到地面以下，疲劳后处理的应力输入仍超出插值范围。 | 时域求解和基本绘图完成。疲劳计算未通过，图只用于诊断。[日志](Example34mHVAWTConfiguration/Earlier%20Run/Run%20Log.txt) |

绘图环境也出现过兼容问题。Julia 的 PyCall 所用 Conda Python 在导入 Matplotlib 时遇到 NumPy 动态库符号缺失。本轮用临时 Julia 环境连接本机 Python 3.13，再用 `Agg` 输出图像。紧急停机和重力示例里未被实际绘图调用使用的 `RollingFunctions` 导入也从副本移除了。


从运行结果看，弯叶片 SNL34m 的给定转速、正常运行和载荷对比流程都能生成结果。可以用 **2way** 作为给定转速的基准，用 **重力与离心载荷**核对重力扣除与跨距应力分布。本轮也多处出现材料文件缺少 **S–N 曲线**的警告。

## Figure comparison

- **Normal operation.** The simulated power peaks at roughly 450 kW around 16–17 m/s, and the power coefficient peaks near 0.36 at a tip-speed ratio of 6–7. These are model estimates from the 34 rpm sweep; the experimental power and power-coefficient files were unavailable. In the transient plots, the logged mean flapwise stress is −49.4 MPa versus −47.1 MPa in the experiment, and its standard deviation is 4.9 MPa versus 3.2 MPa. Those statistics describe each available record, which covers a different duration.

  <p><img src="SNL34mVAWTNormalOperation/Earlier%20Run/figs/figure-3.png" alt="Power curve" title="Power curve" width="46%"> &nbsp; <img src="SNL34mVAWTNormalOperation/Earlier%20Run/figs/figure-6.png" alt="Flapwise stress" title="Flapwise stress" width="46%"></p>

- **Emergency stop.** Simulated and measured flapwise stress both drop around 50 s, but the simulation predicts lower stress before the stop. The simulated support reaction moment spikes to about 500 kN·m near shutdown, with no comparable spike in the measured torque trace. The torque measurement and reaction moment should be checked for equivalence before attributing the gap to the model.

  <p><img src="Fig5_11_EmergStop_torque_flatwise/Verification%20Run/figs/figure-5.png" alt="Flapwise stress" title="Flapwise stress" width="46%"> &nbsp; <img src="Fig5_11_EmergStop_torque_flatwise/Verification%20Run/figs/figure-7.png" alt="Moment and torque" title="Moment and torque" width="46%"></p>

- **Gravity and centrifugal loading.** After subtracting the 0 rpm gravity baseline, both beam models show a larger flapwise stress range at 40 rpm than at 28 rpm. The broad spanwise trend is similar, with local differences between TNB, GXBeam, and the measured points.

  <p><img src="Fig4.1Gravity_Fig4.4_Steady40RPMCentrifugalGX/Earlier%20Run/Gravity%20and%20Centrifugal%20-%20TNB/28%20rpm%20Flapwise%20Stress.png" alt="TNB at 28 rpm" title="TNB at 28 rpm" width="46%"> &nbsp; <img src="Fig4.1Gravity_Fig4.4_Steady40RPMCentrifugalGX/Earlier%20Run/Gravity%20and%20Centrifugal%20-%20TNB/40%20rpm%20Flapwise%20Stress.png" alt="TNB at 40 rpm" title="TNB at 40 rpm" width="46%"></p>

  <p><img src="Fig4.1Gravity_Fig4.4_Steady40RPMCentrifugalGX/Earlier%20Run/Gravity%20and%20Centrifugal%20-%20GX/figs/figure-5.png" alt="GXBeam at 40 rpm" title="GXBeam at 40 rpm" width="46%"></p>

- **Two-way coupling.** The simulated moment histories oscillate markedly in the first five seconds. The experimental curve extends to 20 s in the figure, so only the first five seconds overlap. The plotted moment histories come from different calculation outputs, which limits a direct comparison.

  <p><img src="TSR_CP_2way_Aerostructural/Verification%20Run/figs/figure-1.png" alt="Moment comparison" title="Moment comparison" width="46%"></p>

- **H-VAWT.** The approximately five-second simulated traces fall to the left of the displayed axis after the script subtracts a 20-second offset. This explains why the figure shows an OWENS label but only the experimental curve is visible. The plots remain diagnostic because fatigue post-processing failed.

  <p><img src="Example34mHVAWTConfiguration/Verification%20Run/figs/figure-1.png" alt="Flapwise stress" title="Flapwise stress" width="46%"></p>
