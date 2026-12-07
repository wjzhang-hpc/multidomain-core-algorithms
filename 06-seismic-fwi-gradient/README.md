# 06 全波形反演模型梯度构建并行算法

- **编号与用例标识** 06，对应 HX-GN-06
- **负责人** 待填写
- **来源软件及版本** SPECFEM3D 4.1.1

## 核心模块说明

- **单事件反演调度** `ComputeGradientPerEvent()` 组织单事件正演、残差与伴随源构造、伴随传播和正演波场重构。进入梯度阶段后，`acoustic_gradient_stage()` 调用灵敏度核计算。
- **谱元空间梯度** `compute_gradient_in_acoustic()` 根据求导矩阵、几何映射与密度，在指定谱元各 GLL 点计算标量势场的三分量物理梯度。
- **灵敏度核累积** `compute_kernels_ac()` 使用对应时刻的重构正演波场和伴随波场累积声学灵敏度核。启用近似 Hessian 时，`compute_kernels_Hessian()` 计算相应项。
- **事件汇总与梯度转换** 反演迭代例程组织多事件计算，并按配置汇总多个运行组的核贡献。`StoreGradientInfamilyParam()` 将结果转换为选定反演参数族下的模型梯度。

## 文件清单（保留 SPECFEM3D 原目录中的相对路径）

共 7 个 Fortran 文件，6,889 行。按源码物理行统计，包含空行和注释。

| 路径 | 行数 | 作用 |
| --- | ---: | --- |
| `src/inverse_problem_for_model/inversion_scheme/fwi_iteration_mod.f90` | 1,169 | 在初始和后续反演迭代中调度事件计算、核贡献汇总和梯度转换。 |
| `src/inverse_problem_for_model/specfem_interface/specfem_interface_mod.F90` | 1,917 | 实现单事件梯度流程，组织波场计算、残差与伴随源构造。 |
| `src/specfem3D/iterate_time.F90` | 833 | 在伴随与重构的时间推进中调度梯度阶段。 |
| `src/specfem3D/acoustic_gradient_api_mod.F90` | 20 | 提供声学梯度阶段入口，将时间推进与灵敏度核计算衔接。 |
| `src/specfem3D/compute_kernels.f90` | 1,475 | 调用空间梯度例程，累积声学灵敏度核及可选的近似 Hessian。 |
| `src/specfem3D/compute_gradient_in_acoustic.f90` | 837 | 计算指定谱元各 GLL 点的三分量密度倒数加权空间梯度。 |
| `src/inverse_problem_for_model/inversion_scheme/family_parameter_mod.f90` | 638 | 提供多运行组的核贡献汇总，并将灵敏度核转换为所选反演参数族的梯度。 |

上述文件逐字节取自项目所用的 SPECFEM3D 4.1.1 源码树。阶段入口模块属于项目的 FWI 接入代码。核心例程文件与 r6 交付包记录的参考来源源码一致。独立构建所需依赖、调用示例及 V6 回放测试数据见 [封装包 Release](https://github.com/wjzhang-hpc/multidomain-core-algorithms/releases/tag/06-v2026.12)。

## 第三方许可

- **SPECFEM3D 4.1.1** 使用 GNU General Public License 第 3 版。许可证原文见 [LICENSE-SPECFEM3D](LICENSE-SPECFEM3D)。
