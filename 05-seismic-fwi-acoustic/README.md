# 05 全波形反演波场推进声学空间算子并行算法

- **编号与用例标识** 05，对应 HX-GN-05
- **负责人** 李炳豫
- **来源软件及版本** SPECFEM3D 4.1.1

## 核心模块说明

- **波场推进调度** `iterate_time()` 在时间步内调度主波场和重构正演波场的声学算子，阶段接口分别调用正向和反向调度例程。
- **声学力计算** `compute_forces_acoustic()` 提取声学势场，在 GLL 点进行三向求导、几何变换和材料加权，将弱形式积分结果累加到本地节点。
- **吸收边界** Stacey 例程计算边界吸收贡献。启用 CPML 时，相关例程更新记忆变量并计算声学加速度贡献。
- **MPI 组装与波场更新** 先计算外部谱元并发起非阻塞标量通信，再计算内部谱元，随后接收并累加共享节点贡献。调用例程使用对角逆质量得到加速度并校正速度，Newmark 预测步骤更新势场和一阶时间导数。

## 文件清单（保留 SPECFEM3D 原目录中的相对路径）

共 9 个 Fortran 文件，8,918 行。按源码物理行统计，包含空行和注释。

| 路径 | 行数 | 作用 |
| --- | ---: | --- |
| `src/specfem3D/iterate_time.F90` | 833 | 组织时间步，调用主波场和重构正演波场的声学算子。 |
| `src/specfem3D/acoustic_wavefield_api_mod.F90` | 32 | 提供主波场与重构波场的声学推进阶段入口。 |
| `src/specfem3D/compute_forces_acoustic_calling_routine.f90` | 1,159 | 按外部和内部谱元调度声学力、边界及 MPI 组装，并执行逆质量和速度校正。 |
| `src/specfem3D/compute_forces_acoustic.F90` | 2,673 | 实现谱元声学力计算、小型张量乘法、节点累加及 CPML 路径调用。 |
| `src/specfem3D/compute_stacey_acoustic.f90` | 632 | 计算声学 Stacey 吸收边界贡献，提供重构波场的边界恢复路径。 |
| `src/specfem3D/pml_compute_memory_variables.f90` | 1,565 | 提供声学 CPML 方向导数记忆变量更新及通量变换。 |
| `src/specfem3D/pml_compute_accel_contribution.f90` | 698 | 提供声学 CPML 势场记忆变量更新和附加加速度计算。 |
| `src/shared/assemble_MPI_scalar.f90` | 462 | 实现共享节点标量贡献的非阻塞收发与累加。 |
| `src/specfem3D/update_displacement_scheme.f90` | 864 | 包含声学势场、势场一阶时间导数及 CPML 相关势场的 Newmark 预测更新。 |

上述文件逐字节取自项目所用的 SPECFEM3D 4.1.1 源码树。阶段入口模块属于项目的 FWI 接入代码。核心例程文件与 r6 交付包记录的参考来源源码一致。独立构建所需依赖、调用示例及 V6 回放测试数据见 [封装包 Release](https://github.com/wjzhang-hpc/multidomain-core-algorithms/releases/tag/05-v2026.12)。

## 第三方许可

- **SPECFEM3D 4.1.1** 使用 GNU General Public License 第 3 版。许可证原文见 [LICENSE-SPECFEM3D](LICENSE-SPECFEM3D)。
