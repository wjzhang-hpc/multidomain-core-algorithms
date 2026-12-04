# 04 面向地震波正演模拟的谱元并行算法

- **编号与用例标识**：04，对应 HX-GN-04
- **负责人**：楚广帅
- **来源软件及版本**：SPECFEM3D 4.1.1

## 核心模块说明

- **核心力计算**：`compute_forces_viscoelastic()` 计算位移梯度、应力及谱元体积受力。启用黏弹性衰减时，记忆变量参与应力计算并随调用更新。
- **Stacey 吸收边界**：在人工截断边界上计算吸收边界力，减弱出射波的非物理反射。
- **MPI 通信与组装**：先计算外部谱元并发起非阻塞通信，再计算内部谱元。通信完成后，累加相邻分区共享节点的受力贡献。
- **全局场更新**：通过对角逆质量将组装后的节点受力转换为加速度，再执行 Newmark 速度校正。上述计算由 `compute_forces_viscoelastic_calling()` 组织。

## 文件清单（保留 SPECFEM3D 原目录中的相对路径）

共 5 个 Fortran 文件，6,344 行。按随包源码的物理行统计，包含空行和注释。

| 路径 | 行数 | 作用 |
|---|---:|---|
| `src/specfem3D/compute_forces_viscoelastic_calling_routine.F90` | 979 | 调度弹性与黏弹性核心计算、边界处理、MPI 组装及全局场更新 |
| `src/specfem3D/compute_forces_viscoelastic.F90` | 2,657 | 计算位移梯度、应力及谱元体积受力，包含小型稠密矩阵乘法与梯度坐标转换 |
| `src/specfem3D/compute_stacey_viscoelastic.F90` | 804 | 计算 Stacey 吸收边界对节点的受力贡献 |
| `src/specfem3D/assemble_MPI_vector.f90` | 1,040 | 实现接口节点受力的非阻塞收发与组装 |
| `src/specfem3D/update_displacement_scheme.f90` | 864 | 包含 Newmark 波场更新例程，其中 `update_veloc_elastic()` 完成弹性速度校正 |

以上文件取自 04 封装包随附源码。调度文件包含封装库的 MPI 通信域适配，使用封装库内部通信器查询进程编号。其余四个文件逐字节取自项目所用的 SPECFEM3D 4.1.1 源码。完整构建依赖、调用示例及测试数据见 [04 封装包 Release](https://github.com/wjzhang-hpc/multidomain-core-algorithms/releases/tag/04-v2026.12)。

## 第三方许可

- **SPECFEM3D 4.1.1**：GNU General Public License v3，许可证原文来自原软件根目录的 `LICENSE`，见 [LICENSE-SPECFEM3D](LICENSE-SPECFEM3D)。
