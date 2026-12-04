# 03 面向材料电子结构计算的平面波共轭梯度并行求解算法

- **编号与用例标识**：03，对应 HX-GN-03
- **负责人**：程升瑶
- **来源软件及版本**：ABACUS v3.9.0.23（上游 commit 未知）

## 核心模块说明

- **自洽场（SCF）主流程**：由平面波 KSDFT 求解器 `esolver_ks_pw` 调度。每一步依次完成以下操作：
  - 组装哈密顿量；
  - 对每个 k 点求解本征问题；
  - 由波函数计算电荷密度；
  - 混合电荷密度并判断是否收敛。
- **本征求解**：`hsolver_pw` 按 k 点调度，CG 求解器 `diago_cg` 逐条带做预条件共轭梯度迭代；`diago_iter_assist` 负责子空间对角化（Rayleigh–Ritz）。
- **哈密顿量作用（hPsi）**：由算子链（`operator`、`hamilt_pw`）依次叠加以下各项：
  - 动能项（`ekinetic_pw`）；
  - 局域有效势项（`veff_pw`，经 FFT 在实空间作用）；
  - 非局域赝势项（`nonlocal_pw`）；
  - meta-GGA 项（`meta_pw`）。
- **电荷与占据**：`elecstate_pw`、`elecstate_tools`、`occupy` 负责由波函数求电荷密度，以及占据数、费米能、能带能的计算；`charge_mixing_*` 负责电荷混合（Broyden）与残差计算；`symmetry_rho` 负责电荷密度对称化。

## 文件清单（`src/` 下保持原软件中相对 `source/` 的路径）

共 31 个文件，7,929 行（物理行）。

| 路径 | 行数 | 作用 |
|---|---:|---|
| `source_esolver/esolver_ks_pw.cpp` | 443 | 平面波 KSDFT 求解器：SCF 各阶段的调度 |
| `source_esolver/esolver_ks_pw.h` | 69 | 求解器类声明 |
| `source_hsolver/hsolver_pw.cpp` | 639 | 平面波本征求解调度：按 k 点求解、对角化阈值 |
| `source_hsolver/hsolver_pw.h` | 123 | 同上，声明 |
| `source_hsolver/diago_cg.cpp` | 662 | 共轭梯度（CG）本征求解器 |
| `source_hsolver/diago_cg.h` | 140 | CG 求解器声明 |
| `source_hsolver/diago_iter_assist.cpp` | 671 | 迭代辅助：子空间对角化（`diag_subspace`/`diag_hegvd`） |
| `source_hsolver/diago_iter_assist.h` | 175 | 同上，声明 |
| `source_hamilt/operator.cpp` | 225 | 哈密顿算子链基类（`hPsi`） |
| `source_hamilt/operator.h` | 130 | 算子基类声明 |
| `source_pw/module_pwdft/hamilt_pw.cpp` | 413 | 平面波哈密顿量：组装算子链 |
| `source_pw/module_pwdft/hamilt_pw.h` | 71 | 同上，声明 |
| `source_pw/module_pwdft/operator_pw/ekinetic_pw.cpp` | 91 | 动能算子 |
| `source_pw/module_pwdft/operator_pw/ekinetic_pw.h` | 73 | 动能算子声明 |
| `source_pw/module_pwdft/operator_pw/veff_pw.cpp` | 163 | 局域有效势算子（FFT 往返） |
| `source_pw/module_pwdft/operator_pw/veff_pw.h` | 80 | 局域有效势算子声明 |
| `source_pw/module_pwdft/operator_pw/nonlocal_pw.cpp` | 329 | 非局域赝势算子 |
| `source_pw/module_pwdft/operator_pw/nonlocal_pw.h` | 106 | 非局域赝势算子声明 |
| `source_pw/module_pwdft/operator_pw/meta_pw.cpp` | 116 | meta-GGA 算子 |
| `source_pw/module_pwdft/operator_pw/meta_pw.h` | 91 | meta-GGA 算子声明 |
| `source_estate/elecstate_pw.cpp` | 563 | 由波函数计算电荷密度（`psiToRho`） |
| `source_estate/elecstate_pw.h` | 106 | 同上，声明 |
| `source_estate/elecstate_tools.cpp` | 182 | 占据权重与能带能计算 |
| `source_estate/elecstate_tools.h` | 26 | 同上，声明 |
| `source_estate/occupy.cpp` | 615 | 展宽占据数与费米能（`efermig`、`wgauss`） |
| `source_estate/occupy.h` | 117 | 同上，声明 |
| `source_estate/module_charge/charge_mixing_rho.cpp` | 613 | 电荷密度混合（`mix_rho`） |
| `source_estate/module_charge/charge_mixing_residual.cpp` | 480 | 混合残差与收敛判据（`get_drho`） |
| `source_estate/module_charge/charge_mixing.h` | 213 | 声明 `Charge_Mixing`，供上面两个 `charge_mixing_*.cpp` 使用（原软件中这两个文件没有同名头文件） |
| `source_estate/module_charge/symmetry_rho.cpp` | 150 | 电荷密度对称化 |
| `source_estate/module_charge/symmetry_rho.h` | 54 | 同上，声明 |

说明：
- 16 个 `.cpp` 是代码量统计表 `14_sloc_source_sha256.tsv` 登记的源文件，SHA256 与该表一致。
- 其余是这些 `.cpp` 对应的头文件，全部逐字节取自 ABACUS v3.9.0.23 原软件。

## 第三方许可

以原项目的 LICENSE 为准，原文随本目录提供：**ABACUS** 使用 GNU LGPL v3，原文见 [`LICENSE-ABACUS`](LICENSE-ABACUS)（取自 ABACUS v3.9.0.23 原软件根目录 `LICENSE`），适用于本目录全部文件。
