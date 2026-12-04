# 02 面向材料模拟的神经网络势驱动分子动力学空间分解并行算法

- **编号与用例标识**：02，对应 HX-GN-02
- **负责人**：程升瑶
- **来源软件及版本**：ABACUS v3.11.0-beta8（北京大学 MDCell 分支，上游 commit 未知）＋ NEP_CPU 1.4

## 核心模块说明

- **空间分解**：采用三维笛卡尔域分解（`domain_decomposition`）。每个 MPI 进程只保存本子域的 owned 原子（`MDCell`/`LocalAtom`），结构由各进程按子域分布式读入并完成复制（`distributed_mdcell_reader`）。
- **进程间通信**：每步经 26 个方向交换 ghost/Halo 原子；ghost 力回传给所属进程（`MPI_Alltoallv`）；原子越界时跨域迁移（6 方向迭代）。
- **力的计算**：NEP 势接口（`esolver_nep`）把 owned 与 ghost 原子装配成邻居表（`neighbor_search`），交给 NEP_CPU 的 `compute_for_lammps` 计算能量、力和维里（`nep/`）。
- **积分与调度**：MD 主循环（`run_md`），NVT 下的 Nose–Hoover 链积分（`nhchain`），以及受力、温度等全局量的计算（`md_func`、`md_base`）。

## 文件清单（`src/` 下保持原软件中相对 `source/` 的路径；`nep/` 来自 NEP_CPU 1.4）

共 36 个文件，11,090 行（物理行）。其中 C 组 7 个文件 773 行，见表末。

| 路径 | 行数 | 作用 |
|---|---:|---|
| `source_cell/module_neighlist/domain_decomposition.cpp` | 789 | 三维域分解：笛卡尔通信器、ghost 交换、ghost 力回传、原子迁移 |
| `source_cell/module_neighlist/domain_decomposition.h` | 128 | 域分解类及通信报文结构声明 |
| `source_cell/module_neighlist/local_atom.h` | 64 | owned/ghost 原子记录类型 |
| `source_cell/module_neighlist/neighbor_search.cpp` | 237 | 本地邻居表构建，含由 MDCell 装配邻居原子的适配层 |
| `source_cell/module_neighlist/neighbor_search.h` | 156 | 邻居搜索类声明 |
| `source_cell/md_cell.cpp` | 514 | MDCell 数据结构：owned/ghost 容器，转调域分解通信 |
| `source_cell/md_cell.h` | 118 | MDCell 类声明 |
| `source_cell/base_cell.h` | 60 | BaseCell 抽象接口（MDCell 替换 UnitCell 的多态接缝） |
| `source_cell/distributed_mdcell_reader.cpp` | 387 | 分布式 STRU 读入、按子域裁剪复制、构造 MDCell |
| `source_cell/distributed_mdcell_reader.h` | 26 | 分布式读入入口声明 |
| `source_cell/md_stru_file_metadata.h` | 28 | 读入结构的元数据类型 |
| `source_base/parallel_cell.cpp` | 37 | 通信域（CommunicationDomain）封装 |
| `source_base/parallel_cell.h` | 30 | 通信域声明 |
| `source_esolver/esolver_nep.cpp` | 404 | NEP 能量求解器：组装缓冲、调用 NEP、写回力、Allreduce 能量/维里 |
| `source_esolver/esolver_nep.h` | 113 | NEP 求解器类声明 |
| `source_esolver/esolver.h` | 86 | ESolver 基类（含 MDCell 路径分派用的虚函数） |
| `source_md/run_md.cpp` | 121 | MD 主循环 `md_line` |
| `source_md/run_md.h` | 28 | MD 主循环声明 |
| `source_md/md_base.cpp` | 245 | MD 基类：初始化、半步更新、位置更新（触发迁移）、输出 |
| `source_md/md_base.h` | 98 | MD 基类声明 |
| `source_md/md_func.cpp` | 861 | MD 公共函数：初速度、受力与维里、温度、应力 |
| `source_md/md_func.h` | 264 | MD 公共函数声明 |
| `source_md/nhchain.cpp` | 898 | Nose–Hoover 链恒温器（NVT） |
| `source_md/nhchain.h` | 103 | Nose–Hoover 链声明 |
| `source_main/driver_run.cpp` | 212 | 驱动入口：MD＋MDCell 分支的调度 |
| `source_main/driver.h` | 45 | 声明 `driver_run` 的头文件（原软件中没有同名的 `driver_run.h`） |
| `nep/nep.cpp` | 3,095 | NEP 计算核心：描述符、径向/角向/ZBL 受力（`compute_for_lammps`） |
| `nep/nep.h` | 241 | NEP 类声明 |
| `nep/nep_utilities.h` | 929 | NEP 基函数与数学工具 |
| `source_cell/module_neighlist/bin_manager.cpp` | 276 | C 组：分箱与邻居表构建实现 |
| `source_cell/module_neighlist/bin_manager.h` | 203 | C 组：分箱器声明 |
| `source_cell/module_neighlist/page_allocator.cpp` | 79 | C 组：邻居表分页分配器 |
| `source_cell/module_neighlist/page_allocator.h` | 37 | C 组：分页分配器声明 |
| `source_cell/module_neighlist/neighbor_list.h` | 44 | C 组：邻居表容器 |
| `source_cell/module_neighlist/neighbor_atom.h` | 76 | C 组：邻居搜索用原子记录 |
| `source_cell/module_neighlist/neighbor_types.h` | 58 | C 组：整数范围守卫等公共类型 |

说明：
- 除 `driver.h`、`nep/` 和 C 组外的 25 个文件，是代码量审计 A、B 两组涉及的全部文件，即 MPI/MDCell 并行核心与 NEP 接口、流程调度，逐字节取自原软件。
- 标注“C 组”的 7 个文件是审计附注 C 组：本地邻居表通用实现，属于算法流程，不计入核心代码量统计（2,570 行口径）。它们同样逐字节取自原软件。
- `nep/` 的三个文件与 NEP_CPU-1.4 发布包中的 `src/nep.cpp`、`include/nep.h`、`include/nep_utilities.h` 逐字节相同，也与封装库实际编译使用的 `core_src/nep/` 相同。

## 第三方许可

以原项目的 LICENSE 为准，原文随本目录提供：

- **ABACUS**：GNU LGPL v3，原文见 [`LICENSE-ABACUS`](LICENSE-ABACUS)（取自原软件根目录 `LICENSE`）。适用于 `nep/` 以外的全部文件。
- **NEP_CPU 1.4**：GNU GPL v3，原文见 [`LICENSE-NEP_CPU`](LICENSE-NEP_CPU)（取自 NEP_CPU-1.4 发布包 `LICENSE`）。适用于 `nep/` 下的文件。
