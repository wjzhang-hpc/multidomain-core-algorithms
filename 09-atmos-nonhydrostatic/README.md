# WRF非静力动力推进算法（HX-GN-09）

负责人：王昊明  
来源软件及版本：WRF 4.6.1  
整理版本：v2026.12，整理日期：2026-12-07。

## 算法与封装边界

RHS、Acoustic四过程、Scalar三过程；六个moisture物种共用Scalar入口。封装调用原WRF数值模块，依赖匹配的WRF domain、solve_em调度、Halo/RSL_LITE与I/O；不是独立WRF求解器。

## 源码组织

`src/ROMS/`或`src/WRF/`保留来源软件相对路径；`src/CorePack/`保留封装包内部src/adapter及DuckNC变体的相对路径。所列上游文件为阅读和提取溯源子集，不能当作完整宿主发行版单独构建。冻结配置预处理参考、构建入口及封装发行材料见对应Release附件。

来源版本说明：ROMS原始运行输出的history标记为4.3，开发快照未记录可核验的Git提交号；不得写成COAWST旧副本的2023版本。WRF匹配4.6.1。第三方许可证原文和文件内版权声明保留，未另设或推定新的上游许可证。

## 验证范围

当前矩阵已有输出在历史Q判据下均PASS。
用户选定的统一最大绝对误差1e-6条件下，本算法当前矩阵已有逐点统计均满足；这只是对保留输出的重评，未重新运行模型，也未证明差异根因已经修复。历史Q比较器及原FAIL结论保留。阈值单位与对应变量相同，当前结论只覆盖记录的算例、配置、布局及积分时长。WRF三个Scalar调用点的rqvften数组临时量警告仍待运行期核实；24小时缺次日边界未验证。

## 必要依赖

已编译的WRF-4.6.1宿主工程、原始libwrflib.a、驱动、RSL_LITE、I/O库、匹配编译器/MPI/NetCDF。

## 文件清单

- `README.md`：本说明。
- `LICENSE-WRF.txt`
- `src/CorePack/src/communication/wrf_core_boundary.F90`
- `src/CorePack/src/communication/wrf_core_halo_api.F90`
- `src/CorePack/src/interface/wrf_core_acoustic_workspace.F90`
- `src/CorePack/src/interface/wrf_core_adapter.F90`
- `src/CorePack/src/interface/wrf_core_api.F90`
- `src/CorePack/src/interface/wrf_core_context.F90`
- `src/CorePack/src/interface/wrf_core_scalar_views.F90`
- `src/CorePack/src/interface/wrf_core_scalar_workspace.F90`
- `src/CorePack/src/interface/wrf_core_status.F90`
- `src/CorePack/src/interface/wrf_core_views.F90`
- `src/CorePack/src/interface/wrf_core_workspace.F90`
- `src/CorePack/src/kernels/wrf_acoustic_kernel.F90`
- `src/CorePack/src/kernels/wrf_rhs_kernel.F90`
- `src/CorePack/src/kernels/wrf_scalar_kernel.F90`
- `src/WRF/LICENSE.txt`
- `src/WRF/dyn_em/module_em.F`
- `src/WRF/dyn_em/module_small_step_em.F`
- `src/WRF/dyn_em/solve_em.F`
- `src/WRF/share/module_model_constants.F`
