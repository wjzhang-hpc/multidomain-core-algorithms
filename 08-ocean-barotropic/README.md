# ROMS二维正压时间推进算法（HX-GN-08）

负责人：王昊明  
来源软件及版本：ROMS 4.3系列本地开发快照；来源与逐文件哈希见清单，提交号未记录  
整理版本：v2026.12，整理日期：2026-12-07。

## 算法与封装边界

三个Kernel：输运/时间权重准备、自由水面更新、深度平均动量更新。预测、校正、辅助收尾时序及真实边界/MPI仍由ROMS宿主承担。

## 源码组织

`src/ROMS/`或`src/WRF/`保留来源软件相对路径；`src/CorePack/`保留封装包内部src/adapter及DuckNC变体的相对路径。所列上游文件为阅读和提取溯源子集，不能当作完整宿主发行版单独构建。冻结配置预处理参考、构建入口及封装发行材料见对应Release附件。

来源版本说明：ROMS原始运行输出的history标记为4.3，开发快照未记录可核验的Git提交号；不得写成COAWST旧副本的2023版本。WRF匹配4.6.1。第三方许可证原文和文件内版权声明保留，未另设或推定新的上游许可证。

## 验证范围

当前矩阵已有输出在历史Q判据下均PASS。
用户选定的统一最大绝对误差1e-6条件下，本算法当前矩阵已有逐点统计均满足；这只是对保留输出的重评，未重新运行模型，也未证明差异根因已经修复。历史Q比较器及原FAIL结论保留。阈值单位与对应变量相同，当前结论只覆盖记录的算例、配置、布局及积分时长。新构建产物的完整矩阵回归尚未全部完成；完整模拟仍依赖宿主。

## 必要依赖

匹配配置的ROMS完整宿主源码/模块/对象、编译器/MPI/NetCDF；UPWELLING与DuckNC库及ABI不能混用。

## 文件清单

- `README.md`：本说明。
- `LICENSE-ROMS.md`
- `src/CorePack/adapter/roms/barotropic_roms_api.F90`
- `src/CorePack/adapter/roms/roms_barotropic_adapter.F90`
- `src/CorePack/adapter/roms/roms_barotropic_services.F90`
- `src/CorePack/src/core/barotropic_context.F90`
- `src/CorePack/src/core/barotropic_kinds.F90`
- `src/CorePack/src/core/barotropic_status.F90`
- `src/CorePack/src/core/barotropic_views.F90`
- `src/CorePack/src/core/barotropic_workspace.F90`
- `src/CorePack/src/interface/barotropic_core_api.F90`
- `src/CorePack/src/kernels/barotropic_momentum_kernel.F90`
- `src/CorePack/src/kernels/barotropic_surface_kernel.F90`
- `src/CorePack/src/kernels/barotropic_transport_kernel.F90`
- `src/CorePack/src/services/barotropic_service_api.F90`
- `src/CorePack/src/services/serial/barotropic_serial_services.F90`
- `src/CorePack/variants/ducknc/adapter/roms/barotropic_roms_api.F90`
- `src/CorePack/variants/ducknc/adapter/roms/roms_barotropic_adapter.F90`
- `src/CorePack/variants/ducknc/adapter/roms/roms_barotropic_services.F90`
- `src/CorePack/variants/ducknc/src/core/barotropic_context.F90`
- `src/CorePack/variants/ducknc/src/core/barotropic_kinds.F90`
- `src/CorePack/variants/ducknc/src/core/barotropic_status.F90`
- `src/CorePack/variants/ducknc/src/core/barotropic_views.F90`
- `src/CorePack/variants/ducknc/src/core/barotropic_workspace.F90`
- `src/CorePack/variants/ducknc/src/interface/barotropic_core_api.F90`
- `src/CorePack/variants/ducknc/src/kernels/barotropic_momentum_kernel.F90`
- `src/CorePack/variants/ducknc/src/kernels/barotropic_surface_kernel.F90`
- `src/CorePack/variants/ducknc/src/kernels/barotropic_transport_kernel.F90`
- `src/CorePack/variants/ducknc/src/services/barotropic_service_api.F90`
- `src/CorePack/variants/ducknc/src/services/serial/barotropic_serial_services.F90`
- `src/ROMS/Include/cppdefs.h`
- `src/ROMS/Include/globaldefs.h`
- `src/ROMS/Include/set_bounds.h`
- `src/ROMS/Include/tile.h`
- `src/ROMS/License_ROMS.md`
- `src/ROMS/Nonlinear/main3d.F`
- `src/ROMS/Nonlinear/step2d.F`
- `src/ROMS/Nonlinear/step2d_LF_AM3.h`
- `src/ROMS/Nonlinear/wetdry.F`
- `src/ROMS/Utility/set_weights.F`
