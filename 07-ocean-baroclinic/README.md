# ROMS三维斜压时间推进算法（HX-GN-07）

负责人：王昊明  
来源软件及版本：ROMS 4.3（原始运行输出标记）；roms-develop本地源码快照，提交号未记录  
整理版本：v2026.12，整理日期：2026-12-07。

## 算法与封装边界

六个Kernel：预处理、压力梯度、动量RHS、水平混合、三维动量推进、温盐推进；Core、ROMS Adapter和服务接口分层。完整模拟依赖ROMS宿主初始化、调度、边界、MPI与I/O。

## 源码组织

`src/ROMS/`或`src/WRF/`保留来源软件相对路径；`src/CorePack/`保留封装包内部src/adapter及DuckNC变体的相对路径。所列上游文件为阅读和提取溯源子集，不能当作完整宿主发行版单独构建。冻结配置预处理参考、构建入口及封装发行材料见对应Release附件。

来源版本说明：ROMS原始运行输出的history标记为4.3，开发快照未记录可核验的Git提交号；不得写成COAWST旧副本的2023版本。WRF匹配4.6.1。第三方许可证原文和文件内版权声明保留，未另设或推定新的上游许可证。

## 验证范围

三维UPWELLING 2/4进程在历史Q判据下仍FAIL；DuckNC 2/4进程PASS。首次内部差异定位到首步step_uv出口，根因未确认。三维8进程不在本次验收范围，历史失败材料仍在原工程保留。
用户选定的统一最大绝对误差1e-6条件下，本算法当前矩阵已有逐点统计均满足；这只是对保留输出的重评，未重新运行模型，也未证明差异根因已经修复。历史Q比较器及原FAIL结论保留。阈值单位与对应变量相同，当前结论只覆盖记录的算例、配置、布局及积分时长。新构建产物的完整矩阵回归尚未全部完成；完整模拟仍依赖宿主。

## 必要依赖

匹配配置的ROMS完整宿主源码/模块/对象、编译器/MPI/NetCDF；UPWELLING与DuckNC库及ABI不能混用。

## 文件清单

- `README.md`：本说明。
- `LICENSE-ROMS.md`
- `src/CorePack/adapter/roms/main3d_corepack.patch`
- `src/CorePack/adapter/roms/roms_baroclinic_adapter.F90`
- `src/CorePack/adapter/roms/roms_baroclinic_services.F90`
- `src/CorePack/src/core/baroclinic_context.F90`
- `src/CorePack/src/core/baroclinic_kinds.F90`
- `src/CorePack/src/core/baroclinic_status.F90`
- `src/CorePack/src/core/baroclinic_views.F90`
- `src/CorePack/src/core/baroclinic_workspace.F90`
- `src/CorePack/src/interface/baroclinic_core_api.F90`
- `src/CorePack/src/kernels/baroclinic_pre_step_kernel.F90`
- `src/CorePack/src/kernels/baroclinic_pressure_gradient_kernel.F90`
- `src/CorePack/src/kernels/baroclinic_rhs_momentum_kernel.F90`
- `src/CorePack/src/kernels/baroclinic_step_t_kernel.F90`
- `src/CorePack/src/kernels/baroclinic_step_uv_kernel.F90`
- `src/CorePack/src/kernels/baroclinic_uv_mixing_kernel.F90`
- `src/CorePack/src/services/baroclinic_service_api.F90`
- `src/CorePack/src/services/serial/baroclinic_serial_services.F90`
- `src/CorePack/variants/ducknc/adapter/roms/main3d_corepack.patch`
- `src/CorePack/variants/ducknc/adapter/roms/roms_baroclinic_adapter.F90`
- `src/CorePack/variants/ducknc/adapter/roms/roms_baroclinic_services.F90`
- `src/CorePack/variants/ducknc/src/core/baroclinic_context.F90`
- `src/CorePack/variants/ducknc/src/core/baroclinic_kinds.F90`
- `src/CorePack/variants/ducknc/src/core/baroclinic_status.F90`
- `src/CorePack/variants/ducknc/src/core/baroclinic_views.F90`
- `src/CorePack/variants/ducknc/src/core/baroclinic_workspace.F90`
- `src/CorePack/variants/ducknc/src/interface/baroclinic_core_api.F90`
- `src/CorePack/variants/ducknc/src/kernels/baroclinic_pre_step_kernel.F90`
- `src/CorePack/variants/ducknc/src/kernels/baroclinic_pressure_gradient_kernel.F90`
- `src/CorePack/variants/ducknc/src/kernels/baroclinic_rhs_momentum_kernel.F90`
- `src/CorePack/variants/ducknc/src/kernels/baroclinic_step_t_kernel.F90`
- `src/CorePack/variants/ducknc/src/kernels/baroclinic_step_uv_kernel.F90`
- `src/CorePack/variants/ducknc/src/kernels/baroclinic_uv_mixing_kernel.F90`
- `src/CorePack/variants/ducknc/src/services/baroclinic_service_api.F90`
- `src/CorePack/variants/ducknc/src/services/serial/baroclinic_serial_services.F90`
- `src/ROMS/Include/cppdefs.h`
- `src/ROMS/Include/globaldefs.h`
- `src/ROMS/Include/set_bounds.h`
- `src/ROMS/Include/tile.h`
- `src/ROMS/License_ROMS.md`
- `src/ROMS/Nonlinear/main3d.F`
- `src/ROMS/Nonlinear/pre_step3d.F`
- `src/ROMS/Nonlinear/prsgrd.F`
- `src/ROMS/Nonlinear/prsgrd31.h`
- `src/ROMS/Nonlinear/prsgrd32.h`
- `src/ROMS/Nonlinear/prsgrd40.h`
- `src/ROMS/Nonlinear/prsgrd42.h`
- `src/ROMS/Nonlinear/prsgrd44.h`
- `src/ROMS/Nonlinear/rhs3d.F`
- `src/ROMS/Nonlinear/step3d_t.F`
- `src/ROMS/Nonlinear/step3d_uv.F`
- `src/ROMS/Nonlinear/uv3dmix.F`
- `src/ROMS/Nonlinear/uv3dmix2_geo.h`
- `src/ROMS/Nonlinear/uv3dmix2_s.h`
- `src/ROMS/Nonlinear/uv3dmix4_geo.h`
- `src/ROMS/Nonlinear/uv3dmix4_s.h`
