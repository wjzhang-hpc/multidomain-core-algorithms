# 高能粒子并行蒙特卡洛输运与动态调度算法

- 编号：01；用例标识：HX-GN-01。
- 负责人：宋锦源。
- 来源软件：Geant4 11.3.0、G4DMT 1.3及Paralux 1.3.0应用。
- 对应Release：01-v2026.12。
- 对应封装包：01-hep-mc-transport-v2026.12.tar.gz。

## 源码范围与调用关系

本目录提交DMT动态调度核心及Paralux应用衔接代码，保留原工程内部的相对路径。DMT核心覆盖ParticleInfo任务封装、本地粒子队列、工作线程取任务与事件重构、MPI跨进程负载均衡及全局终止检测。主要实现为DMTRunManager、DMTParticleComm及相应Messenger；应用Action提供几何与物理配置、初级粒子生成、轨迹分类和计分汇总入口。

Geant4负责Event、Track和Step级物理输运；本目录不包含Geant4完整引擎源码。应用中的G4EventManager::DoProcessing、G4TrackingManager::ProcessOneTrack及G4SteppingManager::Stepping等输运调用由外部Geant4库提供。

`src/`对应完整封装包中的`project/source/`：`src/G4DMT/`是调度核心，`src/include/`和`src/src/`是应用衔接层，`src/CMakeLists.txt`保留原应用构建入口。可选G4ART光学扩展、其构建辅助文件、运行输入和数据均随完整封装包提供。本源码副本用于当前HX-GN-01核心代码核查；完整应用构建须使用Release中的完整工程。

## 构建与使用

目标环境为Linux/AArch64及兼容的C++编译器、CMake、MPI和启用多线程支持的Geant4 11.3.0。配置好外部Geant4及MPI后，在独立可写源码副本中单独构建DMT子目录：

```bash
cmake -S src/G4DMT -B build-dmt -DWITH_GEANT4_UIVIS=OFF -DUSE_MPI=ON -DUSE_ROOT=OFF -DBUILD_SHARED_LIBS=OFF
cmake --build build-dmt --target G4DMT -j
```

生成配置头及FindG4DMT配置文件由保留的`.in`模板在配置时产生；CMake会向源码目录生成`include/DMTConfig.hh`和`cmake/FindG4DMT.cmake`，因此配置必须在可写副本中执行。本目录未提交旧构建目录、预生成的环境配置、二进制、备份、运行数据或历史日志。完整应用仍依赖包中的G4ART及其他模块，请遵照完整封装包README在独立可写副本中构建和运行。

HX-GN-01功能测试使用单节点、2个MPI进程，每进程4个工作线程及1个控制线程，关闭ART。三个冻结算例和Sea参考结果见完整包的`project/validated/`。正式比较采用A=0 TeV、p=0.005（0.5%）；三个算例全部有效且Q≤1，并通过退出状态、配置和日志完整性核验时满足测试要求。本次整理不改变数值计算实现、参考结果或原始实验记录，也不代表新增了一次构建或模拟验证。

## 许可与署名

原文件中的作者、版权及许可声明按原样保留，负责人是本次交付与维护联系人，不替代原作者。Geant4许可证原文见`LICENSE-Geant4.txt`，取自官方Geant4 v11.3.0源码的LICENSE文件：
https://raw.githubusercontent.com/Geant4/geant4/v11.3.0/LICENSE

This product includes software developed by Members of the Geant4 Collaboration ( http://cern.ch/geant4 ).

本目录不另行指定覆盖全部扩展文件的统一许可证；各文件保留其原有声明。本仓库用于项目内部协作。

## 文件清单

以下源码文件均与冻结完整封装包逐字节一致：

```text
src/CMakeLists.txt
src/G4DMT/CMakeLists.txt
src/G4DMT/cmake/FindG4DMT.cmake.in
src/G4DMT/include/DMTAnalysisManager.hh
src/G4DMT/include/DMTParticleComm.hh
src/G4DMT/include/DMTRunManager.hh
src/G4DMT/include/DMTRunManagerMessenger.hh
src/G4DMT/src/DMTAnalysisManager.cc
src/G4DMT/src/DMTConfig.hh.in
src/G4DMT/src/DMTParticleComm.cc
src/G4DMT/src/DMTRunManager.cc
src/G4DMT/src/DMTRunManagerMessenger.cc
src/include/ActionInitialization.hh
src/include/DetectorConstruction.hh
src/include/EventAction.hh
src/include/PhysicsList.hh
src/include/PrimaryGeneratorAction.hh
src/include/RayDetectedAction.hh
src/include/RunAction.hh
src/include/StackingAction.hh
src/include/SteppingAction.hh
src/include/TrackingAction.hh
src/src/ActionInitialization.cc
src/src/DetectorConstruction.cc
src/src/EventAction.cc
src/src/ParaluxConfig.hh.in
src/src/PhysicsList.cc
src/src/PrimaryGeneratorAction.cc
src/src/RayDetectedAction.cc
src/src/RunAction.cc
src/src/StackingAction.cc
src/src/SteppingAction.cc
src/src/TrackingAction.cc
src/src/main.cc
```

此外包含本README和Geant4许可证原文。
