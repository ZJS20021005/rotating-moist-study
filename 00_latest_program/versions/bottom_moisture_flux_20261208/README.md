# 下板固定水汽通量可选版本

本版本仅在用户明确指定“下板固定水汽通量版本”时使用。默认程序、现有算例和续算继续使用其既定水汽边界。此目录与原程序独立保存。

基准为 `rotating_case_inventory/00_latest_program/versions/online_budgets_v1` 中的 `online-budgets-v2`，Git 基准提交 `be3410690b53d69a1518deb0e160a93eab87791d`。路径中的 v1 是历史目录名，以 VERSION 为准。

## 通量定义

规定下板无量纲向上扩散通量

$$J_q=-S_m\kappa\,\partial_z q\big|_{z=0}.$$

`qfluxbot > 0` 从底板向域内输入水汽，`qfluxbot = 0` 为绝湿下板，负值表示向下移出水汽。当前分子扩散设置为 `kpa=kps=1/sqrt(Ra*Pr)`。因此规定梯度为 `-qfluxbot/(Sm*kpa)`。上板继续使用 `bou.in` 的固定 `qvaptop`。

## 启用

在独立通量版本的 `bou.in` 末尾加入以下 Fortran namelist。下例为 Ek=0.03、β=1.4 的 NSFS 原算例后期下板平均水汽输入量的对照设置。

```fortran
&moisture_boundary
 qvap_bottom_bc = 1,
 qfluxbot = 2.47d-4
/
```

`bou.in` 中缺少此 namelist 或 `qvap_bottom_bc=0` 时使用原下板固定水汽值。已有输入行保持兼容。重复或格式错误的配置将报错。通量模式下 `qvapbot` 用于已有初始剖面元数据，实际下板水汽值由首层水汽和规定通量恢复。旧定值初场转到通量边界会产生边界调整瞬变。`nread=0` 时现有 drizzle 初始文件仍按 `bou.in` 的参数进行检查，通量条件从首次水汽 RHS 开始施加。下板原生 Nuq 诊断采用既有扩散归一化，因此其值为 `qfluxbot/kps`。

## 构建与验证

源代码在 `source/`，保留原有平台 Makefile。验证脚本和结果在 `tests/`。构建在独立目录进行。新版本单独安装和命名，启动算例时明确选择该版本。

GitHub 版本保存在独立分支 `feature/bottom-moisture-flux-20261208` 的 `00_latest_program/versions/bottom_moisture_flux_20261208/`。本版本的使用需由用户逐次明确指定。

`run_template/bou.in` 是原 NSFS `conti4/run/bou.in` 的参数副本，末尾已加入上述配置。它保留原续算参数和输出间隔；使用前需按目标运行准备重启文件和运行时长。已有远端算例不会被此示例自动更改。
