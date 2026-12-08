# 下板固定水汽通量可选版本

本版本仅在用户明确指定“下板固定水汽通量版本”时使用。默认程序、现有算例和续算继续使用其既定水汽边界。此目录与原程序独立保存。

基准为 `rotating_case_inventory/00_latest_program/versions/online_budgets_v1` 中的 `online-budgets-v2`，Git 基准提交 `be3410690b53d69a1518deb0e160a93eab87791d`。路径中的 v1 是历史目录名，以 VERSION 为准。

## 通量定义

规定下板无量纲向上扩散通量

$$J_q=-S_m\kappa\,\partial_z q\big|_{z=0}.$$

`qfluxbot > 0` 从底板向域内输入水汽，`qfluxbot = 0` 为绝湿下板，负值表示向下移出水汽。当前分子扩散设置为 `kpa=kps=1/sqrt(Ra*Pr)`。因此规定梯度为 `-qfluxbot/(Sm*kpa)`。上板继续使用 `bou.in` 的固定 `qvaptop`。

## 启用

在运行目录新建 `moisture_bc.in`，填写 Fortran namelist `/moisture_boundary/`，设置 `qvap_bottom_bc=1` 和 `qfluxbot`。通量数值由研究目标确定，本包没有为生产算例选定数值。下面的占位符需要替换成实际数值。

```fortran
&moisture_boundary
 qvap_bottom_bc = 1,
 qfluxbot = YOUR_DIMENSIONLESS_UPWARD_FLUX
/
```

文件缺省或 `qvap_bottom_bc=0` 使用原下板固定水汽值。`bou.in` 格式保持兼容。通量模式下 `qvapbot` 用于已有初始剖面元数据，实际下板水汽值由首层水汽和规定通量恢复。旧定值初场转到通量边界会产生边界调整瞬变。`nread=0` 时现有 drizzle 初始文件仍按 `bou.in` 的参数进行检查，通量条件从首次水汽 RHS 开始施加。下板原生 Nuq 诊断采用既有扩散归一化，因此其值为 `qfluxbot/kps`。

## 构建与验证

源代码在 `source/`，保留原有平台 Makefile。验证脚本和结果在 `tests/`。构建在独立目录进行。新版本单独安装和命名，启动算例时明确选择该版本。

GitHub 版本保存在独立分支 `feature/bottom-moisture-flux-20261208` 的 `00_latest_program/versions/bottom_moisture_flux_20261208/`。本版本的使用需由用户逐次明确指定。
