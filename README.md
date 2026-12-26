# AtomWorkbench

**[中文使用说明 · 快速开始与界面图解](docs/USAGE.md)**

分析 PyBSI 实验目录，查看逐点占据、帧间存活、重排列、扫描曲线和拟合结果。Python 与 MATLAB 可分别运行。

## Python

在 Python 子目录中用 Python 3.13 虚拟环境运行以下命令。

```powershell
python -m pip install -r requirements.txt
python test_core.py
python -m unittest test_regressions
python main.py
```

测试使用临时生成的图像和表格。打开实验目录后先检查周期、F1/F2 和 ROI 编号。

## MATLAB

将 MATLAB 子目录设为当前目录，运行 `atom_workbench`。使用本地标定。atomcounter 的 Legacy 模式依赖本地 Atom_ROI_1201.mat 和 threshold_1201.mat，默认关闭。

[三程序联动指南](INTEGRATION.md)

© Hao Lab @ GSCAEP。第三方组件权利归原作者所有。
