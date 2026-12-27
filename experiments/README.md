# 爱心区域的 Poisson 方程

[返回首页](../README.md) · [作业10 第 2 题解答](../assignments/hw10/question02.pdf) · [离线网页](../delivery/heart_simulator.html) · [研究讲义](../delivery/heart_poisson_report.pdf)

给定凹角为 $\alpha$ 的爱心区域，外轮廓围成的面积归一化为 1。挖去数字笔画后，在剩余区域 $G$ 上解 $-\Delta u=1$，全部边界取 $u=0$。数字 0 中间的孤岛也参与计算。比较两个量

$$
M=\max_G u,\qquad T=\int_G u\,dx=\int_G|\nabla u|^2\,dx .
$$

## 固定字高和固定面积的比较

取 $\alpha=240^\circ$，数字中心为 $(0,-0.10)$，笔画参数为 0.12。下表来自 [metrics.json](results/research/metrics.json) 的 `convergence` 数组，取三角形面积上限 $3.75\times10^{-5}$。

| 图案 | 尺度 | 孔洞面积 | 解积分 | 最大值 |
|---|---:|---:|---:|---:|
| 无孔 | — | 0 | 0.03173885 | 0.06577478 |
| 1314 | 0.25 | 0.050175 | 0.00817839 | 0.02060749 |
| 520 | 0.25 | 0.063300 | 0.00765772 | 0.02027752 |
| 520，等面积 | 0.222578 | 0.050175 | 0.00887283 | 0.02230033 |

数字孔洞互不包含，不能用区域单调性比较。表中大小关系只适用于列出的几何参数和离散网格。

![不同顶角与孔洞的有限元解](results/research/solution_gallery.png)

[顶角与积分、峰值的关系](results/research/angle_metrics.png) · [几何验证](results/geometry/verification.json) · [圆盘误差](results/disk_validation/convergence.png) · [L 形域加密](results/corner_validation/corner_convergence.png)

## 浏览器模拟

下载仓库后，双击 `delivery/heart_simulator.html`。网页在本地运行，支持改变角度、数字、笔画宽度和位置，也可以导出 PNG 与 JSON。比较不同参数时请同时查看色标与数值。

网页用阶梯边界有限差分，Python 使用贴边三角网格上的分片线性有限元。上述同字高有孔算例在网页分辨率 300 时，积分相对细网格有限元值高约 4.7%–5.3%，分辨率 480 时高约 3.1%–3.3%。这是两种离散方法间的差异，不能作为精确解的误差界。

若已安装 Node.js，可在仓库根目录运行以下检查。两条命令均只使用 Node.js 内置模块。

~~~sh
node src/check_simulator.js
node src/crosscheck_simulator.js
~~~

[网页检查结果](results/simulator_validation/checks.json) · [9 组交叉比较](results/web_validation/crosscheck.json)

## 读取已有数值场

[研究配置](configs/research.json)列出角度、尺度、位置和网格参数。[cases](results/research/cases/) 保存 21 组基准与变体的网格和节点值，对应 metrics.json 的 `cases` 数组，三角形面积上限为 0.0006。上表采用更细网格，两者数值略有差异。

在仓库根目录运行下列 Python 代码即可从一个保存场重算积分。每个三角形上的线性函数积分等于三角形面积乘三个顶点值的平均数。

~~~python
import numpy as np

with np.load("experiments/results/research/cases/a240_1314.npz") as data:
    p, t, u = data["points"], data["triangles"], data["u"]

a = p[t[:, 1]] - p[t[:, 0]]
b = p[t[:, 2]] - p[t[:, 0]]
area = 0.5 * np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
print("M =", u.max(), "T =", area @ u[t].mean(axis=1))
~~~

## 重现实验

以下命令从仓库根目录运行。重跑会更新相应的实验结果与图片。建议使用 Python 3.12 和单独的虚拟环境。

~~~sh
python -m venv .venv
~~~

Windows PowerShell 中用 `.\.venv\Scripts\Activate.ps1` 激活环境。macOS 或 Linux 中运行 `source .venv/bin/activate`。随后执行

~~~sh
python -m pip install -r requirements.txt
python src/plot_geometry.py
python src/verify_disk.py
python src/verify_corner.py
python src/research.py
~~~

| 模块 | 用途 |
|---|---|
| [geometry.py](../src/geometry.py) 和 [hole_geometry.py](../src/hole_geometry.py) | 外边界及数字笔画 |
| [mesh_domain.py](../src/mesh_domain.py) | 三角剖分、孤岛处理和残差估计 |
| [fem.py](../src/fem.py) | 刚度矩阵、载荷、求解与误差积分 |
| [verify_disk.py](../src/verify_disk.py) 和 [verify_corner.py](../src/verify_corner.py) | 圆盘光滑解与 L 形域奇异解验证 |
| [research.py](../src/research.py) | 主实验、网格对照和自适应加密 |

依赖版本见 [requirements.txt](../requirements.txt)。Triangle 和 Shapely 通过包管理器安装，使用时适用各自的许可条款。

## 重建教学材料

[研究讲义](../delivery/heart_poisson_report.pdf) · [投影片](../delivery/heart_paper_slides.pdf) · [讲稿](../delivery/heart_paper_lecture.pdf) · [LaTeX 与绘图脚本](../delivery/latex/)

在 Windows 下安装 XeLaTeX、ctex、Beamer、TikZ 和 needspace，确保中文字体可用。激活上述 Python 环境后在仓库根目录用 PowerShell 执行

~~~powershell
.\src\build_teaching.ps1
~~~

脚本先读取已有结果生成插图，再双轮编译三份文档。只重建研究讲义时可运行 `python src/build_report.py`。其他系统需调整 Windows 字体配置和绘图脚本中的中文字体。
