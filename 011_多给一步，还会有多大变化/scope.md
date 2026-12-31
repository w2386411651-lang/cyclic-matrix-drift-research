# 当步数也在增大时

## 1　矩阵推论所需的前提

记 $B_G=F_{3,G}(\rho)/\rho$。此处 $F_{3,G}$ 按随附的整窗修订稿 (Y3) 定义。该稿 (Y1) 给出 $\rho=3\varepsilon^4$ 时
$$
 B_G=2/3-4\varepsilon^2+C_G\varepsilon^3+O(\varepsilon^4)
$$
且误差对 $G$ 一致。以此为前提，任意固定阶 $j\ge1$ 的前向差分满足
$$
 \Delta^j B_G=\varepsilon^3\Delta^j C_G+O_j(\varepsilon^4).
$$
因为差分系数的绝对值之和为 $2^j$。当 $\rho\downarrow0$ 且 $G\to\infty$ 时，由附录 (H8) 可得
$$
 \begin{aligned}
 G=o\big(\rho^{-1/(4j+4)}\big)\quad\Longrightarrow\quad
 (-1)^{j-1}\Delta^j B_G
 \sim j!K\,\varepsilon^3G^{-j-1} .
 \end{aligned} \tag{J11}
$$
尤其，相邻步数的严格增加在 $G=o(\rho^{-1/8})$ 时可以分辨，增量的严格下降在 $G=o(\rho^{-1/12})$ 时也可以分辨。对有界 $G$ 则直接用 (J1)。这些是充分条件。

## 2　不能省去的限定

对实际循环乘积，修订稿还要求 $g/d=\rho\xi$ 与 $\xi=O(\rho^{3/2})$ 等条件。若比较连续多个 $g$，须在相同 $\rho,\xi$ 下分别有整数 $d$，并满足原稿的统一估计。不能据此断言任意固定尺寸和预算下的性能差异。

第 01 至 13 节都是关于 (J3) 的结论。把它们解释为矩阵系数需要前稿的对应关系。本文未独立重证这项对应，未做全球优先权核查或设备测试。
