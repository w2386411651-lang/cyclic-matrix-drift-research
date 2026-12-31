# 有少量余地的分配可以返回原环

## 1　精确平方亏损

反过来取实现 $T=V$ 的矩阵。按 U 稿第 02 节作压缩和极分解。全迹调为正实，因子为 $e^{-hX_i}$，最后一步再右乘 $U$，其中
$$
 X_i\succeq0,\qquad S=\sum X_i,\qquad\operatorname{tr}S=1,\quad
 \|U-I\|_F=O(h),\qquad 0<h\le\xi+O(\xi^2).
$$
$h=0$ 时差距为零。设 $a_i=\operatorname{tr}X_i$，$p=\operatorname{tr}S^2$。全圈各起点的归一化平方亏损矩阵为 $B_s$，记 $\sigma=\max_s\operatorname{tr}B_s$。窗口漏去 $I$ 时记 $B_W=(I_n-P_WP_W^*)/(2h)$。有
$$
 \begin{gathered}
 \sigma=1-hp+O(h^2),\qquad T\le n-h+h^2p/2+O(h^3),\\
 \|B_W-(S-X_I)\|_*=O(h),\qquad
 \operatorname{tr}B_W\le\sigma-(1-Ch)\sum_{i\in I}a_i .
 \end{gathered}                                                       \tag{V5}
$$
星号范数是核范数。将酉移到末端只使部分 $X_i$ 共轭，总改变量为 $O(h)$。按移位后的和 $Y$ 展开，亏损矩阵为 $Y-hY^2+O_*(h^2)$，余项由指数级数及总迹 1 控制。最后一式对缺口各步用 R 稿第 03 节的正矩阵相消，每项迹至少 $(1-Ch)a_i$。这些界均与维度无关。

## 2　实际分配

假设 $w$ 只占 $r$ 轴，满足 (V2) 且所有 $j<r$ 有固定正余量。将 $w$ 乘 $\sigma$，将 $z_i$ 乘 $1-C'h$，$C'$ 足够大。由 (V5)，对 $j<r$ 原有余量吸收误差，$j\ge r$ 只需比较全和。每轴取 $L_j=-\frac12\log(1-2h\sigma w_j)$。第 $i$ 步留 $h(1-C'h)z_{ij}$，每轴剩余负对数除以 $d$ 加到每步，因 $L_j\ge h\sigma w_j$ 可行。