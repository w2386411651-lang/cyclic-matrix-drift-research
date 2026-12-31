# 把两个误差分开

## 1　起点的选取

只需考虑 $c$ 有有限极限的子列。取实现 $T=V$ 的矩阵。按前稿 U 第 02 节，在各顶点压缩到全圈非零广义特征空间。因 $T>n-1$，这些空间恰为 $n$ 维，段乘积的奇异值逐项不增。调相使全迹为正实数。选全圈乘积 Frobenius 范数最小的起点为 0。

从这里逐步作极分解，变换各顶点的正交或酉基。各步成为 $e^{-hX_i}$，最后一步再右乘酉矩阵 $U$。写
$$
 S=\sum_iX_i,\quad X_i\succeq0,\quad a_i=\operatorname{tr}X_i,\quad
 \operatorname{tr} S=1,\quad z=\|U-I\|_F .
$$
$h$ 是全圈行列式模的负对数，$h\le-\log(1-\xi)$。若 $h=0$，单位对角组可行。前稿 (T4) 给出 $n/D=1+O(\xi)$。由 (U7) 配方前的估计，对绝对常数 $C$ 有
$$
 0\le T-D\le C(\eta h+h^4)-.4z^2.
$$
若 $h/\xi\to0$，结论所需的上界已得。否则再取子列使 $h/\xi\to u\in(0,1]$。于是 $\eta=O(h^3)$ 且 $z=O(h^2)$。

## 2　同一组对角量兼顾所有起点

设 $Q_p$ 是从 $p$ 开始的全圈乘积，定义
$$
 B_p=(I-Q_pQ_p^*)/(2h),\qquad b^p=\lambda^\downarrow(B_p).
$$
对各阶前缀和取所有 $b^p$ 的最大值，再作最小凹上包，令 $v$ 是它的相邻差。$v$ 降序、非负，和等于 $\operatorname{tr}B_0\le1$。末点由起点选择保证，上界来自行列式。设
$$
 \lambda=\lambda^\downarrow(S),\quad \psi(x)=\sqrt{1-2hx},\quad
 L_j=-\log\psi(v_j),\quad E=\sum_j e^{-L_j}.
$$
下面分别控制 $T-E$ 和 $E-D$。