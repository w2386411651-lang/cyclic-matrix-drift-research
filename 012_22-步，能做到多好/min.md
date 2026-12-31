# 把分表选择消去

## 1　一个必要条件

记 $u=\sum_a E_a/X$，$d_i=z_i-z_{i-1}$。将 (M4) 各式乘 $\lambda_i$ 再求和，用 (M5)、(M6)，只要 $B\le\beta+1$ 就有
$$
 Xu\ge\sum_i\lambda_i(X-y_{i-1})-\sum_a T(\lambda_a)
 \ge\sum_i\lambda_i(X-y_{i-1})-\beta B/X .
$$
代入乘子并分部求和。以下 $p$ 始终满足 $1=p_0\le\cdots\le p_k=\beta$，末值 $\beta$ 也可变。于是
$$
 1\le\min_{p:\ B\le\beta+1}
 \left\{\sum_{i<k}\frac{d_i}{p_i}+\frac{1+u-z_{k-1}}\beta
                         +\frac{B}{X^2}\right\}. \tag{M7}
$$
若所用乘子使 (M6) 的左边严格为正，则对应的花括号严格大于 1。

## 2　把限制换成一个实数

花括号对 $p$ 凸，$B-\beta-1$ 是仿射函数。因 $B\ge\beta-1$，目标在 $\beta\to\infty$ 时趋于无穷。取严格递增且充分接近 1 的各点，得到严格可行点。故由凸规划强对偶，存在最优乘子 $\tau\ge0$。

写 $\tau=Y^{-2}-X^{-2}$，即 $0<Y\le X$。将花括号加上 $\tau(B-\beta-1)$，仅对有序 $p$ 取最小值，记为 $H$。条件 (M7) 等价于存在这样的 $Y$ 使 $H\ge1$。这是对必要条件的等价变换，下一步仍须排除它比原问题宽松的可能。
