# 哪些极限已经确定

## 1　同一组观测上限下比较两个最优值

设 $A_i$ 是算子范数至多为 1 的实或复矩阵，尺寸 $n_i\times n_{i+1}$，下标按模 $k$ 计算。令 $n=\min_i n_i\ge2$。观察长 $2\le d<k$ 的连续段 $W$ 的有序乘积 $P_W$，任选非负预算
$$
 e_j(P_W)^2=\sum_{\ell>j}\sigma_\ell(P_W)^2\le b_{Wj}\quad(j\ge0).
$$
奇异值按降序排。允许只测部分位置和秩。$V$ 是整圈绝对迹的最大值，$D$ 限制为非负矩形对角因子时的最大值。固定尺寸和两种长度，取
$$
       M=\sup_{V\ge n-\xi}(V/D-1),\qquad g=k-d,\qquad\eta=g/d .
$$
上确界对全部观测表取。本文考察 $\xi\downarrow0$，长度可以随之改变。$a\ll b$ 表示 $a/b\to0$。

## 2　定理

对任何这样的参数序列，以下两个结论允许 $n$ 同时变化。
$$
 \begin{aligned}
   \xi^3\ll\eta\ll\xi &\ \Longrightarrow\
                nM=(1-1/n+o(1))\eta\xi ,\\
   \eta\ll\xi^3 &\ \Longrightarrow\
                nM=(1/32+o(1))\xi^4 .
 \end{aligned}                                                     \tag{U1}
$$
当 $\eta/\xi\to\rho>0$，记 $J=nM/\xi^2$。若 $n=2$，则
$$
 J\longrightarrow [1-(1-\rho)_+^2]/4 .                            \tag{U2}
$$
对每个固定 $n\ge3$，存在常数 $C_n,c_n>0$，使每个充分小的固定正 $\rho$ 都满足
$$
 (1-1/n)\rho-C_n\rho^{3/2}\le\liminf J
 \le\limsup J\le(1-1/n)\rho-c_n\rho^{3/2}.                       \tag{U3}
$$
因此小正比值下，二维曲线低估高维最坏值。结论 (U3) 先固定 $\rho$ 取极限，再比较不同的小 $\rho$。它没有假设上下极限相等。

第 02、09、11 节使用附带前稿《逐坐标缩放的最坏损失》的约化、固定环长误差界及相邻两步例子，用 T 标记前稿公式。