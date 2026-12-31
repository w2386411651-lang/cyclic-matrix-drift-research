# 强信号下，维度改变误差的阶

## 1　矩阵模型

有 $k$ 个实或复矩阵 $A_i$，尺寸为 $n_i\times n_{i+1}$，算子范数至多 1。下标按模 $k$ 取值，$n=\min_i n_i\ge2$。每个起点给定长度 $1\le d<k$ 的观测段和若干非负预算，
$$
 P_i=A_i\cdots A_{i+d-1},\qquad
 e_j(P_i)^2=\sum_{a>j}\sigma_a(P_i)^2\le B_{ij}.
$$
奇异值降序排列。$j=0$ 控制总平方范数，$j>0$ 控制最佳秩 $j$ 近似的平方误差。允许只测其中一部分。定义
$$
 V=\max\left|\operatorname{tr}(A_0\cdots A_{k-1})\right|,\qquad
 D=\max_{\text{非负矩形对角因子}}\left|\operatorname{tr}(A_0\cdots A_{k-1})\right|.
$$
两者遵守同一组限制。允许对角元带符号或复相位也不会提高 $D$。给定 $B\ge0$，要求 $V/n\ge e^{-B}$。固定尺寸、环长、段长，允许改变各段的测量秩和预算，取 $V/D-1$ 的上确界，记作 $M_n(B)$，省略其余下标。

## 2　联合量级及首项

设 $2d\ge k+2$。存在只依赖 $k,d$ 的正数 $c,C,B_0$，对所有 $n\ge2$、$0<B<B_0$，
$$
      c\min(B,nB^2)\le M_n(B)\le C\min(B,nB^2).                 \tag{R1}
$$
进一步，对每个固定维度，
$$
 \frac n4\le\liminf_{B\downarrow0}\frac{M_n(B)}{B^2}
      \le\limsup_{B\downarrow0}\frac{M_n(B)}{B^2}
      \le\frac{n-1}{2}.                                        \tag{R2}
$$
二阶时两端都是 $1/2$。上界适用于任意 $k,d$，下界仅需一个正秩。第 02 至 04 节给出上界，第 05 至 08 节证明下界。这里比较两个全局最优值，没有断言单个给定矩阵的对角部分能保留这些数值。

本文把 $V/n$ 称为信号。它衡量归一化绝对迹离上限 1 有多近，不涉及物理测量噪声。