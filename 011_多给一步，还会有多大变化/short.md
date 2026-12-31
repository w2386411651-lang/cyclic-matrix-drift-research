# 怎样证明最初四百多项的符号

## 1　给最优值加可验证的上下界

先取一个候选 $X,q$，向上选 $t$，使 $u=t^2-q_k\in(0,c)$ 且 $g=X+a-2S-2t\le0$，其中 $a=A(q)/X<X$。下界为 $D_-=X(c-u)$。置 $z_i=\sqrt{q_i}$，$z_{k+1}=0$，$\lambda=t(1-a/X)$，写
$$
 \begin{aligned}
 b_i&=\mathbf 1_{i=k}+t(z_{i-1}+z_{i+1})/z_i-ta/(1-q_i),\\
 B&=\lambda X+c-u-tg+
       \sum_{i=2}^k\max\{-b_iq_i,b_i(1-q_i)\}.
 \end{aligned}
$$
则 $D_k\le B^2/(4\lambda)$。事实上，对另一可行点 $x,p,H=\sqrt{p_k+u'}$，由算术几何均值不等式，
$$
 2\sqrt{\lambda x(c-u')}\le
 \lambda x+c+p_k-H^2-t\left[x+A(p)/x-2S(p)-2H\right].
$$
右边凹，因 $A(p)/x$ 对数凸、几何平均凹。在候选点 $x,H$ 方向导数为零，$p_i$ 方向导数为 $b_i$。切平面上界即所求。

## 2　严格比较

用 $10^{-38}$ 网格存下 $X,q$，其余全用整数除法及整数平方根向外舍入。逐一包住 $C_2$ 至 $C_{403}$，并取 $C_1=0$。把相邻上下界反向相减得 $d_G$ 区间。对 $1\le G\le401$，逐项证得 $d_G>d_{G+1}>0$，以及 $A_{G+1}-A_G$ 在 $G<6$ 为正、$G\ge6$ 为负。候选的搜索精度无需作为假设。
