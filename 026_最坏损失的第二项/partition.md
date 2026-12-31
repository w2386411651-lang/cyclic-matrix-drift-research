# 把环切成可计算的连续短段

## 1　一个精确的区间递推

切去一段长 $g$、权重 $\sum a_i\le g/k$ 的弧，存在性来自平均。在该弧不保留任何量。其余排成线，任一缺口与这条线相交至多一段。对线上的连续段 $I$ 令 $D(I)=\min_p d_p(I)$。它随包含单调不减，且 $D(I)\le\sum_{i\in I}a_i$。取 $F_0=0$，递推
$$
 F_j=\min_{\max(0,j-g)\le i<j}\{F_i+D([i+1,j])\},\qquad F=F_{k-g}.
                                                                    \tag{R5}
$$
截去最优分割的最后一步可见 $F_j$ 非减。相邻差 $u_j=F_j-F_{j-1}$ 非负、至多 $a_j$，在每个长至多 $g$ 的段内和不超过 $D(I)$。反向，任何满足这些条件的分配，其总量至多为最优分割的费用 $F$。

把 $(1-Ch)u_j$ 放倒数第二轴，先在总量 $\mu/2$ 处截断，末轴仍取足 $v_n$。由 (R3)、(R4)，截断最终不触发，且
$$
       F=O(\epsilon),\qquad Q\ge F/\epsilon-\delta/\epsilon+o(1).
                                                                    \tag{R6}
$$

## 2　分割揭示了哪些方向

令 $S=\mu I+\epsilon H$，$d_0=\delta/\epsilon$，$H$ 的最小特征值为 $-d_0$。对每个最优分割段 $I$，取达到 $D(I)$ 的起点 $p$，再取 $B_p-Z_I^p$ 的最小单位特征向量 $u$。有精确等式
$$
 D(I)=\operatorname{tr}[(I_n-uu^*)Z_I^p]+u^*B_pu-\lambda_{\min}(B_p).
                                                                    \tag{R7}
$$
两项均非负。记 $\alpha_I=n\sum_{i\in I}a_i$，$s_I=u^*Hu$。由 (R6)、(R7)，各段在相应方向之外的总迹为 $O(\epsilon+h)$。故每个质量有正极限的段都渐近秩一，并且 $\alpha_I\le1+o(1)$，因为 $X_I\preceq S$。