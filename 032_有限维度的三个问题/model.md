# 有限信号下，简化会漏掉多少

## 1　比较两种最优值

一圈有 $k$ 个实或复矩阵 $A_i$，尺寸为 $n_i\times n_{i+1}$，$n=\min_i n_i$。下标从 0 起，按模 $k$ 计算。每一步的算子范数不超过 1。取 $d<k,\ 2d\ge k+2$。每个起点 $i$ 都给出一组整数 $0\in I_i\subseteq\{0,\ldots,n-1\}$，并限制
$$
 P_i=A_i\cdots A_{i+d-1},\quad
 e_m(P_i)^2=\sum_{j>m}\sigma_j(P_i)^2\le B_{im}
                       \qquad(m\in I_i).                       \tag{F1}
$$
奇异值按降序排列。$e_0$ 是 Frobenius 范数，$e_m$ 是压缩到秩至多 $m$ 的最小 Frobenius 误差。至少有一个正秩被测。记 $T_i=A_i\cdots A_{i+k-1}$。定义
$$
 V=\max |\operatorname{tr}T_0|,\qquad D=\max_{\text{非负矩形对角因子}}|\operatorname{tr}T_0|,
 \qquad R=V/D .
$$
给定 $B\ge0$，只考虑 $V/n\ge e^{-B}$。这保证总量上限为正，故 $D>0$。固定尺寸和各 $I_i$，记改变非负预算 $B_{im}$ 后 $R$ 的上确界为 $\mathcal M$。$B$ 与各 $B_{im}$ 是不同的量。对数均取自然底。

## 2　两条直接可用的上界

记被测的最小正秩为 $m$。在任意秩表下有 $R\le\sqrt{n/m}$。若全部正秩都等于 $m$，还有第 03 章给出的信号限制。若 $R\ge2.8$，令 $a=\max(3.513,R-1/R)$，则
$$
             B\ge(R^2-1)(1+\log a)-Ra.                         \tag{F2}
$$

为说明维度上界，令各段总范数上限为 $F_i=\sqrt{B_{i0}}$。若有 $F_i<\sqrt m$，前稿 (H12) 的证明只用前 $m$ 个对角坐标，故仍有 $\sum z_j^q\le m(D/m)^q$，其中 $z_j$ 为整圈特征值模，$1<q\le2$。由 Hölder 即得。

否则令 $\tau=\min(n,\min_{i,r}(r+B_{ir}))\ge m$。各因子前 $\lfloor\tau\rfloor$ 项取 1，下一项若存在取小数部分的 $1/(2d)$ 次幂，其余取零。各段的平方尾和为 $(\tau-r)_+$，且 $D\ge\tau$。某一段前 $n$ 个奇异值的平方和至多为 $\tau$，故 $V\le\sqrt{n\tau}$。这里及下文的 H 编号对应随附前稿《压缩秩的位置如何改变最坏误差》。