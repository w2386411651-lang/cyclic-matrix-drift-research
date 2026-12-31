# 不同幂次的尾和如何同时传回原矩阵

## 1　共同的非负数列

以下各章均固定一组实现 $V$ 的矩阵，使用 (H6) 中的 $z,a,c$。记有观测弧的简单圈总数为 $N$。固定 $0.9\le\lambda<1$。对单段圈，取 $\lambda_C=\lambda$，令 $A_C$ 为该段所测的全部秩，含 0。其余圈取 $\lambda_C=(1-\lambda)/N$，$A_C=\{0,\ldots,n-1\}$。考虑
$$
 \begin{gathered}
   W=\max\sum_{j=1}^n u_j,\qquad 0\le u_j\le1,\\
   \sum_{j>r}u_j^{q_C}\le\lambda_C\sum_{j>r}c_{C,j}^{q_C}
                  \quad(C,\ r\in A_C).
 \end{gathered}                                                  \tag{H15}
$$
可行集紧且凸，降序排列不会增加任何尾和，故存在非增最优解。关键是
$$
                              W\le D .                          \tag{H16}
$$

## 2　逐圈分配，再合并各段的平方预算

在每条观测段 $i$ 的第 $j$ 个位置先给平方权重 $u_j^2$。由单段圈约束，它在该行每个被测秩之后的和至多为实际相应平方尾和的 $\lambda$ 倍。

固定一个 $q_C<2$ 的圈，略去其下标，记 $p=p_C,\ q=q_C$。由全体尾约束，存在 $T_{jl}\ge0$，只在 $l\ge j$ 时非零，满足
$$
       \sum_j T_{jl}\le1,\qquad
       \lambda_C\sum_{l\ge j}T_{jl} c_{C,l}^q=u_j^q .           \tag{H17}
$$
从最后一行倒序处理，先分配靠后的位置。轮到 $j$ 时，已用掉的是 $\sum_{a>j}u_a^q$，按 $r=j-1$ 的约束，剩余量足够。零质量的列不用。

对每个 $i\in O_C$ 在第 $j$ 个位置额外给平方权重 $b_{ij,C}^2=\lambda_C\sum_{l\ge j} T_{jl}a_{il}^2$。各平方尾和至多使用该段实际相应尾和的 $\lambda_C$ 倍。又由 Hölder，
$$
  \left(\prod_{i\in O_C} b_{ij,C}^2\right)^{1/p}
     \ge\lambda_C\sum_l T_{jl}\left(\prod_{i\in O_C}a_{il}^2\right)^{1/p}
     =u_j^q .
$$
开 $q$ 次方即表明该圈在 (H5) 中给出的值至少为 $u_j$。

将初始和额外的平方权重相加后开平方。因为 $\lambda+\sum_{C:q_C<2}\lambda_C\le1$，各行被测位置的预算足够。每圈均已满足下限，再用 $u_j\le1$ 和 (H5)，逐列还原对角解，就得到 (H16)。