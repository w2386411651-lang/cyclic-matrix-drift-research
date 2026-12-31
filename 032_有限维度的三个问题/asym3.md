# 另一处必须有很小的压缩误差

## 1　把剩余预算分给后面的坐标

记给出 $D_1$ 的单段圈为 $C_1$。取 $\alpha=1/R$，令
$$
 b_i'=\frac{\min(\sqrt\alpha F_i,E_i)}{\sqrt{n-m}},\qquad
 D_2=(n-m)P(b'),\qquad \eta=1-a+\alpha .
$$
前 $m$ 个坐标用权重 $\sqrt{1-\alpha}F_i/\sqrt m$，其余用 $b_i'$。总量和尾部预算都满足。因 (H5) 中每个有观测弧的圈齐次次数为 $2/q_C\le2$，前组贡献至少为 $(1-\alpha)D_1$。因此
$$
 D_2\le D-(1-\alpha)D_1\le\eta D,\qquad \eta=O(l/L).
$$

## 2　为什么不能由相交的圈给出

令 $C_2$ 为给出 $D_2$ 的圈。由 $n\ge mR^2$ 及 $D\le m/(R-1)$，它不能是纯单步圈。用 $c_{1,j},c_{2,j}$ 表示两圈的 (H6) 谱序列。若两圈相交，由 (H21) 的对数前缀比较转成一次幂和比较，得到
$$
 V\le k^2\sum_j\min(c_{1,j},c_{2,j})
     \le k^2\big(D_1+\alpha^{-1/q_{C_2}}D_2\big).
$$
前 $m$ 项用 $C_1$ 对应段的总范数和柯西不等式。其余项用 $C_2$，因为每段实际的秩 $m$ 后平方和至多为 $(n-m)(b_i')^2/\alpha$，故用 Hölder 即得。所有 $q_C\ge2d/k>1$，右端为 $o(RD)$，矛盾。

避开 $C_1$ 的顶点后只剩连续的 $d-1$ 个顶点，单步向右一步，观测弧向左 $k-d$ 步。闭合迫使 $q_{C_2}=2$，故 $C_2$ 也是单段圈。若其起点 $i$ 用到 $\sqrt\alpha F_i$，则 $D_2\ge\sqrt{\alpha(n-m)/m}\,D_1$，矛盾。因此
$$
 E_i=D_2/\sqrt{n-m}\le(1+o(1))\eta u\sqrt m/a .
$$
最后一步用了 $N=m(R/a)^2\le n$ 和 $D=uN/R$。
