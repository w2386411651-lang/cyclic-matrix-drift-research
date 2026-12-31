# 两个坐标分担所有局部限制

## 1　把一段乘积的亏损分配到各步

对任一观测段 $P$，将其中可能遇到的 $U$ 移到最右端。部分 $H_i$ 因而换为 $UH_iU^*$。记换后的和为 $S$，原和为 $S_0$，$s=\operatorname{tr}S=\sum_{i\in P}h_i$。有 $\|S-S_0\|_F\le2zs$，因而 $|\operatorname{tr}(S^2-S_0^2)|\le4zs^2$。

令 $f(P)=n-1+e^{-2s}-\|P\|_F^2$。展开 $PP^*$ 与标量指数，二者的一次项均为 $-2s$，二次项分别为 $2\operatorname{tr}S^2$ 与 $2s^2$。两份余项和不超过 $4s^3$。令
$$
 C_i=h_i h-\operatorname{tr}(H_i H_*),\qquad
 p_i=C_i+(8h+6z)h h_i .
$$
由 $\operatorname{tr}(H_iH_j)\le h_i h_j$，每个 $C_i\ge0$，且 $s^2-\operatorname{tr}S_0^2\le\sum_{i\in P}C_i$。写 $p=\sum_{i\in P}p_i$。可得
$$
 \begin{aligned}
 f(P)&\le2\sum_{i\in P} C_i+8zs^2+4s^3\\
     &\le 2p-2p^2\le 1-e^{-2p}.                                \tag{R3}
 \end{aligned}
$$
第二步用 $p\le3hs$，故 $2p^2\le18h^2s^2$，再用 $s\le h\le1/31$。

## 2　同一套对角因子适用于所有段

第 $i$ 步取 $n-2$ 个 1 及 $e^{-p_i},e^{-h_i}$。由 (R3) 得该段总平方范数不超过原值。对 $1\le j\le n-2$，新段的平方尾和恰等于新总量减 $j$，原段因是收缩，尾和至少为原总量减 $j$。对 $j=n-1$，新段最小奇异值至多 $e^{-s}=|\det P|\le\sigma_n(P)$。更高秩的尾和为零。

因此所有测量同时满足，并有
$$
             D\ge n-2+e^{-h}+\exp\left(-\sum_i p_i\right).
$$
当 $n=2$ 时没有恒为 1 的坐标。上面的 $p_i$ 可大于 $h_i$，证明不依赖两坐标的排序。