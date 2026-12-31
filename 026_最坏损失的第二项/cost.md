# 换起点的误差随谱变平而减小

## 1　前稿的约化

取达到 $T=V$ 的矩阵。用 U 第 02 节和 J 第 02 节的约化，压缩到 $n$ 维，保留全迹且各窗口奇异值逐项不增。调相后全迹为正实数。从全圈乘积 Frobenius 范数最小的起点 0 作极分解，各步为 $e^{-hX_i}$，末步再右乘酉矩阵 $U$，其中
$$
 X_i\succeq0,\quad a_i=\operatorname{tr}X_i,\quad S=\sum X_i,\quad
 \operatorname{tr}S=1,\quad h\le\xi+O(\xi^2),\quad \|U-I\|_F=O(h).
$$
若 $h=0$ 则无差距。记 $\lambda$ 为 $S$ 的降序谱，$\delta=\mu-\lambda_n$，故 $\|S-\mu I\|\le(n-1)\delta$。写 $Q_p$ 为从 $p$ 开始的全圈乘积，$B_p=(I-Q_pQ_p^*)/(2h)=S+O(h)$，$b^p$ 为其降序谱。对各阶前缀和取所有起点的最大值，再作最小凹上包，以 $v$ 表示相邻差。于是 $\sum v_j=\operatorname{tr}B_0\le1$，$v=\lambda+O(h)$。记 $\psi(x)=\sqrt{1-2hx}$，$E(v)=\sum\psi(v_j)$。

## 2　需要比四次项更小的误差

令 $K_0=(Q_0-Q_0^*)/2$。极分解给 $\|Q_0\|_*-T\ge c\|K_0\|_F^2$，其中 $c>0$，因为正因子最小特征值趋于 1，酉因子距单位阵的范数控制 $\|K_0\|_F$。星号范数表示核范数。取 0 到 $p$ 前的乘积 $R=I-hC+O(h^2)$，$C$ 厄米。则
$$
 Q_p-Q_0=R^{-1}[Q_0,R]=h^2[S,C]+O(h^3+h\|K_0\|_F).
$$
首项反厄米，大小 $O(h^2\delta)$。进一步，$Q_0$ 的厄米部扣除 $I-hS$ 后为 $H=O(h^2)$，$[H,-hC]$ 也反厄米。这里用了 $U-I$ 的厄米部为 $-(U-I)(U-I)^*/2$。