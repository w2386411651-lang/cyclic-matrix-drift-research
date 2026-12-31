# 分表减少了可用的对数总量

## 1　与单表对照

临时令 $p_i=(P_{c_i}/P)\log(U_i/U'_i)$，仍取 $p_{k+1}=\log(r/P)$，并按 (F1) 定义 $x_i$。由 $1-e^{-v}$ 的凹性和 $P_{c_i}\le P$，得 $\lambda_i h_i\le P x_i$。同表内求和可得
$$
 \sum_i p_i=\log r-T/P,\qquad T=P\log P-\sum_c P_c\log P_c .
$$
合并两组权重总量 $v,w$，其对 $T$ 的贡献为
$$
 \int_0^v\int_0^w\frac{dy\,dx}{1+x+y}
 \ge\frac{vw}{1+(v+w)/2}\ge\frac35 vw .
$$
第一步是凸函数的均值不等式，第二步用 $v+w\le4/3$。逐组并入即 $T\ge3W/5$。

## 2　单表最优点的切平面

在非负正交域定义
$$
 {\cal L}(p)=\sum_{i=1}^k(a_i+b_i)(1-e^{-p_i})
       +br(1-e^{-p_{k+1}})-(M_k/r)e^{p_{k+1}} .
$$
该函数凹，在 $p^*$ 的值为零。由 (F6)，每个方向的坐标偏导都等于 $\kappa$。故 $P{\cal L}(p)\le-\kappa T$。换言之，(F9) 第一行至多为
$$
 M_k-\kappa T\le M_k-C\sum_{j=1}^k\lambda_j u_j,\qquad
 C=3\kappa/5 .                                                       \tag{F10}
$$
如果换表带来的第二行增益能用这些扣减和 $R_i$ 覆盖，就能排除分表。困难出现在最靠近末端的几条边，此处 $b_j$ 可以大于 $C$。
