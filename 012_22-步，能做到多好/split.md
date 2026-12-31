# 对所有分表同时有效的比较

## 1　衡量拆分的影响

设 $z_i=y_i/X$，$B=\sum_i\Delta_i/z_i$。令 $P(t)$ 和 $S(t)$ 分别为 $y_i\le t$ 和 $y_i>t$ 的乘子之和。由 $P/(1+S)=p_i-1$ 在 $[y_i,y_{i+1})$ 成立，且末点后为 $\beta-1$，有
$$
 T(\lambda)=\int_0^\infty\left(P+\frac{P^2}{1+S}\right)\frac{dt}{t^2}
           =\frac{\beta B}{X}.
$$
按表名分组，用下标 $a$ 表示相应乘子和或仅保留该组的向量。直接展开，$T(\lambda)-\sum_a T(\lambda_a)$ 等于
$$
 \int_0^\infty\sum_{a\ne b}
 \frac{P_aP_b-P_a^2 S_b/(1+S_a)}{1+S}\,\frac{dt}{t^2}.
$$

## 2　给每一对异组端点计数

正项只计 $t\ge X$。对 $i<j$ 且表名不同的点，得到 $2\lambda_i\lambda_j/X$。负项用 $P_a^2/(1+S_a)\le P_a P$ 放大绝对值。该对只会在 $y_i\le t<y_j$ 出现一次，所乘积分至多为
$$
 \int_0^X\frac P{1+S}\frac{dt}{t^2}=\frac{B-\beta+1}{X}.
$$
故
$$
 T(\lambda)-\sum_a T(\lambda_a)\ \ge\
 \frac{\beta+1-B}{X}\sum_{\substack{i<j\\a_i\ne a_j}}\lambda_i\lambda_j . \tag{M6}
$$
当 $B<\beta+1$ 且有两组获得正权重时，合并后的对偶值严格更大。
