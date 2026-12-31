# 为什么不同方向的奇异向量也适用

## 1　从迹得到两条约束

设 $\rho>0$。写 $A=\sum_{i=1}^M x_i u_i v_i^*$，$M=\min(p,q)$，包含零奇异值。令 $b_i=|v_i^* BC u_i|$，$y_i=\sigma_i(BC)$，将 $d_i$ 在 $n$ 之后补零到 $M$。由三角不等式与柯西不等式，
$$
 \rho\le\sum_i x_i b_i,\qquad
 \sum_i x_i^2 b_i
 \le\left(\sum_i x_i^2\|B^*v_i\|^2\sum_i x_i^2\|Cu_i\|^2\right)^{1/2}=K .
                                                                    \tag{St2}
$$
将 $BC$ 展开为奇异向量之和并逐项取绝对值，得 $b_i\le\sum_j P_{ij}y_j$。$P_{ij}$ 是两个基变换系数绝对值的乘积。由柯西及正交性，$P$ 的行列和都不超过 1。因此 $b$ 的最大 $k$ 项之和不超过 $y$ 的前 $k$ 项之和。

## 2　带不同权重的比较

固定 $a\ge0$ 及正的非减块常数 $\beta_i$，超过 $n$ 后延用末值。置 $f_i(z)=z^2/(az+\beta_i)$。由导数 $f_i'(z)=z(az+2\beta_i)/(az+\beta_i)^2$ 可知，导数非负，随 $z$ 非减，随 $\beta_i$ 非增。于是
$$
 \sum_i f_i(b_i)\le\sum_i f_i(b_i^\downarrow)
                 \le\sum_i f_i(y_i)\le\sum_i f_i(d_i).           \tag{St3}
$$
第一步交换逆序项。第二步由凸性，左减右至多为 $\sum_i f_i'(b_i^\downarrow)(b_i^\downarrow-y_i)$，按前缀和展开即非正。第三步对平方变量用 Jensen 不等式，因为 $z/(a\sqrt z+\beta_i)$ 在非负轴上凹。

## 3　同时满足所有约束

由 (St2)、(St3) 和带权柯西，
$$
 aK+\sum_i\beta_i x_i^2\ge\frac{\rho^2}{\sum_i f_i(d_i)}
 =\min_{\sum s_i d_i=\rho}\sum_{i=1}^n(ad_i+\beta_i)s_i^2 .      \tag{St4}
$$
取 $s_i$ 正比于 $d_i/(ad_i+\beta_i)$ 达到等号，自动非负、非增且块内常数。考虑这些形状限制和迹等式下，所有逐项大于等于 $(\sum s_i^2d_i,(\sum_{i>m_j}s_i^2)_{j<b})$ 的向量构成的集合。它向上封闭，由凸性知它是凸集。它也是闭集，因为第一个尾和控制整个 $s$ 的平方和，可取收敛子列。

若 (St1) 不可行，严格分离给出一个非负权重组合，使原上界的加权和小于集合上的下确界。总平方和权重可加一个充分小的正数，严格间隔仍保留。累加各尾和权重恰得上述 $\beta_i$，与 (St4) 矛盾。