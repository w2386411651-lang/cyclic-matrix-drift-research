# 单表最优投入的分解

给一张表任意严格递增的端点 $r_j$，要求 $Z(r_j)\ge h_j$。在相邻端点间取均值，门槛不会变差。先不限制斜率的符号。由于 $Z$ 的二次部分是去均值平方积分的负值，各约束是凸约束。足够大的常斜率使全部约束严格成立。

成本严格凸，且随斜率向量的范数趋于无穷而发散，故有唯一最优解。以 $\lambda_j\ge0$ 为约束 $h_j-Z(r_j)\le0$ 的拉格朗日乘子。记 $m_j=m(r_j)$。一阶条件给出
$$
 (1+\sum_{i\ge j}\lambda_i)V_j=\sum_{i\ge j}\lambda_i m_i .
$$
令 $V_{k+1}=0,\ p_j=r_j(m_j-V_j)$，则 $p_1=1$。从相邻两式相减可得
$$
 \begin{aligned}
 u_j&=r_j(V_j-V_{j+1})=p_j\lambda_j/(1+\sum_{i>j}\lambda_i),\\
 p_{j+1}&=p_j+u_j\quad (p_{k+1}=1+\int V).
 \end{aligned}
$$
从左向右递推，$u_j\ge0$。故最优斜率自动非负、不增，且
$$
 V(t)=\sum_{r_j\ge t}\frac{u_j}{r_j},\quad
 p_j=1+\sum_{i<j}u_i,\quad
 \lambda_j=p_{k+1}(1/p_j-1/p_{j+1}). \tag{U3}
$$
每个 $u_j>0$ 的端点必有 $Z(r_j)=h_j$。反过来，任给非负 $u_j$，按 (U3) 构造斜率及乘子，自动满足一阶条件。这一反向用法使我们可以比较任意分表。