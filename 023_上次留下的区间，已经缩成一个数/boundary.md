# 近最优时起点的余量很小

## 1　从右边靠近起点

对每个 $G$ 取目标距 $D_G$ 不超过 $G^{-3}$ 的无常值行输入。设 $\beta=G^{-1/2}$。由 (L13)、(L16) 及 (L11) 有
$$
       Q=O(\beta^3),\qquad
       \int_1^{1+\beta}\frac{\sum s_i(t)-m(t+X-X_*)}{t^2}\,dt
                        =O(\beta^3).                               \tag{L17}
$$
第一式用 $b=1$。第二式用 $b=1+\beta$，因为 $L_b^2=L^2+O(\beta)$，从下界中减掉的部分至多 $O(\beta/G)$。

由非负性，存在 $t\in[1,1+\beta]$ 使被积函数不超过 $O(\beta^2)$。对每一侧，由 (L12) 和柯西不等式，
$$
 \int_1^{1+\beta}|s_i'(v)-1|\,dv
     \le C(\sqrt{\beta Q_i}+Q_i)=O(\beta^2).
$$
因此起点处的总余量 $\sum s_i(1)-m(1+X-X_*)$ 也是 $O(\beta^2)$。

## 2　从左边靠近起点

将反函数定义延伸到 $1-\beta\le t\le1$。固定一侧，记 $b_0=s_i(1)=1+O(\beta^{3/2})$，$b=s_i(t)$，$d=b_0-b$。若 $d\ge2\beta$，已有 $b\le b_0-(1-t)$。否则 $b$ 远离零。对前缀记 $\bar V_b$ 为均值，$\sigma_b=\int_0^b(V-\bar V_b)^2$。

有 $\sigma_b\le\sigma_{b_0}=O(\beta^3)$，因为前缀可以沿用原均值。又
$$
 b|\bar V_b-\bar V_{b_0}|
     =\left|\int_b^{b_0}(V-\bar V_{b_0})\right|
     \le\sqrt{d\,\sigma_{b_0}}=O(\beta^2).
$$
用 $Z(b)=1/b+2\bar V_b-\sigma_b$，相减得到
$1-t=Z(b)-Z(b_0)\le d+O(\beta^2)$。这也给出了起点左侧的控制。