# 连续长度与实际长度之差

## 1　逐表使用前稿 L 的恒等式

令 $T(s)=X_*-Z(s)$，则 $T'=(p-V)^2$。以 $s_i(t)$ 记第 $i$ 张表的反函数，在 $[1,r]$ 的固定小邻域都有定义。置 $\theta=X-X_*$，记 $S(t)=\overline{s(t)}-t-\theta$。由 (B3) 有
$$
     \overline{s(t)}\ge\overline{P(X_*-t)}\ge t+\theta .
$$
对单表用 $d=s(1),\ c=s(r)$。记 $\sigma$ 为 $V$ 在 $[0,d]$ 上减去该段均值后的平方积分，$N$ 为 $p$ 在 $[d,c]$ 上正变差的两倍。用 $z=\log(r/t)$ 置 $u=t/s(t),\ v=u\sqrt{s'(t)},\ \alpha^2=r/c$。有 $u'=v^2-u,\ u(0)=\alpha^2$，导数对 $z$ 取。记
$$
 \begin{aligned}
 R&=\int_0^L[(v-1)^2-(u-1)(1-\alpha^2/u)]\,dz,\\
 Q_i&=E-H(c)+c[(p(c)-1)^2+\sigma+2N+R].
 \end{aligned}
$$
由 (L8) 至 (L11)，$R\ge0$，并且
$$
 \Delta=2rL-D=\overline Q+r\int_1^r S(t)\frac{dt}{t^2}.             \tag{B5}
$$

## 2　取接近最优的表

以下取 $D_G-D=o(\epsilon^3)$。由 (L5)、(L12)、(L13) 在全区间的结论，
$$
 \Delta=rAL^2\epsilon^2+O(\epsilon^3),\qquad Q_i=O(\epsilon^3),
 \quad \sup_{[1,r]}|s_i-t|^2+\int_1^r(\sqrt{s_i'}-1)^2dt=O(\epsilon^3).
                                                                    \tag{B6}
$$
表数固定，所以平均代价的界适用于每张表。