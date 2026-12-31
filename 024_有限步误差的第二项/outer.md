# 外侧的能量怎样转成导数界

## 1　先看实际长度

固定一张表。在左端外侧写 $\zeta_1=V-\bar V_d$，其中 $\bar V_d$ 为 $[0,d]$ 上的平均斜率。在右端外侧写 $\zeta_r=V$。由 $Q_i$ 的非负分解，两侧各有 $\int\zeta_b^2\,ds=O(\epsilon^3)$。在端点外侧固定小邻域内，
$$
 D_0(s)=p(s)-V(s)=b/s-\zeta_b(s)+O(\epsilon^{3/2}).
$$
左侧把 $V$ 减去均值后的积分用柯西不等式控制。右侧用 $cp(c)=r+O(\epsilon^{3/2})$，再控制 $\int_c^sV$。

因 $T'=D_0^2$，距端点长度为 $l$ 时，$T$ 的变化量为
$$
 \left|\int_{s(b)}^s (b/v)^2\,dv\right|
      +O(\epsilon^{3/2}\sqrt l+\epsilon^3).
$$
先取 $l=3H\epsilon$，知外侧 $|t-b|\le H\epsilon$ 的原像 $I_b$ 长 $O_H(\epsilon)$。再用 $s(b)=b+O(\epsilon^{3/2})$，得其上 $T(s)-s=O_H(\epsilon^{3/2})$。

## 2　换元时保留绝对值

由严格下降表示，在外侧这段有
$$
 \begin{aligned}
 \int(\sqrt{s'}-t/b)^2dt
 &=\int_{I_b}(1-T|D_0|/b)^2ds\\
 &\le\int_{I_b}(1-TD_0/b)^2ds
 \le\int_{I_b}\zeta_b^2ds+O_H(\epsilon^{7/2}).                      \tag{B9}
 \end{aligned}
$$
最后一步用 $1-TD_0/b=(1+O_H(\epsilon))\zeta_b+O_H(\epsilon^{3/2})$。代回 (B8)，(B9) 最左边等于 $\epsilon^3\int_{-H}^0(h_{ib,G}-x/b)^2dx$，因此外侧也有平方积分界。