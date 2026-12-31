# 每张表的差额如何分解

## 1　起点、终点与中间段

在 $s_0=s(1)$ 处，由均方不小于平均的平方，
$$
 2p(s_0)=X_*-1+y(1)+\sigma,\quad
 \sigma=\int_0^{s_0}(V-\bar V)^2,\qquad \bar V=B(s_0)/s_0 .
$$
由 (L7) 及换元，存在 $N\ge0$ 使
$$
 p(c)=p(s_0)-\int_1^r\sqrt{-y'(t)}\,dt+N .
$$
这里 $N$ 是 $p$ 增加的各段增量之和的两倍。记 $E_o=E-H(c)$。由 $H(c)=cp(c)^2-X_*+r$，取
$$
 J=\int_1^r\{y-1/t-t(\sqrt{-y'}-1/t)^2\}\,dt .
$$
分部积分得 $J=r/c-y(1)+2\int_1^r\sqrt{-y'}-2L$。代回并展开平方，得到精确等式
$$
 E-E_*=E_o+c[(p(c)-1)^2+\sigma+2N-J].                              \tag{L8}
$$

## 2　把余下的问题换成一个微分方程

置 $z=\log(r/t)\in[0,L]$，$u(z)=t y(t)$，$v(z)=t\sqrt{-y'(t)}$，$\alpha=\sqrt{r/c}$。则
$$
 u'=v^2-u,\quad u(0)=\alpha^2,\quad
 J=\int_0^L(u-1-(v-1)^2)\,dz .
$$
记
$$
 R=\int_0^L[(v-1)^2-(u-1)(1-\alpha^2/u)]\,dz .
$$
由此 $-cJ=r\int_1^r(s-t)\,dt/t^2+cR$。所以 (L6) 两边之差恰为
$$
              Q=E_o+c[(p(c)-1)^2+\sigma+2N+R].                    \tag{L9}
$$
只需证明 $R\ge0$。下一节先处理 $\alpha\ge1/2$，再单独控制更长的表。