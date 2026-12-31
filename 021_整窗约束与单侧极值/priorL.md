# 附录 L　单表恒等式和局部正性

这一节给出积分不等式的推导，正性范围按修订稿第 18 节。本附录单表斜率 V 在行末之后取零，沿用修订稿第 16 节的 B、H、Z。取 p(s)=(1+B(s))/s，以 Z(s(t))=X∗−t 定义反函数，记 c=s(r)。(L7) 指 Z 对 s 的导数等于负的 (p−V) 平方，而 p 的导数等于 −(p−V)/s。函数 y 为 s(t) 的倒数。Q 指能量差扣除加权余量积分后的差。(L11) 在本稿的使用形式就是附录 B 的 (B5)，Δ 表示 2r log r 减去当前单表目标，P* 表示在门槛 X∗−t 下可用的整行长度，(L12) 是修订稿第 18 节得到的曲线与导数平方界。

## 05　每张表的差额如何分解
### 1　起点、终点与中间段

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

### 2　把余下的问题换成一个微分方程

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

## 06　一个带初值的积分不等式
### 1　消去反函数的倒数

设 $\alpha\ge1/2$。令 $w=v/\alpha,\ S=u/\alpha^2$，定义
$$
 Kf(z)=\int_0^z e^{s-z}f(s)\,ds,\qquad
 S=1+K(w^2-1)=e^{-z}+K(w^2).
$$
以 $\delta=w-1$ 记偏差。由柯西不等式，
$$
  (S-1)^2\le K(\delta^2)K((w+1)^2)
                        \le K(\delta^2)e^z S .
$$
最后一步用 $K((w+1)^2)\le(\sqrt{S-e^{-z}}+\sqrt{1-e^{-z}})^2$，再对两个分量作柯西估计。于是令 $k=e^{z-L}$ 后，交换积分顺序得
$$
 \int_0^L (S-1)^2/S\,dz\le\int_0^L e^z(L-z)\delta^2\,dz,\qquad
 \int_0^L Kf\,dz=\int_0^L(1-k)f\,dz .
$$

### 2　配成两个非负量

用 $(u-1)(1-\alpha^2/u)=(\alpha^2-1)(S-1)+(S-1)^2/S$，将 $S-1=K(2\delta+\delta^2)$ 代入。逐项合并得到
$$
 \begin{aligned}
 R\ge{}&\int_0^L\{\alpha-1+[(\alpha+1)k-1]\delta\}^2\,dz\\
 &+\int_0^L k(1-k)\left[(\alpha+1)^2-r\frac{\log(1/k)}{1-k}\right]
                        \delta^2\,dz .
 \end{aligned}                                                       \tag{L10}
$$
正性和稳定性见修订稿第 18 节。


## 10　两种离散损失必须相加
### 1　合并所有表的节点

取 $1\le b<r$，$L_b=\log(r/b)\ge L/2$。把 (L11) 中的积分限制在 $[b,r]$，记为 $\mathcal A_b$。按中间量 $\sum P_i^*(t)$ 分成两项。令 $n$ 是各表处在 $(b,r)$ 内的不同跳点合并后分出的区间数，$M$ 为各表单独分出的区间数之和。故 $n\le G$、$M\le G+m-1$。跳点按 $t=X_*-Z$ 标记。

在每个合并区间 $(A,B)$ 上，阶梯总长恒定，至少为 $m(B+X-X_*)$。记 $h=\log(B/A)$，则
$$
 \int_A^B\frac{\sum P_i^*-m(t+X-X_*)}{t^2}\,dt
       \ge m(e^h-1-h)\ge m h^2/2 .
$$
相加后第一项不小于 $m L_b^2/(2n)$。

### 2　每张表还损失了未满一格的部分

对单表的一个无跳点区间 $(A,B)$，$P_i^*(t)\le s_i(A)$。故第二项在该区间至少为
$$
 \begin{aligned}
 \int_A^B(s_i(t)-s_i(A))\,dt/t^2
   &=\int_A^B (1/t-1/B)s_i'(t)\,dt\\
   &=\int_{\log A}^{\log B}(1-e^{z-\log B})g_i(z)^2\,dz ,
 \end{aligned}
$$
其中 $g_i(z)=\sqrt{s_i'(e^z)}$。将 $g_i^2$ 换成 1 时得到 $h-1+e^{-h}$。若要计算与 $G^{-1}$ 同阶的误差，就不能舍弃这一项。

令 $Q=\sum Q_i$，记这 $M$ 个区间的对数长度为 $h_j$。由 (L12) 有 $\sum_i\int(g_i-1)^2\le C Q$。下一节用这条界在扣除误差后保留首项系数。

## 11　首项系数为何不能更小
### 1　保留误差所需的成本

先考虑 $\Delta=O(G^{-1})$ 的序列，第 12 至 14 节将给出这样的构造。由 $g^2\ge 1/2-(g-1)^2$、$h-1+e^{-h}\ge c_0 h^2$ 及 (L11)，有
$$
        \sum_{j=1}^M h_j^2=O(G^{-1}),\qquad M\ge c_1G .
$$
这里及下文对 $L_b\ge L/2$ 一致。再用 $g^2\ge1+2(g-1)$ 和 $1-e^{z-\log B}\le\log B-z$。由柯西不等式，第二项至少为
$$
       \frac12\sum h_j^2-\frac16\sum h_j^3
                            -C\sqrt{Q\sum h_j^3}.
$$
将最后项用 $Q/(2r)+C'\sum h_j^3$ 控制。写 $\bar h=mL_b/M$，则
$$
 \sum h_j^3\le2\bar h^2\sum h_j+
                     2(\max h_j)\sum(h_j-\bar h)^2 .
$$
因 $\max h_j\to0$，第二项可由平方和中的离均差吸收，第一项为 $O(G^{-2})$。

### 2　可在区间内再次使用的下界

连同第 10 节第一项，
$$
 Q+r\mathcal A_b\ge\frac Q2+
       \frac{rmL_b^2}{2n}+\frac{rm^2L_b^2}{2M}-O(G^{-2}).            \tag{L13}
$$
取 $b=1$，用 (L11) 及区间计数，
$$
               \Delta\ge\frac{r(m+1)L^2}{2G}-O(G^{-2}).
$$
