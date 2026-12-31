# 一个额外尺度控制所有剩余坐标

## 1　单圈与相交圈

由 (G9)、(G11) 和 $\psi(v)\le2e^{qv}$ 对 $1<q\le2$ 成立，得到
$$
 1+2T\le (1+2x+2T)h_a+2e^{q_a T}D_a .                         \tag{G12}
$$
若 $C_a$ 与 $C_c$ 相交，则
$$
 \begin{aligned}
 1+2T\le k^2\big[ &(1+2x+2T)h_a+
       (1+2(T-a)_+)h_c\\
           &+2b_a+2e^{q_c T}D_c\big].                         \tag{G13}
 \end{aligned}
$$
前 $u_a$ 项用 $d_j\le1$。对 $u_a<j\le u_c$，利用 $\psi$ 的斜率不超过 2 及 $2(\log v)_+\le2v^{q_a}$，以 $1+2(T-a)_++2(e^{x+a}d_j)^{q_a}$ 为界。余下 $j>\max(u_a,u_c)$ 的项用后一圈的指数界。这里无须假定平移有序。

在第一类平移中先取 $a=-L$，记 $u=u_{-L}$。因 $D_{-L}\le\epsilon$，取 $T=0$ 得
$$
       \frac1{3x}<\frac uF<\frac{\epsilon}{P^2},\qquad
                   X=x/P^2\to\infty.                          \tag{G14}
$$
因此 $F\to\infty$，后文所用 $O(L+\log x)$ 大小的负平移都可用。

## 2　越过最后的空档

把 $K$ 的定义延拓到实数输入，置 $G=\log(K(F)/F)\ge0$。当 $G\to\infty$，取整数平移 $a_*=\lfloor G/4\rfloor$，简称星号圈。由 $b_*<e^G$，有 $u_*<K(F)$，所以 $u_*<F$，且
$$
          D_*\le\epsilon e^{-(q_*-1-\nu)a_*}/P .
$$
这里 $q_*$ 仅指星号圈的指数，至少为 $1+2/k$。若 $h_*=o(1)$，在 (G12) 取 $T=\nu a_*/4$，末项趋于零，故 $xh_*\gtrsim G$。对任一满足
$$
        |a|=o(G),\qquad b_a=O(1),\qquad xh_a=o(G)               \tag{G15}
$$
的圈，它与星号圈不交。否则 (G13) 取 $c=a_*$ 和同一 $T$，右端为 $o(G)$，左端与 $G$ 同阶。