# 先收尾的一侧未必排在最后

若第 06 节没有选出 $j$，以上排列已付清 $[1,t]$ 的成本。加一张零斜率表从 $t$ 起收尾即可。以下假定有 $j$。它一定排在右组，后面的侧全为晚侧。

## 1　把此前空隙折算到新起点

记 $\alpha=\log a_j$，$x$ 为 $j$ 分到的新块起点的对数，故 $x\ge\alpha$。设 $\rho=\log S-x-\ell_j$，则 $j$ 原来的空隙总长至多为 $d=x-\alpha+\rho$。因为 $p>\sqrt3$，有 $t<X=3p-1/p<p^3$，故
$$
 d\le\log(t/p)<2\log p\le2\alpha.
$$
由 $D'(\alpha)\ge\omega'(d)$ 及导数单调性可得
$$
 D(x)-D(\alpha)\ge\omega(d)-\omega(\rho).
$$
所以 (R7) 及 $\delta_j(S)=0$ 给出
$$
 m_j(S)\ge P_0=P(S)-D(x)-\omega(\rho),\quad
 E_j+X\ge S G(P_0).                                               \tag{R15}
$$
后一式在 $P_0\le1$ 时直接成立。若 $P_0>1$，由持续覆盖和 (R6) 在 $S e^{P_0-1}$ 处有 $M\ge1$，再用 (R8)。

## 2　该侧单独能付多少

置 $q=e^{\rho/2}$，$Y=S/q^2$，$U=P(Y)-D(x)$。此时 $P_0=U-q+1/q$，故
$$
 S F(P_0)\ge Y F(U)\ge C(e^x,Y)+X .                              \tag{R16}
$$
若 $j$ 排在最后，$\rho=0$，则 (R15) 和 (R5) 给出 $E_j\ge B(e^x)$。否则 (R16) 至少能付清 $j$ 自己的连续块。下一节处理剩余成本。
