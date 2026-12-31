# 先选一个总量圈和一个正秩圈

## 1　可以直接结束的条件

由 (G10)，有 $\log(n/F)\le B-x/2$。若某个实际被测正秩 $m$ 满足
$$
 \frac{1}{A^6x}\le\frac mF\le\epsilon P^{-2},\quad
 N=\lceil P^2 m\rceil,\qquad
 \log(2K(N)/m)\le X/A^7,                                      \tag{P7}
$$
就用它和一条不相交的总量补路组成两个单段圈。因 $N\le2\epsilon F$，费用 (G4) 至多 $\log(n/F)+J+32k^2x/A^7<B$，分数至少为 $P$，与 $\Gamma<P$ 矛盾。

## 2　第一种情形

设 $X\le A^{23}L$。取 $v=-L-\log(1+L)$，有 $xh_v\le A^{23}\epsilon\le A^{-6}$。若 $q_v<2$，则 $q_v\le2-2/k$，故 $D_v\le\epsilon(1+L)e^{-2L/k}\le k\epsilon$，违反 (G12)。故 $C_v$ 是单段圈。若它与 $C_{-L}$ 相交，(G13) 取 $a=v,c=-L,T=0$ 时右边至多
$$
    k^2\big(3A^{-6}+(1+4L)\epsilon/P^2+4\epsilon\big)<1 .
$$
所以两圈不交，选它们使用总量和正秩 $u$，共同指数为 2。

## 3　第二种情形

设 $X>A^{23}L$。此时 $J\le X/A^{20}$，用 $J=8\log A+2L+\log X$ 及 $\log X\le\sqrt X$ 即知。若 $G\le X/A^8$，则取 $m=u$ 满足 (P7)，因 $\log(2K(N)/u)\le J+G$。否则 $G>A^{12}J$。若 $u_*\ge\lceil P^2u\rceil$，再用 $K(\lceil P^2u\rceil)\le u_*<F$ 即可。余下有 $h_*<2\epsilon$。

取星号圈的指数 $q$，置 $r=q/(q-1),\ a_0=-(r-1)L$。由 $b_{a_0}=\epsilon P^{-r}$ 及 $xh_{a_0}\le\epsilon X<G/A^6$，(P6) 使 $C_{a_0}$ 与星号圈不交，故同型。于是 $D_{a_0}=\epsilon$，令 $H=h_{a_0}$，由 (G12) 有 $xH>1/3$。

取 $v=-\lceil8\log(1/H)\rceil$，则 $b_v\le H^5,\ |v|\le9J$。若 $xh_v\ge A^{-6}$，取 $m=u_v$，因 $\lceil P^2m\rceil\le FH$，仍有 (P7)。否则 $C_v$ 与 $C_{a_0}$ 不交，在 (G13) 取 $T=0$，用 $(1+2|v|)H\le20\sqrt H$ 即得。取 $C_v$ 作总量圈。