# 先找一个正秩，再决定应使用哪种圈

## 1　怎样使选择足够便宜

由 (G10)，$\log(n/F)\le B-x/2$。以下只须构造分数至少为 $P$、费用至多 $\log(n/F)+o(x)$ 的选择。若某个被测秩 $m$ 满足 $xm/F$ 有正下界且 $P^2m=o(F)$，可试用单段圈和 $N=\lceil P^2m\rceil$。总量补路总能放下，因为 $k\ge2(g+1)$。若
$$
                P^2\log(2K(N)/m)=o(x),                         \tag{G16}
$$
则可直接完成，因 $\log(F/N)\le\log(O(x))=o(x)$。

## 2　若 $X=O(L)$

取 $v=-L-\log(1+L)$。有 $xh_v\le xb_v=o(1)$。若 $q_v<2$，则 $q_v\le2-2/k$，故 $D_v\le\epsilon(1+L)P^{-2/k}=o(1)$，违反 (G12)。所以 $C_v$ 是单段圈。它与 $C_{-L}$ 不交，否则 (G13) 取 $T=0$ 得矛盾。用 $C_v$ 选总量，以 $C_{-L}$ 选第一正秩，公共指数 $q=2$，转第 10 章。

## 3　若 $X/L\to\infty$

这时 $\log x=o(X)$。若 $G=o(X)$，取 $m=u$ 用 (G16)，因 $\log(K(N)/u)\le G+\log(3x)$。否则取子列使 $G/X$ 有正下界。若 $u_*\ge\lceil P^2u\rceil$，则 $K(\lceil P^2u\rceil)\le u_*<F$，同样结束。故余下 $h_*=o(1)$。

取星号圈指数为 $q$，置 $r=q/(q-1),\ a_0=-(r-1)L$。有 $b_{a_0}=\epsilon P^{-r}$，故满足 (G15)。于是 $C_{a_0}$ 与星号圈同型，$D_{a_0}=\epsilon$。写 $m_1=u_{a_0},\ H=m_1/F$。由 (G12)，$xH$ 有正下界且 $H=o(P^{-r})$。

为找总量圈，取整数 $v=-\lceil8\log(1/H)\rceil$，则 $b_v\le H^5$，$|v|=O(\log x)$。若 $xh_v$ 有正下界，取 $m=u_v$ 用 (G16)，因 $\lceil P^2u_v\rceil\le m_1$ 且 $\log(F/u_v)=O(\log x)$。否则 $xh_v=o(1)$，$C_v$ 与星号圈不交。它与 $C_{a_0}$ 也不交，因 $(1+|v|)H=o(1)$，应用 (G13) 即知。选它作总量圈。