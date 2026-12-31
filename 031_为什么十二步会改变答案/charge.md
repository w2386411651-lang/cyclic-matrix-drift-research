# 每次增加测量秩时需要多少预算

## 1　统一两种情形

取上章最后选定的两圈 $C_v,C_{a_0}$，共同指数为 $q$，$r=q/(q-1),\ a_0=-(r-1)L$。置
$$
 m_1=u_{a_0},\quad Y=x/P^r,\quad N=\lceil P^r m_1\rceil .
$$
有 $1/(3x)<m_1/F<\epsilon P^{-r}$，故 $Y>A^{47}$，$N\le2\epsilon F$。将以 $m_1$ 为第一正秩，选取分数至少为 $P$ 的组合。若 $Y>A^{23}L$，则 $J=8\log A+rL+\log Y\le Y/A^{20}$。此时不加中间秩，直接转下一章。

## 2　多条同型圈

以下 $Y\le A^{23}L$，所以 $J\le AL$ 且 $L>A^{24}$。从主稿第 07 章第一类平移中，取 $a_j=a_0+j$，其中 $0\le j\le\nu L$ 为整数。则
$$
 b_{a_j}=\epsilon P^{-r} e^{(1+\nu)j}\le\epsilon/P .
$$
若 $r>2$，必属上章第二种情形，且 $r-2\ge2/k>(1+\nu)\nu$。因此 $xh_{a_j}\le\epsilon X<G/A^6$，由 (P6) 得 $q_{a_j}=q$。若 $r=2$，只用 $q_{a_j}\le2$ 即可。两者都有
$$
 D_{a_j}\le\epsilon e^{-(q_{a_j}-1-\nu)j}.
$$
各圈均与 $C_v$ 不交，否则 (G13) 取 $a=v,c=a_j,T=0$，右边至多 $k^2(3A^{-6}+(1+18J)\epsilon/P+4\epsilon)<1$。所以它们均与总量圈同型。

## 3　只在下标足够大时增加一项

写 $H_j=h_{a_j}$。在 (G12)、(G13) 取 $T=\nu j/4$，得到
$$
 \begin{aligned}
 xH_j&\ge(1+j)/A^6,\\
 i<j,\ C_{a_i}\cap C_{a_j}\ne\varnothing
     &\Longrightarrow xH_i\ge(1+j)/A^6 .
 \end{aligned}                                                   \tag{P8}
$$
左端 $1+2T\ge(1+j)/A$。若结论失败，右端至多 $k^2(4(1+j)/A^6+(1+4J)\epsilon/P+4\epsilon)$，严格小于左端。

当前末秩为 $m=u_{a_i}$ 时，考察 $j=\lceil2A^6xm/F\rceil>i$。若 $j>\nu L$ 就停。否则由 (P8)，新秩超过 $m$ 且新圈与所有已选圈不交。若新秩不小于 $N$ 就停，否则追加此秩。至多使用 $k$ 个圈。