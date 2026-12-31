# 在同一类型中逐步追加测量秩

## 1　共同的初值

两个未结束的分支均已选总量圈 $C_v$ 和首个正秩圈 $C_{a_0}$，公共指数 $q$。统一记
$$
 \begin{gathered}
 r=q/(q-1),\quad a_0=-(r-1)L,\quad m_1=u_{a_0},\\
 Y=x/P^r\to\infty,\quad N=\lceil P^r m_1\rceil=o(F),
 \quad F/m_1=O(x).
 \end{gathered}
$$
这给出所需分数。$\log(F/N)=O(\log x)=o(x)$。若 $Y/L\to\infty$，已有 $P^r\log(F/m_1)=o(x)$，不必追加中间项，转第 11 章。以下设 $Y=O(L)$，所以 $\log x=O(L)$。

## 2　可用的一系列同型圈

使用第一类平移 $a_j=a_0+j,\ 0\le j\le\nu L$，取整数 $j$。有 $b_{a_j}=\epsilon P^{-r}e^{(1+\nu)j}$。在 $X=O(L)$ 分支，即使尚未知 $q_{a_j}$，也有 $D_{a_j}\le\epsilon e^{-(q_{a_j}-1-\nu)j}$，因为 $a_0=-L$。由 (G13) 在 $T=0$ 处排除与 $C_v$ 相交，故指数为 2。

另一分支中因 $X/L\to\infty$ 而 $Y=O(L)$，必有 $r>2$，且 $r-2\ge2/k$。由 $G/X$ 有正下界及 $(1+\nu)\nu<2/k$，所有 $a_j$ 均满足 (G15)，故 $q_{a_j}=q$。两分支现在均有 $D_{a_j}=\epsilon e^{-(q-1-\nu)j}$，且 $|v|=O(L)$，所以同样由 (G13) 排除与 $C_v$ 相交。

## 3　强制秩增加

简写 $H_j=h_{a_j}$。取 $T=\nu j/4$。由 (G12)、(G13)，存在固定 $c>0$ 使
$$
 xH_j\ge c(1+j),\qquad
 C_{a_i}\cap C_{a_j}\ne\varnothing,\ i<j
                  \ \Longrightarrow\ xH_i\ge c(1+j).            \tag{G17}
$$
因为指数尾项为 $O(\epsilon)$，而所有 $b_{a_i}$ 乘以 $1+L$ 后仍一致趋零。若刚选到 $m=u_{a_i}$，令下一下标 $j=\lceil2xm/(cF)\rceil>i$。若 $j\le\nu L$，则其秩严格超过 $m$，且与先前所有选中圈不交。若秩小于 $N$ 就追加并重复，否则停止。若 $j>\nu L$ 也停止。最多选 $k$ 个圈。