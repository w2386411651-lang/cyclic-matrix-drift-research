# 从谱矩确定起主导作用的总量约束

## 1　两种重复分配

记各段总范数上限为 $F_i$，秩误差上限为 $E_i$，未测时 $E_i=\infty$。用 (H5) 的单列函数 $P$。固定实现 $V$ 的矩阵，整圈特征值模降序补零至 $n$ 记为 $z_j$。

对 $b_i=\min(F_i/\sqrt n,E_i/\sqrt{n-m})$ 取最小圈，记其谱序列 (H6) 为 $s_j$。若为纯单步圈，则 $D=n$，无需讨论。各段秩 $m$ 后的平方尾和至多为 $nb_i^2$。由 Hölder 及 $q_C>1$，有 $\sum_{j>m}s_j\le nP(b)\le D$。由 (H11) 的幂和比较得 $V\le m+D$。

以下令 $R=V/D\to\infty$，$L=\log R,\ l=\log L$。只需考虑 $B\le R^2(L+2l)$。令 $D_1=mP(F/\sqrt m)$，$a=D_1/D$。前 $m$ 列重复分配可行，故 $D_1\le D\le m/(R-1)$。最小圈有观测弧，记其指数为 $q$。由 (H12) 的同一估计，$\sum z_j^q\le m(D_1/m)^q$。令
$$
 N=m(R/a)^{q/(q-1)},\quad u=V/N,\quad y_j=z_j/u .
$$
于是 $\sum y_j\ge N,\ \sum y_j^q\le N$，故 $n\ge N$。

## 2　对数比较

定义 $g(y)=Ry$ 当 $Ry\le1$，否则 $g(y)=1+\log(Ry)$。对充分大的 $R$ 有
$$
 G(y)=g(y)-(1+qL/(q-1))y+Ly^q/(q-1)\ge0 .
$$
在前一段由 $R\ge1+qL/(q-1)$ 即得。在后一段 $yG'(y)=1-(1+qL/(q-1))y+qLy^q/(q-1)$ 严格凸，在 1 为零且导数为正，所以最小值只需比较左端和 $G(1)=0$。由 $g(y)=\int_{-\infty}^0 e^t(\log(Ry)-t)_+\,dt$ 和 (H11)，再用 $s_j\le1$ 与 $g(y)\le Ry$，得
$$
 N(1+L)+\sum G(y_j)\le\sum g(y_j)
 \le\sum g(s_j/u)\le m(1+L+\log(1/u))+N .
$$
因 $\log(1/u)\le B$，得 $B\ge(N/m-1)L-1$。指数只有有限种，故 $q=2$，该圈为单段圈，且 $1-a=O(l/L)$。
