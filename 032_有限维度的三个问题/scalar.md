# 一个正秩就有可计算的信号上限

## 1　两种单位

设 $R\ge2.8$，正秩只有 $m$。取达到 $V$ 的矩阵，沿用前稿 (H6) 和 (H11)。第 12 章第一节给出一列 $s_j\le1$，其前缀积支配 $z_j$ 的前缀积，且 $\sum_{j>m}s_j\le D$。故 $V\le m+D$，从而 $D<m$，有某个 $F_i<\sqrt m$。由 (H12) 有某个 $1<q\le2$ 满足
$$
 \sum_j z_j^q\le m(D/m)^q .
$$
令 $N=mR^2\le n,\ u=V/N,\ v=u/a,\ L=\log a$，其中 $a$ 如 (F2)。令 $y_j=z_j/u$，有 $\sum y_j\ge N,\ \sum y_j^q\le mR^q$。

## 2　一个标量估计

令 $f(x)=x$ 当 $0\le x\le v$，否则 $f(x)=v(1+\log(x/v))$。对 $y\ge0$，
$$
             f(uy)/v\ge(1+2L)y-LR^{2-q}y^q.                   \tag{F6}
$$
当 $y\ge R$ 时右端非正，因为 $R\ge 2+1/L$。当 $y\le R$ 时可把 $R^{2-q}y^q$ 换成较小的 $y^2$。若 $ay\le1$，用 $a\ge1+2L$。在 $ay\ge1$ 的部分，左端减二次式的导数为 $(y-1)(2Ly-1)/y$，只需检查左端点和 $y=1$。以上对 $L$ 的要求由 $1.2564<\log 3.513<1.2565$ 及 $a-1-2\log a$ 在该范围单调增加得到。

## 3　把算子范数限制带回估计

以 $e^t$ 为权重，将 (H11) 对阈值 $t$ 从负无穷积到 $\log v$，得到 $\sum f(z_j)\le\sum f(s_j)$。故
$$
 \begin{aligned}
   N(1+L)&\le \sum_j f(z_j)/v\le \sum_j f(s_j)/v\\
          &\le m(1+L+\log(1/u))+D/v .
 \end{aligned}
$$
因为 $\log(1/u)\le B,\ D/v=mRa$，得 (F2)。其右端在 $R\ge2.8$ 上递增。在 $a$ 可变的部分，关于 $a$ 的偏导数恰好为零，关于 $R$ 的偏导数为 $2R(1+\log a)-a>0$，在常数部分也为正。