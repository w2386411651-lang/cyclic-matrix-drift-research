# 为什么极大的比值伴随着极小的迹

## 1　两条不同的谱约束

本章要求 $2d\ge k$，所有受限正秩都是同一个 $m<n$。并非每段都要有秩 $m$ 的约束。令 $E_i$ 为该秩的误差上限，未约束时取正无穷。给定
$$
           a_i=\min\{L_i/\sqrt n,\ E_i/\sqrt{n-m}\} .
$$
对权重 $a_i$ 取最小圈 $C$，置 $s_j=c_{C,j}$，使用的仍是第 03 章的实际谱。由 (L4) 有 $D\ge n c_C(a)$。对每条观测弧，$\sum_{j>m} b_{ij}^2\le n a_i^2$。对 $j>m$ 用 Hölder，不足的指数由常数 1 补齐，得
$$
       0\le s_j\le1,\qquad \sum_{j>m}s_j\le n c_C(a)\le D .      \tag{L12}
$$
这对单步圈同样成立。由 (L6) 得 $V\le m+D$。若 $R\ge4$，必有 $D<m$，故至少一个 $L_i<\sqrt m$，不然前 $m$ 个坐标全部取 1 就可行。于是 (L8) 给出某个 $1\le q\le2$ 的矩约束。

## 2　一条标量不等式

设 $R\ge4$，记 $L=\log R$，$u=D/(mR)$，$v=u/R<1$。定义 $f(x)=x$ 当 $0\le x\le v$，$f(x)=v(1+\log(x/v))$ 当 $x>v$。对所有 $y\ge0$，
$$
        f(uy)/v\ge(1+2L)y-L R^{2-q}y^q .                       \tag{L13}
$$
当 $y\ge R$ 时，右边非正。当 $y\le R$ 时，$R^{2-q}y^q\ge y^2$，只需证明用 $y^2$ 替换后的版本。对 $y\le1/R$ 用 $R\ge1+2L$。其后左减右的导数为 $(y-1)(2Ly-1)/y$。极小值只需检查左端与 $y=1$，后者恰为零。

## 3　相加得到代价

把 (L6) 乘 $e^a$ 并对阈值 $a$ 从负无穷积分到 $\log v$，即 $\sum f(z_j)\le\sum f(s_j)$。由 (L12) 后者不超过 $mv(1+\log(1/v))+D$。取 $y_j=z_j/u$，则 $\sum y_j\ge mR^2$，由 (L8) 有 $\sum y_j^q\le m R^q$。代入 (L13)，
$$
  mR^2(1+\log R)\le\sum_j f(z_j)/v\le m(1+\log(1/v))+mR^2 .
$$
消去同项，利用 $1/v=mR^3/V$，即得
$$
              \boxed{\log(m/V)\ge(R^2-3)\log R-1 .}             \tag{L14}
$$