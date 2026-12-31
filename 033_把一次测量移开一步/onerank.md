# 单一正秩的有限上界

## 1　两个谱估计

本章正秩只有 $m$。令 $F_i,E_i$ 分别为段总范数与秩 $m$ 误差上限，后者未测时取正无穷。由 (H6) 取对数，减去 $la$ 并对前缀长度 $l$ 取最大，含空前缀，得
$$
      \sum_j(\log z_j-a)_+\le\sum_j(\log c_{C,j}-a)_+ .         \tag{H11}
$$
零的对数视为负无穷。乘以 $q^2e^{qa}$ 积分得到任意 $q>0$ 的幂和比较。

用 (H5) 对权重 $\min(F_i/\sqrt n,E_i/\sqrt{n-m})$ 取最小圈。若取单步圈，则 $D=n$。否则记相应 $s_j=c_{C,j}$。在前 $n$ 个坐标重复同一列可行。在 $j>m$ 上各行的平方和不超过 $n$ 乘各自权重的平方，故由 Hölder 及 $p_C/(2w_C)<1$ 有 $\sum_{j>m}s_j\le D$。又 $s_j\le1$，所以 $V\le m+D$。

若只测总范数，则在 (H5) 用 $F_i/\sqrt n$，同样的 Hölder 估计覆盖所有坐标，故 $V\le D$，从而 $V=D$。以下仍设有一个正秩。

若 $R=V/D\ge4$，则 $D<m$，必有某 $F_i<\sqrt m$，否则前 $m$ 个坐标全取 1 即可。对权重 $F_i/\sqrt m$ 取最小圈 $C'$，它必有观测弧。用前 $m$ 个坐标重复此列，结合 (H11) 和 Hölder，取 $q=q_{C'}$ 得
$$
    \sum_j z_j^q\le\sum_j c_{C',j}^q\le
       \prod_{i\in O_{C'}} F_i^{2/p_{C'}}\le m(D/m)^q .         \tag{H12}
$$

## 2　把大倍数转成对数代价

令 $L=\log R,\ u=D/(mR),\ v=u/R<1$。取 $f(x)=x$ 当 $x\le v$，$f(x)=v(1+\log(x/v))$ 当 $x>v$。对所有 $y\ge0$ 有
$$
           f(uy)/v\ge(1+2L)y-LR^{2-q}y^q .
$$
在 $y\ge R$ 时右边非正。其余情形用 $R^{2-q}y^q\ge y^2$。若 $y\le1/R$，用 $R\ge1+2L$。在 $y\ge1/R$ 上，左边减去二次式的导数为 $(y-1)(2Ly-1)/y$，只需检查左端及 $y=1$。

把 (H11) 乘 $e^a$ 对阈值积分至 $\log v$ 即得 $\sum f(z_j)\le\sum f(s_j)$。取 $y_j=z_j/u$，由 (H12) 和 $\sum z_j\ge V$，得
$$
       mR^2(1+L)\le\sum_j f(z_j)/v
                    \le m(1+\log(1/v))+D/v .
$$
因 $D/v=mR^2$ 且 $1/v=mR^3/V$，有 $\log(n/V)\ge\log(m/V)\ge(R^2-3)\log R-1$。