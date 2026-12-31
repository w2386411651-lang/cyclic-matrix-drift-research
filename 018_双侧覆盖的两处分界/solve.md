# 给定权重，只要解一个单调方程

定义 $r_0>1$ 为 $r_0+1/r_0=2+2\log r_0$ 的根，令 $X_0=r_0+1/r_0$。若 $2<X\le X_0$，有 $J(X)=2R-X$。当 $1<r\le r_0$，最优长度 $X=2+2\log r$，最高分 $U_\infty=2r\log r$。此后为统一行数公式，用 $s=T=r$ 表示唯一投入侧的停止位置。

## 1　较大权重下的计算方法

对 $s\ge r_0$ 写
$$
 P_s=(s-1)/\sqrt{s},\quad k_s=(s-1/s)/2-\log s,\quad
 h_s=k_s-1+1/s,\quad q_s=1+\log s-1/s .
$$
$k_s=P_s$ 在这段的唯一根为 $s_*=10.832098065\ldots$。取
$$
 \begin{cases}
 W=h_s^2/(q_s+\sqrt{q_s^2-2h_s^2}),\quad T=s,&s\le s_*,\\
 W=1-1/s+z,\quad T=s e^z,\quad k_s+z=P_s e^{z/2},&s>s_* .
 \end{cases}
$$
后一行取唯一的正根 $z$。令 $c=h_s+W$。对 $r>r_0$，取下式的唯一解。
$$
 r=\rho(s)=
 \begin{cases}
 s(1+c+W),&s\le s_*,\\
 s(1+c)+T-1,&s>s_* .
 \end{cases}                                                       \tag{Q14}
$$

## 2　回到最优分数

取 $X=s+1/s+2W$，则 $w=W,\ p(s)=1+c$。最高分为 $(r-1)X-A(X,s)-B(X,s)$。交接点恰为 $s$，第二侧正斜率止于 $T$。第二处分界为 $r_*=\rho(s_*)$。

附录证明这些方程的单调性与全局最优性。其局部记号 $p,k,h$ 分别对应这里的 $P_s,k_s,h_s$，附录中的 $F$ 表示两项成本之和。
