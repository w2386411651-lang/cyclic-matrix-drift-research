# 一张表何时可以计入一行

## 1　目标与限制

固定整数 $m\ge1$ 和实数 $1<r\le5/3$。有 $m$ 张有序表，总行数至多 $G-1$。每行有正长度和非负常斜率 $V$，从零依次拼接。末行之后延拓 $V=0$。在累计长度 $s$ 处定义
$$
 B(s)=\int_0^s V,\quad H(s)=\int_0^s V^2,\quad E=H(\infty),
 \qquad p(s)=\frac{1+B(s)}s,\quad Z(s)=sp(s)^2-H(s).
$$
第 $i$ 张表在门槛 $z$ 下可用的长度 $P_i(z)$ 为所有右端点满足 $Z>z$ 的行的长度之和。取 $X\ge0$，要求
$$
  \sum_i P_i(z)\ge m(X-z)\quad(z>-\min_i E_i).
                                                                    \tag{B3}
$$
记各表的算术平均为上横线，求 $D=(r-1)X-\overline E$ 的上确界 $D_G$。置
$$
 L=\log r,\quad A=(m+1)/2,\quad k=AL,\quad \epsilon=G^{-1/2},
 \qquad X_*=2+2L,\quad E_*=2(r-1-L).
$$

## 2　一般形式的定理

本稿证明
$$
 \boxed{2rL-D_G=rAL^2\epsilon^2+\frac83 r k^{3/2}\epsilon^3
            +o(\epsilon^3).}                                      \tag{B4}
$$
每端外侧行数的极限系数为 $w_0\sqrt{A/L}$。三维情形按前稿 W 及 L 取 $m=2,\ r=5/3,\ C_G=6aD_G$，即可得 (B1) 和 (B2)。严格下降是指每行内 $Z$ 严格下降。前稿 L 第 04 节给出消除常值行的任意小扰动，故求上确界只需考虑严格下降表示。