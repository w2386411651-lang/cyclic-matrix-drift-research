# 从积分中选出一组同时满足的尺度

## 1　反推一个大倍率

取整数 $P\ge55$，记 $L=\log P>4$。这里 $P$ 是实数参数，区别于前稿的单列最优值函数。假定
$$
                   V>(6+4C_*/\varepsilon)P D .
$$
我们要推出 $\Psi\ge P$。取有限个平移量
$$
 \begin{gathered}
 r=-\log(1+L)\ \ \text{或}\ \ r=0,1,\ldots,\lfloor L\rfloor,\qquad
 y_r=x-L+r,\\
 a_r=\varepsilon e^{\max(0,r)/2},\qquad b_r=a_r e^r/P^2 .
 \end{gathered}
$$
存在同一个 $x\ge2L$，使
$$
 F=F(x)\ge n e^{-B+x/2},\qquad M(y_r)< b_r F\quad\text{对所有上述平移量}.
                                                                 \tag{F12}
$$

## 2　积分比较

全轴上 $e^{-x}F(x)$ 的积分是 $2\sum z_j\ge2V$。由前稿第 12 章的前缀积估计 $\sum z_j^{3/2}\le3D$，故 $x<2L$ 部分至多为 $6PD$。在 $x\ge2L$ 而 $F(x)<ne^{-B+x/2}$ 的部分，积分至多为 $2V/P$。

若其余每点都有某个 $r$ 满足 $M(y_r)\ge b_rF(x)$，则该点有
$$
                 e^{-x} F(x)\le P\sum_r a_r^{-1} e^{-y_r}M(y_r).
$$
各 $y_r\ge0$，且 $\sum_r a_r^{-1}<4/\varepsilon$。由 (F11)，所有部分加起来小于 $2V$，矛盾。

## 3　每个平移量对应一个被测秩

在 (F12) 取达到最小值的圈 $C_r$ 及秩 $u_r$。本章起 $u_r$ 表示整数秩。因 $b_r<1$ 且 $F\le n$，必有 $u_r<n$。简写 $q_r=q_{C_r},\ c_{r,j}=c_{C_r,j}$。于是
$$
       u_r+e^{q_r y_r}\sum_{j>u_r}c_{r,j}^{q_r}< b_r F .        \tag{F13}
$$
取 $r=0$。对该圈应用前稿 (H23) 的单圈版本，取 $T=0$。前 $u_0$ 项各至多 $1+2x$，后面的指数界贡献至多 $2\varepsilon F$，因为 $P^{q_0-2}\le1$。故
$$
              \frac{F}{3x}< u_0<\frac{\varepsilon F}{P^2},
                 \qquad x>\frac{P^2}{3\varepsilon} .            \tag{F14}
$$
这里 $u_0$ 总是某个位置实际测量的正秩。