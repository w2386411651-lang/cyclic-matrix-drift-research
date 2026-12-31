# 把反证中的小量换成具体数值

## 1　取得共同尺度

记 $A=32k\ge128$。若存在一例 $R=V/D>A^{64}\Gamma$，取
$$
 P=A^6\Gamma,\quad L=\log P,\quad
 \epsilon=A^{-48},\qquad \nu=1/(4k).
$$
沿用主稿第 07 章全部平移及 $f_a,b_a$。由上一章，指数 $q$ 至多有 $k$ 种，且 $q-1\ge2/k,\ 2\le r=q/(q-1)\le k$。故 $\sum_a f_a^{-1}\le(k+2)(1+4k)+1\le A^3$。

在 (G10) 的积分论证里，若不存在所需的 $x$，则
$$
        2\le6P/R+2/P+4k^4 A^3 P/(\epsilon R)<1 ,
$$
矛盾。固定满足 (G10) 的 $x$，使用 (G11) 至 (G13) 及其记号。同一平移的各个带权条目分别处理。取第一类 $r=2,j=0$ 的 $a=-L$，有 $D_{-L}\le\epsilon$，故 (G12) 在 $T=0$ 给出
$$
 u=u_{-L},\qquad \frac{1}{3x}<\frac uF<\epsilon P^{-2},\qquad
 X=x/P^2>A^{47}.                                                \tag{P5}
$$
令 $J=\log(A^8 x)$，则 $J\le x/A^{20}$。后文所有负平移的绝对值至多 $AJ$，因 $J\ge2L$，故都可用。

## 2　跨过大空档

置 $G=\log(K(F)/F)$，同主稿第 08 章。只在 $G>A^8 J$ 时取 $a_*=\lfloor G/4\rfloor$。由 $b_*<e^G$，有 $u_*<K(F)$ 且 $u_*<F$。若 $h_*<2\epsilon$，则
$$
 xh_*\ge G/A^3,\quad
 \left.\begin{gathered}
    |a|\le AJ,\quad b_a\le A^{-10}\\
    xh_a\le G/A^6
 \end{gathered}\right\}\Longrightarrow C_a\cap C_*=\varnothing.   \tag{P6}
$$
此处 $C_*$ 表示星号圈。取 $T=\nu a_*/4$，有 $G/A\le1+2T\le G$，且 $e^{q_*T}D_*\le\epsilon$。若首式失败，(G12) 右边至多 $2G\epsilon+2G/A^3+2\epsilon<G/A$。若两圈相交，(G13) 右边至多
$$
 k^2\big(G A^{-10}+2G/A^6+4G\epsilon+2A^{-10}+2\epsilon\big)<G/A .
$$
这就给出 (P6)。