# 排列越过费用峰值时

左组的新起点至多为 $r=b e^{-\ell}$。若 $r\le c$，只需支付从 $r$ 开始的块。由 $D$ 超可加且 $D\ge\omega$，有 $k(r)\ge k(a)+\omega(\log(r/a))$，用 (F9) 即可。

若 $a\le c\le r$，要支付峰值 $ce^\ell(1+c^2)-X$。(F9) 内部的状态为
$$
 L-\sinh(\log a)-2\sinh(\log(r/a)/2).
$$
它关于 $\log a$ 凹，只需检验 $a=c$ 和 $a=1$。前者用 (F10)。后者设 $q=\sqrt r,\ h=L-q+1/q$，只需
$$
 q^2(1+h^2)\ge c(1+c^2),\quad c\le q^2\le R_L,\quad h\ge1.       \tag{F11}
$$
可以取
$$
 R_L=\begin{cases}
 e^{L-3.44},&3.44\le L\le6.75,\\
 4L,&L>6.75 .
 \end{cases}
$$
第一支来自 $b\le2t$ 和 $P(2t)>3.44$。第二支用 $r\le2t e^{-\ell}\le2X e^{-\ell}\le4L$，最后一步因 $(L+\ell)e^{-\ell}\le L$。

## 1　只需检验两个端点

左边对 $q$ 的导数为 $2q(h-q)(h-1/q)$，在 $h\ge1$ 时只可能从正变负。$q^2=c$ 时 $D\ge\omega$ 给出 $h\ge c$。较大端点由第 13 节验证到 $L=16$，同时保证最小的 $h$ 大于 1。若 $L\ge16$，则 $h\ge L-2\sqrt L\ge L/2$，$c\le0.7L$，结论直接成立。

因此每个新块均可由原侧 $H(b)$ 支付。特别地，若 $S\ge t$ 且取 $L_0=t$，就保留了各侧在 $t$ 之后的全部投入。
