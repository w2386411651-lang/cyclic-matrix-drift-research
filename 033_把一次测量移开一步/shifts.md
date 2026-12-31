# 同时比较多个尺度

## 1　平移参数

固定 $\epsilon>0$ 和任意常数 $A>1$。取充分小的 $0<\xi<1$，使 $(1-\xi)^2>2/(2+\epsilon)$。再取 $0<\theta<1$，使每种 $q_C<2$ 都满足 $q_C-2+\theta(q_C-1)<0$。这样的选取可行，因为圈数有限。令
$$
 \begin{gathered}
 P^2=(2+\epsilon)B/L_{h-1},\quad \ell=\log P,\quad X=B+\sqrt B,\\
 r_0=-\theta\ell,\qquad r_1=0,\qquad
 r_j=(1-\xi)L_{h+1-j}\quad(2\le j\le h),\\
 a_1=1-\xi,\qquad a_i=A\quad(i\ne1),\qquad y_i=x-\ell+r_i .
 \end{gathered}                                                  \tag{H24}
$$
本章的 $P$ 是正实数，$r_i$ 是平移量。以下只考虑 $B$ 充分大及 $\ell-r_0\le x\le X$，故各 $y_i$ 非负，随 $i$ 递增。我们要证明至少有一个 $i\in\{0,\ldots,h\}$ 满足
$$
             M_*(y_i)\ge a_i F(x)e^{r_i}/P^2 .                  \tag{H25}
$$

## 2　若每个尺度都失败

反设 (H25) 对所有 $i$ 失败。因 $F(x)\le n$ 且 $e^{r_h}/P^2\to0$，(H18) 的最小值来自某个圈 $C_i$，记 $q_i=q_{C_i}$ 和 $\gamma_i=\gamma_{C_i}$。则
$$
     H_{C_i}(y_i)< b_i F(x),\qquad b_i=\frac{a_i e^{r_i}}{\gamma_i P^2}.
                                                                 \tag{H26}
$$
这里 $F(x)>0$。若 $i<j$ 且两圈相交，按 (H23) 有
$$
 \begin{aligned}
  1+2T\le K\big[ &(1+2X+2T)b_i+
                  (1+2(\ell+T-r_i))b_j\\
                &+K_{q_j}e^{q_j(\ell+T-r_j)}b_j\big].            \tag{H27}
 \end{aligned}
$$
为验证，令 $s$ 为两圈序列逐项较小值。对 $s_l>e^{-y_i}$，项数不超过 $H_{C_i}(y_i)$，每项用 $s_l\le1$。中间区域 $e^{-y_j}<s_l\le e^{-y_i}$ 的项数不超过 $H_{C_j}(y_j)$。因 $i<h$，有 $r_i\le\ell$，所以可用 $\psi(\ell+T-r_i)=1+2(\ell+T-r_i)$。余下的项用 $\psi$ 的指数上界和 (H18)。除以 $F(x)$ 即得。

只用第 0 圈时，不需中间区域。由 (H6) 和 (H23) 取 $T=0$ 得
$$
             1\le (1+2X)b_0+K_{q_0}e^{q_0(\ell-r_0)}b_0 .       \tag{H28}
$$