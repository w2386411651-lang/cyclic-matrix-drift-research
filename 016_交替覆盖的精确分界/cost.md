# 承担一个连续区间的费用

下面取 $X>2$，$\log$ 为自然对数。记
$$
 \begin{gathered}
 P(y)=X/2-\log y,\qquad D(v)=\sinh v-v,\quad
 \omega(v)=2\sinh(v/2)-v,\\
 k(a)=D(\log a),\quad u(a)=P(a)-k(a)=(X-a+1/a)/2,\\
 w_a=u(a)-1/a,\quad g(a)=aw_a^2,\quad T(a)=a e^{u(a)-1}.
 \end{gathered}
$$
当 $1\le a\le t,\ a\le b\le\infty$，一侧承担 $[a,b]$ 的精确成本为
$$
 C(a,b)=g(a)+\int_a^b[\log(T(a)/y)]_+^2\,dy,\quad [v]_+=\max(0,v).
                                                                    \tag{R4}
$$
在 $[0,a]$ 取常数斜率 $w_a$，此后用积分中的正部作斜率，到 $b$ 后清零即可。记 $A(b)=C(1,b), B(a)=C(a,\infty)$。首段从 1 起时自动覆盖 $(0,1]$。下界证明见附录第 2 节。

## 1　统一考虑斜率降到零的情况

定义
$$
 F(v)=1+[v]_+^2,\qquad
 G(v)=\begin{cases}F(v),&v\le1,\\ 2e^{v-1},&v\ge1.\end{cases}
$$
有限 $b$ 时令 $U=P(b)-k(a)$，则
$$
 C(a,b)+X\le bF(U),\qquad B(a)+X=aG(u(a)).                        \tag{R5}
$$
$U\ge1$ 时第一式取等。若 $U<1$，费用已达 $B(a)$。因 $F-F'\ge0$，从斜率首次降到零的位置或起点 $a$ 开始，右端 $bF(U)$ 随 $b$ 不减。又 $G-G'\ge0$，故 $bG(U)\ge B(a)+X$，在 $U\ge1$ 时取等。
