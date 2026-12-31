# 每个时刻只要求一侧达标

每侧选择自己的非负斜率 $V\in L^2(0,\infty)$。对 $y>0$ 记
$$
 \begin{gathered}
 H(y)=\int_0^y V^2,\quad E=H(\infty),\quad m(y)=\frac{1+\int_0^y V}{y},\\
 \delta(y)=ym(y)^2-H(y)+y-X .
 \end{gathered}
$$
若 $\delta(y)\ge0$，称该侧覆盖 $y$。要求各侧覆盖集的并为正半轴，总成本为各侧 $E$ 之和。$X\le2$ 时一侧取零就足够。以下取 $X>2$，令 $t>1$ 满足 $t+1/t=X$。一侧取零可覆盖 $[t,\infty)$，仍要占用一个名额。

## 1　单段公式

$\log$ 为自然对数。定义
$$
 \begin{gathered}
 P(y)=X/2-\log y,\quad D(x)=\sinh x-x,\quad k(a)=D(\log a),\\
 u(a)=P(a)-k(a)=(X-a+1/a)/2,\quad w_a=u(a)-1/a,\\
 g(a)=a w_a^2,\qquad T(a)=a e^{u(a)-1},\qquad [s]_+=\max(s,0).
 \end{gathered}
$$
由前稿附录第 2 节，$1\le a\le t,\ a\le b\le\infty$ 时，负责 $[a,b]$ 的最小能量为
$$
 C(a,b)=g(a)+\int_a^b [\log(T(a)/y)]_+^2\,dy.                   \tag{F4}
$$
在 $[0,a]$ 取常数 $w_a$，再取上式的对数正部，到 $b$ 后清零。$a=1$ 时自动兼顾 $(0,1]$。记 $A(b)=C(1,b), B(a)=C(a,\infty)$。若 $a>t$，延拓 $C(a,b)=B(a)=0$。

对于单段链，首段从 1 起，末段负责到无穷远。交接点可限制于 $[1,t]$，首次超过 $t$ 的交接可提前到 $t$，随后一侧取零即可。允许重合后可行集紧，成本连续，零长度段可以删去。
