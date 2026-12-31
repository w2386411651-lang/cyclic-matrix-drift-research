# 在指定位置交接，成本能做到多少

$0\le X\le2$ 时，两侧取零即可。以下固定 $X>2$，自然对数记为 $\log$。对 $s\ge1$ 设
$$
 \begin{gathered}
 R=e^{X/2-1},\quad p(s)=X/2-\log s,\quad
 t(s)=(X-s+1/s)/2,\\
 w=t(s)-1/s,\qquad b=1-1/s,\qquad z=t(s)-1 .
 \end{gathered}
$$

## 1　第一侧负责到交接点

在 $(0,1)$ 取斜率 $X/2-1$，此后取 $p(y)-1$ 直到 $\min(s,R)$，余下取零。首段 $\delta=(y-1)^2/y$，对数段 $\delta=0$。若走到 $R$，之后 $\delta=(y-R)^2/y$。总能量为
$$
 A(X,s)=
 \begin{cases}
 s(1+p(s)^2)-X,&s\le R,\\
 2R-X,&s\ge R .
 \end{cases}                                                     \tag{Q3}
$$

## 2　第二侧从交接点开始负责

若 $w\le0$，零斜率已覆盖 $[s,\infty)$。若 $w>0$，先用常数 $w$ 走到 $s$，此时 $m(s)=t(s)$ 且 $\delta(s)=0$。当 $t(s)\le1$，此后斜率取零，$\delta$ 不减。当 $t(s)>1$，令 $T=s e^z$。在 $(s,T)$ 取 $\log(T/y)$，此后取零。对数段 $\delta=0$，之后 $\delta=(y-T)^2/y$。于是
$$
 B(X,s)=
 \begin{cases}
 0,&w\le0,\\
 sw^2,&0\le w\le b,\\
 2s e^z-X,&w\ge b .
 \end{cases}                                                      \tag{Q4}
$$

这给出 (Q1) 的可行方向。余下要处理两侧反复交替、交接点无限多以及一侧提前结束的情况。
