# 目标不超过 2 时的直接比较

令 $\phi=(1+\sqrt5)/2$。当 $X\le\phi$，单表在 $1/\phi,1,\phi$ 结束三行，斜率全零即可。对 $\phi<X\le2$，取
$$
 Y-Y/(Y^2-1)=1/X,\quad P=1/Y,\quad Q=Y/(Y^2-1).
$$
左端在 $Y>1$ 严格递增，故 $1.57<Y\le\phi$，$1\le Q<1.1$。用一张表，端点为 $P,Q,X$，全程斜率 $v/2=(X-Y)/2$。代入 $Z(y)=v+1/y$，三处刚好达标，成本为 $Xv^2/4$。

## 1　若返回能做到同样便宜

记 $U=2\sqrt{E_A}, W=2\sqrt{E_B}$。设 $U^2+W^2\le Xv^2$。由 (D6) 和 $c\ge X$，
$$
 U\ge\sqrt a(X-1/a),\quad W\ge\sqrt b(X-a-1/b),
 \quad U\ge\sqrt X(X-b-1/X).
$$
末式给出 $b\ge Q$。设 $l=1/(bQ)\le1$，依次乘以 $P\sqrt a,1/\sqrt b,l/\sqrt X$ 并相加，得到
$$
 v(1+aP+l)\le(P\sqrt a+l/\sqrt X)U+W/\sqrt b.
$$
用柯西不等式并消去 $v^2$，右侧系数应足够大。然而
$$
 \begin{aligned}
 &(1+aP+l)^2-X[(P\sqrt a+l/\sqrt X)^2+1/b]\\
 &=(1+aP)^2-XaP^2+l[2(1+aP-P\sqrt{aX})-XQ]\\
 &\ge 1+\min(0,2-PX/2-XQ)>0 .
 \end{aligned} \tag{D13}
$$
这里用到 $a-\sqrt{aX}\ge-X/4$。矛盾。