# 从两个达标点控制中间的全部空隙

## 1　覆盖时的状态

以下分析单独一侧。记 $v=m-V,\ M=m-\delta/(2y),\ F=M+\log y$。在远离零的紧区间上，各积分状态绝对连续。几乎处处
$$
 m'=-v/y,\qquad \delta'=1-v^2,\qquad
 F'=\frac{(v-1)^2}{2y}+\frac{\delta}{2y^2}.                         \tag{M8}
$$
在覆盖集合上 $F'\ge0$。柯西不等式给出 $H(y)\ge y(m(y)-1/y)^2$，故 $Z\le2m-1/y$。在覆盖点 $y\ge1$ 有
$$
 M(y)\ge t(y)+(1-1/y)\delta(y)/2\ge t(y),
 \qquad t(y)=(X-y+1/y)/2 .                                       \tag{M9}
$$
这里 $t(y)$ 是随实际长度变化的函数，区别于第 03 节的链坐标 $t_i$。

## 2　任意两点之间

若同一侧覆盖 $l,h$，$1\le l<h$，则由 $m'$ 和柯西不等式，
$$
 m(l)-m(h)\le\sqrt{(h-l+\delta(l)-\delta(h))(1/l-1/h)} .
$$
按根号内第一因子在 $h-l$ 处的切线放大。换成 $M(h)-M(l)$ 的下界后，$\delta(l),\delta(h)$ 的系数分别为 $(1/l-1/\sqrt{lh})/2$ 与 $(1/\sqrt{lh}-1/h)/2$。两者均非负。舍去后得到
$$
 M(h)\ge M(l)-\frac{h-l}{\sqrt{lh}}\ge (X-l)/2-\sqrt{h/l}.      \tag{M10}
$$
这一步完全不要求该侧在 $l,h$ 之间持续达标。它使我们能够在不知道交替次数时估计成本。
