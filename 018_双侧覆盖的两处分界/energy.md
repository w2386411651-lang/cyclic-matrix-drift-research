# 只按空隙的对数长度扣除损失

## 1　覆盖处有一个单调量

对任一侧设 $v=m-V$，$M=m-\delta/(2y)$，$F=M+\log y$。在远离零的紧区间上，$m,\delta,F$ 绝对连续，几乎处处有
$$
 m'=-v/y,\quad \delta'=1-v^2,\quad
 F'=\frac{(v-1)^2}{2y}+\frac{\delta}{2y^2}.                      \tag{Q5}
$$
覆盖处 $F'\ge0$。由柯西不等式 $H(y)\ge(ym(y)-1)^2/y$，故 $Z\le2m-1/y$。若 $y\ge1$ 且被覆盖，
$$
 M(y)\ge t(y)+(1-1/y)\delta(y)/2\ge t(y)
      =p(y)-D(\log y),\quad D(x)=\sinh x-x .                     \tag{Q6}
$$

## 2　中间发生一次失守

若 $1\le l<h$ 两端均被这一侧覆盖，在两端间对 $v/y$ 应用柯西不等式，得
$$
 m(l)-m(h)\le
 \sqrt{(h-l+\delta(l)-\delta(h))(1/l-1/h)} .
$$
把平方根按第一因子在 $h-l$ 处的切线放大。转成 $M(h)-M(l)$ 后，右侧下界中 $\delta(l),\delta(h)$ 的系数分别为 $(1/l-1/\sqrt{lh})/2$ 和 $(1/\sqrt{lh}-1/h)/2$，都非负。舍去这两项，得到
$$
 F(h)-F(l)\ge-\omega(\log(h/l)),\qquad
 \omega(x)=2\sinh(x/2)-x .                                       \tag{Q7}
$$
因为 $(h-l)/\sqrt{lh}=2\sinh(\log(h/l)/2)$，损失仅依赖于端点之比。开头缺失一段用 (Q6)，中间缺失一段用 (Q7)。
