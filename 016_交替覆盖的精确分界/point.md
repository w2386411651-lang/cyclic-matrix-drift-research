# 空隙的损失至多有多大

令 $M(y)=m(y)-\delta(y)/(2y)$，$v=m-V$。直接求导得
$$
 m'=-v/y,\quad\delta'=1-v^2,\quad
 (M+\log y)'=\frac{(v-1)^2}{2y}+\frac{\delta}{2y^2}.               \tag{R6}
$$
在覆盖点 $a\ge1$，由柯西不等式有 $Z\le2m-1/a$，所以 $M(a)\ge u(a)$。若两端 $l,h$ 都达标，则
$$
 m(l)-m(h)\le\sqrt{(h-l+\delta(l)-\delta(h))(1/l-1/h)} .
$$
把平方根按第一因子在 $h-l$ 处的切线放大，转成 $M(h)-M(l)$ 的下界。两余量的系数分别为 $(1/l-1/\sqrt{lh})/2$ 和 $(1/\sqrt{lh}-1/h)/2$，均非负，故 $M(h)-M(l)\ge-(h-l)/\sqrt{lh}$。

设一侧在 $[a,b]$ 内被分配的责任集合对数长度为 $\ell$，即在其上积分 $dy/y$，并且两端均被该侧覆盖。置 $d=\log(b/a)-\ell$。则
$$
 M(b)\ge P(b)-k(a)-\omega(d).                                     \tag{R7}
$$
在闭覆盖集合上积分 (R6)，对至多可数个空隙应用两点界即可。各空隙损失至多为 $\omega$ 作用于该空隙的对数长度。$D,\omega$ 凸增，均在零处消失，因而超可加，且 $D\ge\omega$。绝对连续性允许求和。

在覆盖点 $b$，若 $M(b)\ge z$，则
$$
 E+X\ge b\,H_0(z),\qquad H_0(z)=2z+[z-1]_+^2.                    \tag{R8}
$$
这是因为 $H(b)+X=b[2M(b)+(m(b)-1)^2]$，且 $m(b)\ge M(b)$。若 $\delta(b)=0$，还可用 $bF(z)$ 作下界。
