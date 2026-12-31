# 一步倒推对应一个固定角度

当 $B_a<2s_a$ 时定义
$$
 \theta_a=\arccos\frac{B_a}{2s_a},\quad
 \alpha_a(y)=\arg(y-B_a/2+\mathrm i s_a\sin\theta_a),\quad
 \psi_a=\alpha_a(X),
$$
取辐角在 $(0,\pi)$ 内。由 $y=s_a\sin(\alpha_a(y)+\theta_a)/\sin\alpha_a(y)$ 得
$$
 \alpha_a(T_a(y))=\alpha_a(y)+\theta_a\qquad(y>0).
$$
$\alpha_a$ 严格递减。由于 $T_a(a)<0$，有 $\alpha_a(a)>\pi-2\theta_a$。从 $X$ 回到 $a$ 至多走 $k-1$ 步，每步角度增加小于 $\theta_a$，故 $\psi_a+(k+1)\theta_a>\pi$。

## 1　最有利的首点

记 $s=s_{a_+}$，$\theta=\theta_{a_+},\ \psi=\psi_{a_+}$。由根方程有 $1+a_+v_{a_+}=s$ 及
$$
 X^2=9+2(s-2)^2/(s-1),\qquad
 B_{a_+}/s=s(s+1)/((s-1)X). \tag{U8}
$$
于是 $2<s<2.278$。固定 $X$ 对 $a$ 求导，$g=B_a'/s_a'=(a^2X^2-1)/(2X)$ 递增。所以 $B_a-s_a g$ 递减，在 $a_+$ 仍为正，因为 $2(s-1)^2<s+1$。故 $B_a/s_a$ 递减，$\theta_a$ 递增。又 $B_a<2X$，$s_a$ 与 $B_a$ 都递增，故 $\psi_a$ 也递增。失败必有
$$
                       \psi+(k+1)\theta>\pi. \tag{U9}
$$