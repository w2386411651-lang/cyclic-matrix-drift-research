# 在两个端点附近放大

## 1　选择局部坐标

用 $b=1,r$ 标记两端，$\kappa_1=1,\ \kappa_r=-1$。统一取 $x>0$ 为主区间内侧，$x<0$ 为外侧。定义
$$
 t=b+\kappa_b\epsilon x,\qquad
 \phi_{b,G}(x)=S(t)/\epsilon^2,\qquad
 h_{ib,G}(x)=\frac{\kappa_b}{\epsilon}\bigl(\sqrt{s_i'(t)}-1\bigr).
                                                                    \tag{B8}
$$
下文的局部估计都在固定 $|x|\le H$ 上进行。固定 $H$ 后令 $G$ 增大，两端不会重叠。这里的截断参数 $H$ 与累计能量函数 $H(s)$ 由自变量区分。

将 (B7) 用在 $[1+\epsilon,r-\epsilon]$ 上。用 $n\le G,\ M\le G+m-1$，得下界 $rAL^2\epsilon^2-O(\epsilon^3)$。由 (B5)、(B6) 及 $S\ge0$，两端各自内侧宽 $\epsilon$ 的区间上 $\int S\,dt=O(\epsilon^3)$。

## 2　端点的余量

由 (B6)，每张表在内侧宽 $H\epsilon$ 的小段上满足
$$
 \int |s_i'-1|\,dt
 \le 2\sqrt{H\epsilon}\,\|\sqrt{s_i'}-1\|_2
                      +\|\sqrt{s_i'}-1\|_2^2=O_H(\epsilon^2).
$$
用 $H=1$，将上述积分平均界传到端点，得 $\phi_{b,G}(0)=O(1)$。而且 $h_{ib,G}$ 在 $[0,H]$ 的平方积分一致有界。

外侧缺少 (B6) 的导数界。下一节将从 $V$ 本身的能量恢复它。这样可以容许斜率在很短的区间内突然变大。