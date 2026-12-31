# 两个端点服从同一条曲线

## 1　消去参数

置 $x=b\sqrt k\,y$，$\phi(x)=bk f(y)$。则 $\mathcal I_b=rk^{3/2}\mathcal J(f)$，其中
$$
 \mathcal J(f)=\int_{-\infty}^0\left[\frac{(f'-2y)^2}4+\frac1f\right]dy
       +\int_0^\infty\left[\frac{f'^2}4+\frac{(f-1)^2}f\right]dy .
                                                                    \tag{B13}
$$
在局部绝对连续、非负的函数上取下确界。有限代价允许在零测集上取零。

对正的光滑试探函数，两段的欧拉方程相同，均为 $f''=2-2/f^2$。右侧趋近常数 1 的递减解满足 $f'=-2(f-1)/\sqrt f$。以 $w=\sqrt f$ 解此方程，再令左侧导数渐近 $2y$，可得候选解 $F$，它由下式确定。
$$
  y=\operatorname{atanh}(1/w)-w,\qquad w>1,\qquad F(y)=w^2 .         \tag{B14}
$$
右端作为 $w$ 的函数从正无穷严格降到负无穷，因此每个实数 $y$ 唯一确定一个 $w$。下一节直接证明极小性。

## 2　两端的行为

由 $dy/dw=-w^2/(w^2-1)$，有 $F'=2(1/w-w)$。当 $y$ 趋于正无穷，$F-1$ 和 $F'$ 均为 $O(e^{-2y})$。当 $Y\to\infty$，
$$
 w(-Y)=Y+1/Y+O(Y^{-3}),\quad F(-Y)=Y^2+2+O(Y^{-2}).
$$
在 $y<0$ 有 $F'-2y=2/w-2\operatorname{atanh}(1/w)<0$，且其量级为 $O(|y|^{-3})$。故 (B13) 有限。特别地，$g(y)=F(y)-1-\min(y,0)^2$ 从 1 严格递减到 0。