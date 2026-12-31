# 一个带初值的积分不等式

## 1　消去反函数的倒数

设 $\alpha\ge1/2$。令 $w=v/\alpha,\ S=u/\alpha^2$，定义
$$
 Kf(z)=\int_0^z e^{s-z}f(s)\,ds,\qquad
 S=1+K(w^2-1)=e^{-z}+K(w^2).
$$
以 $\delta=w-1$ 记偏差。由柯西不等式，
$$
  (S-1)^2\le K(\delta^2)K((w+1)^2)
                        \le K(\delta^2)e^z S .
$$
最后一步用 $K((w+1)^2)\le(\sqrt{S-e^{-z}}+\sqrt{1-e^{-z}})^2$，再对两个分量作柯西估计。于是令 $k=e^{z-L}$ 后，交换积分顺序得
$$
 \int_0^L (S-1)^2/S\,dz\le\int_0^L e^z(L-z)\delta^2\,dz,\qquad
 \int_0^L Kf\,dz=\int_0^L(1-k)f\,dz .
$$

## 2　配成两个非负量

用 $(u-1)(1-\alpha^2/u)=(\alpha^2-1)(S-1)+(S-1)^2/S$，将 $S-1=K(2\delta+\delta^2)$ 代入。逐项合并得到
$$
 \begin{aligned}
 R\ge{}&\int_0^L\{\alpha-1+[(\alpha+1)k-1]\delta\}^2\,dz\\
 &+\int_0^L k(1-k)\left[(\alpha+1)^2-r\frac{\log(1/k)}{1-k}\right]
                        \delta^2\,dz .
 \end{aligned}                                                       \tag{L10}
$$
因为 $1/r\le k\le1$，扣去的量至多为 $r^2\log r/(r-1)$。它是 $r$ 与 $r\log r/(r-1)$ 的乘积，两者都递增。在 $r=5/3$ 时也只有 $(25/6)\log(5/3)<2.13$，小于 $9/4$。故 $R\ge0$，取等要求 $\alpha=1,\ w=1$ 几乎处处。