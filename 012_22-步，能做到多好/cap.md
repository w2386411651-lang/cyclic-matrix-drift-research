# 唯一要排除的情形

## 1　若额外约束取等

极值处 $H_Y\ge0$，否则减小 $Y$ 可提升 $H$。若 $Y<X$ 则必有 $H_Y=0$。假定 $H_Y=0$，即 $B=\beta+1$。当 $k=1$ 有 $B=\beta-1$，以下只需考虑 $k\ge2$。

改变 $X$，内部保持 $Y$ 固定，边界则沿 $Y=X$ 移动。用 $H=1$ 隐定 $u$。由 (M10) 有 $u'=2\beta(\beta+1)/X^3$。最大点 $c-u=Xu'$，代入末线交点式得
$$
 r=z_{k-1}+\frac{3\beta^2+2\beta}{X^2}. \tag{M12}
$$

## 2　把所有内端点的贡献合起来

记 $p=p_{k-1}$，$C=(p+1)/Y^2$。去掉末行，$\sum_{i<k}\Delta_i/z_i=B-(\beta-p)=p+1$。把 (M11) 乘 $z_i$ 求和，得
$$
 C=\sum_{i<k}\frac{\Delta_i}{Y^2 z_i}
  =\sum_{i<k}z_i\left(\frac1{p_i}-\frac1{p_{i+1}}\right)
  =\sum_{i<k}\frac{d_i}{p_i}-\frac{z_{k-1}}\beta .
$$
再用 (M8) 与末线交点式得到
$$
 1=C+\frac{z_{k-1}}\beta+\frac{2\beta+1}{X^2}. \tag{M13}
$$
接下来分两段证明 (M12)、(M13) 不可能同时成立。分点 $12/5$ 是乘子的界，与权重 $r$ 的上限 $59/25$ 有别。
