# 较大的乘子要求更高的权重

## 1　控制内端点贡献

设 $\beta\ge12/5$。令 $L(t)=\min_i(z_{i-1}+t^2/(Y^2z_i))$。它与 (M9) 中的非常数线只差公用项，故
$$
 C=\int_1^\beta L(t)\frac{dt}{t^2}-\frac{\beta+1}{Y^2}.
$$
这是因为截距积分为 $C$，余项积分为 $B/Y^2$。当 $t\le Y$ 时取首个 $z_i\ge t/Y$，得 $L(t)\le2t/Y$。当 $t>Y$ 时末行给出 $L(t)\le1+t^2/Y^2$。积分后有
$$
 C+1/\beta\le
 \begin{cases}
 (\log\beta)^2/(\beta+1)+1/\beta,& Y\ge\beta,\\
 2\log Y/Y-1/Y^2,&1\le Y<\beta,\\
 1-2/Y^2,&Y<1.
 \end{cases}
$$
首行对 $1/Y$ 配方所得，其右侧对 $\beta$ 的导数为 $-(\log\beta-1-1/\beta)^2/(\beta+1)^2$，故在 $12/5$ 处用 $\log(12/5)<0.876$ 即得上界 $0.6425$。中行的最大点 $w$ 满足 $\log w=1+1/w$，有 $w>3.56$，最大值 $2/w+1/w^2<0.6425$。

## 2　排除等号

由 (M12)、(M13) 消去 $X$，用 $z_{k-1}\le1$ 得
$$
 \begin{aligned}
 r&=\frac{\beta(3\beta+2)(1-C)-(\beta+1)z_{k-1}}{2\beta+1}\\
 &\ge 1+0.3575\frac{\beta(3\beta+2)}{2\beta+1}>59/25 .
 \end{aligned} \tag{M14}
$$
末式的分式递增，代入 $12/5$ 即可。与假设矛盾。两节中的对数上界均可把 $e^x$ 用其 0 至 12 次项之和从下估计后核对。
