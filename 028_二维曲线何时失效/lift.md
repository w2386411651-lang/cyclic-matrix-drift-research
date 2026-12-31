# 让分配同时满足所有实际预算

## 1　升到实际的奇异值平方

令 $v$ 的前 $j$ 项和为 $\min(1,\Lambda_j+E)$，$j\ge1$。这是降序非负向量，和为 1。把各轴保留量向下截到总量不超过 $v_\ell$，最多减少 $E$，仍记为 $y_{i\ell}$。令 $r_\ell=\sum_{i\in G}y_{i\ell}$。由 (U4)、(U5) 有
$$
 \sum_{\ell\le j}(v_\ell-b_\ell)\ge\sum_{\ell\le j}r_\ell,\qquad
 \sum_\ell(b_\ell-v_\ell)_+\le2E .
$$
前式在前缀达到 1 时用 $\sum r_\ell\le a_G$。后式用 $\mu_\ell\le\lambda_\ell$ 和 $\sum(\lambda_\ell-v_\ell)_+\le E$。

令 $f(u)=1-e^{-2hu}$。在 $[0,1]$ 上导数介于 $2he^{-2h}$ 和 $2h$，故
$$
 \sum_{\ell\le j}[f(v_\ell)-f(b_\ell)]
 \ge2he^{-2h}\sum_{\ell\le j}r_\ell-8h^2E .
$$
把保留量再乘 $e^{-2h}$，每个坐标剩余容量除以 $d$ 加到每步。以 $h$ 乘这些量作为对数损耗。每段各轴的对数损耗恰是 $h(v_\ell-e^{-2h}r_\ell)$。从 $v_\ell$ 扣走的部分所造成的平方亏损减少至多 $2he^{-2h}r_\ell$。每步再给第一轴加对数损耗 $\kappa/d$，$\kappa=5h^2E$。因 $2e^{-2(h+\kappa)}>1.6$，补足所有前缀误差。

## 2　分摊只为多出的步数付费

设 $\eta\le1$。调整后的均摊总量至多 $\beta+E+2h$。记 $L=\operatorname{tr}e^{-hS}$，由凸性与 $v$ 主序支配 $\lambda$，
$$
 D\ge L-\eta h(\beta+E+2h)-(1+\eta)\kappa .
$$
前稿第 08 节的三次展开给 $T\le L-.48z^2+.51zh^2+.1h^4$。其关键是三个厄米矩阵乘积之迹的实部在任意置换下相同。代入 $E$ 并对 $z$ 配方，得到维度一致的上界
$$
             T-D\le\eta h\beta+O(\eta h^2+h^4).                 \tag{U7}
$$
这里 $\eta^2h^2\le\eta h^2$。结合 (U6) 及第 02 节对 $h$ 的界，得到 (U1) 第一行的上界。