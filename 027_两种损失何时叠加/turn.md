# 整圈换起点的代价

## 1　取出前稿中与缺口无关的估计

记 $H_t(B)=\operatorname{tr}(B-tI)_+$。前缀和减去阶数乘 $t$ 后再取最大，作凹上包不改变结果。因此 $\sum_j(v_j-t)_+=\max_p H_t(B_p)$。由 $v,b^0$ 等和及 $\psi$ 的二阶积分式，
$$
 \|Q_0\|_*-E=h^2\int_0^1\frac{\max_p [H_t(B_p)-H_t(B_0)]}{(1-2ht)^{3/2}}\,dt .
$$
这里 $\|\cdot\|_*$ 是核范数。前稿 (U10) 的 $\eta h$ 出现在从 $E$ 降到 $D$ 时。上述等式没有这项。

## 2　保留取等时需要的中间量

用 $S$ 的特征基。令 $K=(Q_0-Q_0^*)/(2h^2)$，$C_p=\sum_{i<p}X_i$。前稿第 12 至 13 节只需 $z=O(h^2)$。其中 $\|B_p-S\|_*=O(h)$，$\|B_p-B_0\|_*=O(h^2)$，$\|K\|_F=O(1)$。令 $\Delta_l=\lambda_l-\lambda_{l+1}$，$\lambda_{n+1}=0$，$d_{ij}=\lambda_i-\lambda_j$。由 (U11) 及其后的积分估计，
$$
 \frac{T-E}{h^4}\le\sum_{l<n}\Delta_l\max_p\sum_{i\le l<j}
 \left(2\Re(\overline{C_{p,ij}}K_{ij})+d_{ij}|C_{p,ij}|^2\right)
 -\frac{\|K\|_F^2}{2}+o(1).
$$
积分可恢复整个区间，因为 $p=0$ 给出零。用 $2\Re(\bar x y)\le d|x|^2+|y|^2/d$，只在 $d=d_{ij}>0$ 时使用。每对 $i,j$ 跨过的区间总长为 $d_{ij}$，故含 $K$ 的项被抵消。写 $C_p=S^{1/2}F_p S^{1/2}$，$0\preceq F_p\preceq I$，每行非对角模平方和至多 $1/4$。于是
$$
 \frac{T-E}{h^4}\le\frac{\mathcal L}2+o(1),\quad
 \mathcal L=\sum_{l<n}\Delta_l\sum_{i\le l}\max_{j>l}\lambda_i\lambda_j d_{ij}.
                                                                    \tag{J2}
$$
余项与维度无关。