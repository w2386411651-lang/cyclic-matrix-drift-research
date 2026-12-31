# 一行放在端点要付出多少代价

## 1　中心少了一行

取两端各自的 $|x|<H$，共含 $K$ 行。中心剩下 $[1+H\epsilon,r-H\epsilon]$，对数长度为 $\ell=L-H(1+1/r)\epsilon+O_H(\epsilon^2)$。在 (B7) 中可用
$$
 n\le G-K,\qquad M\le G+m-1-K.
$$
先用 (B6)、(B7) 得 $K=O_H(1/\epsilon)$。具体地，中心代价至少为 $rA\ell^2/(G+m-1-K)$，允许 $O(\epsilon^{7/2})$ 的误差。展开得中心代价至少为
$$
 rAL^2\epsilon^2+\epsilon^3
 \left[rAL^2\epsilon K-2rkH\left(1+\frac1r\right)\right]
 +o_H(\epsilon^3).
$$

## 2　合并三笔代价

由 (B11)，方括号中计数项在极限中至少贡献各端的 $rk^2\int_{-H}^H dx/\phi_b$。还须加上内侧被截掉的积分 $r\int_0^H\phi_b\,dx/b^2$ 和 (B10) 中的能量。用平均平方不小于平均的平方及弱下半连续性，将各端的常数扣回内侧后得到非负平方。令 $H\to\infty$，有
$$
 \liminf\frac{\Delta-rAL^2\epsilon^2}{\epsilon^3}
   \ge\sum_{b=1,r}\mathcal I_b(\phi_b),                              \tag{B12}
$$
$$
 \frac{\mathcal I_b(\phi)}r=
 \int_{\mathbb R}\frac{(\phi'-2x_-/b)^2}{4b}\,dx
 +\int_{-\infty}^0\frac{k^2}{\phi}\,dx
 +\int_0^\infty\frac{(\phi/b-k)^2}{\phi}\,dx .
$$
先沿达到左侧下极限的子列提取第 07 节的局部极限。此处只放宽约束，尚未要求每条曲线都能生成可行表。