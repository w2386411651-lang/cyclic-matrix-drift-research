# 换轴能省下多少，又要付出多少

## 1　对缺口作覆盖

只需考虑 $V-D\le\eta h$，否则下界已足。由 (R11)，$E_0=O(\eta)$，$y_n\le v_n+E_0$，且 $y-v=O(\epsilon)$，最后一式用 $v\cdot(y-v)\ge0$。取以特殊位置开始的 $n$ 个不交缺口，其余空弧用不超过 $1/\eta$ 个纯缺口覆盖。

在特殊缺口中，窗口前 $n-1$ 大亏损至少为 $1-\mu-O(h)$。故排除的坐标必有 $y_j\le\mu+Ch$。前 $n-1$ 轴中满足此条件的数目记为 $s$，固定 $C$ 足够大。其余 $n-1-s$ 轴每次必选，合计减少至多 $\mu-y_n+O(h)$。纯缺口总减少至多 $E_0$。由 U 第 06 节的覆盖式，每轴减少量之和至少 $z_j^2 y_j$，因此
$$
 E_0/\eta\ge1-y_n-s\mu-n(\mu-y_n)-O(h)
             =(n-1)y_n-s\mu-O(h).                              \tag{R12}
$$

## 2　用平方和抵消换轴收益

记 $e=\mu-y_n$，$d_*=(n-1)\tau$，则 $e\ge d_*-O(h)$。$s=n-1$ 会使总和过小，故 $s\le n-2$。若 $s\ge1$，对其余 $n-1-s$ 轴用平方和下界，平方差在 $\mu$ 处展开，线性贡献 $\mu E_0\ge0$，得
$$
 \begin{aligned}
 \tfrac12(\|y\|^2-\|v\|^2)
 &\ge \tfrac12\left[(1+1/(n-1-s))e^2-(1+1/(n-1))d_*^2\right]-O(h\epsilon)\\
 &\ge sK\tau^2+n\tau(e-d_*)_+-O(h\epsilon).
 \end{aligned}
$$
因 $K\tau^2-\mu\rho\gg h\epsilon$，足以抵消 (R12) 中 $s\mu\rho$ 及误差。若 $s=0$，直接分部求和，平方代价至少为 $(v_{n-1}-v_n)(v_n-y_n)_+$。两种情形均能抵消 $(n-1)\rho(b-y_n)_+$ 到 $O(h\rho)$。由 (R11) 得 $(V-D)/h^2\ge(n-1)b\rho-O(h\rho)$。因 $n/D\ge1$，即证 (R1)。