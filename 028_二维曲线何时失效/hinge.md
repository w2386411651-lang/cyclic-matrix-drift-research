# 不假设最小特征值间隙

## 1　避开短区间

取 $\tau=\sqrt h$。在 $[0,1]$ 去掉所有距某个 $\lambda_i$ 至多为 $\tau$ 的点。去掉部分总长度为 $O(\sqrt\tau)$，因为超过 $\sqrt\tau$ 的特征值至多有 $1/\sqrt\tau$ 个，其余都靠近 0。由 $H_t(B)=\max_{0\preceq P\preceq I}\operatorname{tr}P(B-tI)$，去掉部分对 (U10) 中积分的贡献为 $O(h^2\sqrt\tau)$。

其余 $t$ 取 $\Pi=\mathbf{1}_{S>t}$，$P=\mathbf{1}_{B_r>t}$，这里符号表示谱投影。由最优性，
$$
 \tau\|P-\Pi\|_F^2\le\operatorname{tr}(\Pi-P)(S-tI)
 \le\operatorname{tr}(P-\Pi)(B_r-S)\le O(h).
$$
左边在 $S$ 的特征基展开，前后两块分别累加 $1-P_{ii}$ 和 $P_{ii}$。因此
$$
 H_t(B_r)-H_t(B_0)\le\operatorname{tr}\Pi(B_r-B_0)
                   +O(h^2\sqrt{h/\tau}).
$$
上式只用算子范数不超过 Frobenius 范数。由此余项在除以 $h^2$ 后仍一致趋于零。

## 2　跨越分界的每一对只计一次

在 $\lambda_{l+1}<t<\lambda_l$，(U11) 中记 $d_{ij}=\lambda_i-\lambda_j>0$。用
$$
 2\Re(\overline{C_{ij}}K_{ij})+d_{ij}|C_{ij}|^2
       \le |K_{ij}|^2/d_{ij}+2d_{ij}|C_{ij}|^2 .
$$
右侧非负，可对完整区间积分。对固定 $i<j$，跨越它们的区间长度总和为 $d_{ij}$。故 $K$ 项合计至多 $\|K\|_F^2/2$，被第 12 节末尾的扣项抵消。

写 $C=S^{1/2}F S^{1/2}$，$0\preceq F\preceq I$。由 $\|F-I/2\|_{\mathrm{op}}\le1/2$，每行非对角元的模平方和至多 $1/4$。逐行估计剩余项，在 (U10) 中得到
$$
 T-D\le\eta h+\tfrac12h^4\mathcal L(\lambda)+o(h^4),\qquad
 \mathcal L=\sum_{l<n}(\lambda_l-\lambda_{l+1})
       \sum_{i\le l}\max_{j>l}\lambda_i\lambda_j(\lambda_i-\lambda_j).
                                                                    \tag{U12}
$$
所有估计只用了 $\sum\lambda_i=1$ 和一致的范数界。