# 从单个观测圈构造一个迹的近似

## 1　要证明的比较

仍用实际奇异值 $b_{ij}$ 和 (L5) 前定义的 $c_{C,j}$。设 $\mathcal C$ 是一族两两有公共顶点的简单圈，不需要有全体公共顶点。第 07 至 09 章将证明
$$
          |\operatorname{tr}T_0|\le 100 k^4
              \sum_{j=1}^n \min_{C\in\mathcal C} c_{C,j}.        \tag{L16}
$$
这里矩阵只需满足单步收缩。各圈分别给出 (L5) 不能推出 (L16)，还需用到原始因子在公共顶点的衔接。

固定 $t>0$ 和圈 $C$，记 $r$ 为 $c_{C,j}>t$ 的项数。先考虑 $r<n$。每条观测弧可用秩至多 $r$ 的矩阵近似，算子范数误差至多 $b_{i,r+1}$，单步弧用零矩阵近似，误差至多 1。对任一段路径，把其矩阵乘积换为各自余项的乘积。逐项替换可见差的秩至多为路径上观测弧数乘 $r$，余项乘积的范数至多为误差上限的乘积。特别地，从圈内任一顶点 $v$ 走完整个圈有
$$
        T_v^{w_C}=H+E,\qquad \operatorname{rank}H\le kr,\qquad
        \|E\|_{\rm op}\le t^{w_C}.                               \tag{L17}
$$

## 2　使整圈和局部路径同时可控

对每个顶点定义正定矩阵和相似变换
$$
 G_v(t)=\sum_{j=0}^{k-1}t^{-2j}(T_v^j)^*T_v^j,\qquad
 X_v(t)=G_v(t)^{1/2}T_vG_v(t)^{-1/2}.                           \tag{L18}
$$
记 $\|x\|_{v,t}^2=x^*G_v(t)x$。设 $w=w_C\le k$，限制在 $HT_v^{k-w}x=0$ 的子空间。由 (L17)，$\|T_v^k x\|\le t^w\|T_v^{k-w}x\|$。把和式移一位得 $\|T_v x\|_{v,t}^2\le2t^2\|x\|_{v,t}^2$。故 $X_v(t)$ 中奇异值严格大于 $\sqrt2 t$ 的部分秩至多为 $kr$。

任一路径矩阵 $B$ 从 $v$ 写到 $u$，满足 $T_vB=BT_u$。若 $B=H_B+E_B$，则同时要求 $H_BT_u^j x=0$ 对 $0\le j<k$ 成立，余维至多 $k\operatorname{rank}H_B$。在此子空间上 $\|Bx\|_{v,t}\le\|E_B\|_{\rm op}\|x\|_{u,t}$。因此 $G_v^{1/2} B G_u^{-1/2}$ 在同一误差下只需至多 $k\operatorname{rank}H_B$ 的近似秩。

## 3　取迹

记 $F_v(t)$ 为 $X_v(t)$ 中奇异值大于 $\sqrt2t$ 的部分的迹。余项范数至多 $\sqrt2t$。若 $r=n$，则 $\operatorname{rank}T_v\le n$，直接有 $|F_v(t)-\operatorname{tr}T_v|\le\sqrt2nt$。这也处理了矩形矩阵可能有第 $n+1$ 个非零奇异值的情形。