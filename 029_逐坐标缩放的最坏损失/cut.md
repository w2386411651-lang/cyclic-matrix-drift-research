# 一次切分同时服务所有观测段

## 1　可分给第二个坐标的量

对任意连续真子段 $J$，设 $S_J=\sum_{i\in J}X_i$，$a_J=\operatorname{tr} S_J$，$p_J=\operatorname{tr} S_J^2$。用约化后的实际乘积定义
$$
 \lambda_J=\lambda_{\max}(S_J),\qquad
 \ell_J=-h^{-1}\log\sigma_n(P_J),\qquad
 r(J)=a_J-\max(\lambda_J,\ell_J).
$$
空段以上各量为零。行列式模为 $e^{-h a_J}$，各奇异值至多为 1，故 $\ell_J\le a_J$。拼接相邻段时，$\ell$ 由逆矩阵范数的次乘性而次可加，$\lambda$ 也次可加。于是 $r$ 非负且超可加，往一端添上一步 $i$ 时增量介于 0 和 $a_i$ 之间。

将段内可能出现的 $U$ 移到右端，一部分 $X_i$ 因此被酉共轭。换后的和 $S'_J$ 满足 $\|S'_J-S_J\|_*\le2za_J$，星号表示核范数。去掉末端酉矩阵后，逆乘积为 $I+h S'_J$ 加上范数至多 $h^2a_J^2e^h/2$ 的余项。因此
$$
       \ell_J\le\lambda_J+\varepsilon a_J,\qquad \varepsilon=2z+h .
$$

## 2　明确的分配办法

对每一长度 $d$ 的段 $W$，在所有前后切分 $W=PQ$ 中取最小值，允许空段。令
$$
 R=\max_W\min_{W=PQ}\{r(P)+r(Q)\},\qquad q=R/2 .
$$
取达到最大值的 $W_0$。在其每个前缀 $J$ 规定累计和 $2x(J)=\min(R,r(J))$，相邻差给出 $2x_i$，段外取零。于是 $0\le2x_i\le a_i$，$\sum x_i=q$。后缀也满足 $2x(Q)\le r(Q)$，因为 $R\le r(P)+r(Q)$。任一等长段与 $W_0$ 的交在 $W_0$ 中是前缀、后缀或二者的不交并，允许空集或整段。这些部分也是该等长段的连续子段。由超可加性，
$$
 2x(W)\le r(W),\qquad
 p_W\ge\tfrac12(a_W-2q)_+^2-\varepsilon a_W^2 .                 \tag{T3}
$$
第二式来自每个切分的 $\lambda_P+\lambda_Q\le\sqrt{2p_W}$，因为 $\operatorname{tr}(S_PS_Q)\ge0$。故 $2q\ge a_W-\sqrt{2p_W}-\varepsilon a_W$，平方即得。