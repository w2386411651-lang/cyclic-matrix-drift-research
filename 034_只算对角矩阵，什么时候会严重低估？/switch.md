# 用一个幂零矩阵比较两个起点

## 1　同圈两点的比较

固定上一章的 $C,t,r$。对圈上不同顶点 $v,u$，将证明
$$
                  |F_v(t)-F_u(t)|\le 8k^3rt .                 \tag{L19}
$$
若 $r=n$，由上一章末尾直接得证。否则记 $w=w_C$，取 $X=X_v(t)/t,\ Y=X_u(t)/t$。把圈沿两点分成互补路径，路径矩阵按 (L18) 分别作左右变换。第 07 章给出两个近似，其误差上限的乘积至多为 $t^w$，两个近似的秩之和至多为 $k^2r$。把两误差上限分别增到正数，使乘积等于 $t^w$，再将路径矩阵分别除以对应上限，所得 $B,C'$ 满足
$$
     XB=BY,\quad YC'=C'X,\quad BC'=X^w,\quad C'B=Y^w .        \tag{L20}
$$
以 $X_0,Y_0$ 记删去奇异值大于 $\sqrt2$ 的部分后所得余项，各删去的秩至多为 $kr$。以 $B_0,C'_0$ 记两条路径删去近似后的余项，范数至多为 1。两起点原迹相同，只需估计 $|\operatorname{tr}X_0-\operatorname{tr}Y_0|$。

## 2　多次绕行的情形

若 $w\ge2$，取 $\omega=e^{2\pi i/w}$，在一个 $X$ 空间及 $w-1$ 个 $Y$ 空间的直和上，令
$$
 \begin{gathered}
  M=\operatorname{diag}(X,\omega Y,\ldots,\omega^{w-1}Y),\qquad N=M+S,\\
  S_{0,1}=B,\quad S_{j,j+1}=I\ (1\le j\le w-2),\quad S_{w-1,0}=-C' .
 \end{gathered}                                                   \tag{L21}
$$
其余块为零。由 (L20)，$SM=\omega MS$，且 $M^w+S^w=0$。因此 $N^w=0$。确实，$(M+S)^a$ 中 $M^{a-j}S^j$ 的系数满足 $c_{a+1,j}=\omega^j c_{a,j}+c_{a,j-1}$。由递推或代入验证，它在 $0<j\le a,\ j<w$ 时等于 $\prod_{l=0}^{j-1}\frac{1-\omega^{a-l}}{1-\omega^{l+1}}$，取 $a=w$ 时为零。

在 $N$ 中换入四个余项得 $N_0$。有 $\|N_0\|_{\rm op}\le\sqrt2+1$，$\operatorname{rank}(N-N_0)\le wkr+k^2r$。对两者的 $w$ 次幂作差并逐项展开，故 $\operatorname{rank}N_0^w\le2k^3r$。非零特征值总数不超过这个秩，且 $\operatorname{tr}N_0=\operatorname{tr}X_0-\operatorname{tr}Y_0$。乘回 $t$ 即得 (L19)。

## 3　只绕一圈

若 $w=1$，$X_0-B_0C'_0$ 和 $Y_0-C'_0B_0$ 的秩都至多为 $kr+k^2r$，范数都不超过 $\sqrt2+1$。两个余项乘积的迹相同，故 (L19) 也成立。