# 每个圈都限制同一批特征值

## 1　精确公式

令 $r$ 为 $n$ 及所有观测段允许正值的项数中的最小值。若 $r=0$，则 $V=0$。否则令 $F_0=0$，对 $1\le j\le r$ 定义
$$
 \begin{gathered}
 F_{O,j}=\frac{1}{w_O}\sum_{a=1}^j\sum_{e\in O}\log b_{ea},
 \qquad F_j=\min_O F_{O,j},\qquad \lambda_j=\exp(F_j-F_{j-1}),\\
                       V=\sum_{j=1}^r\lambda_j .                \tag{Cy2}
 \end{gathered}
$$
最后一行是本章与下一章证明的结论。每个 $F_{O,j}$ 在整数点上斜率非增，逐点最小值也有这个性质。事实上，取在中点实现最小值的圈，再用它两侧的值分别盖住相邻的最小值即可。因此 $\lambda_j$ 非增。先取各圈的累积值再比较，不能直接将每一步的最小值相乘。

## 2　上界

各个 $T_i$ 有相同的非零特征值及其代数重数。这来自 $\det(I+XY)=\det(I+YX)$，对矩形因子也成立。按模长降序记特征值的模为 $z_j$，不足补零。每圈从顶点 $i$ 出发，得到 $T_i^{w_O}$。其秩至多是每个参与段的秩，非零特征值个数还受 $n$ 限制。故至多 $r$ 个 $z_j$ 非零。

对线性变换取第 $j$ 外幂，奇异值是原奇异值按 $j$ 个不同指标所作的乘积，由奇异值分解可见。方阵外幂的特征值有相同的乘积规则，用复三角化即可验证。因此外幂的算子范数次乘性给出
$$
         \prod_{a\le j} z_a^{w_O}
            \le\prod_{a\le j}\sigma_a(T_i^{w_O})
            \le\prod_{a\le j}\prod_{e\in O}b_{ea}.             \tag{Cy3}
$$
所以 $\sum_{a\le j}\log z_a\le F_j$，零值记为负无穷。对实数 $b$，将所有前缀和分别减去 $jb$ 并取最大值，含空前缀，得到
$$
             \sum_j(\log z_j-b)_+\le\sum_j(\log\lambda_j-b)_+ .
$$
乘以 $\exp(b)$ 在实轴上积分。因为 $\int_{-\infty}^x(x-b)e^b\,db=e^x$，有 $\rho\le\sum z_j\le\sum\lambda_j$。取等时两条分段线性函数处处相同，拐点及重数相同，所以 $z_j=\lambda_j$，全部非零特征值也必同相。