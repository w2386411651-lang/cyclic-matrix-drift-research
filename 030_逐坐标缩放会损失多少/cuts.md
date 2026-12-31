# 用阈值切分酉矩阵

## 1　一个精确的平均公式

令 $P_t=\operatorname{diag}(1_{h_i\ge t})$，$\delta_t Z=ZP_t-P_t Z$，$W_t=\delta_t U$。随机取正奇数 $m$，概率为 $L^m/(m!\sinh L)$。给定 $m$，在 $[-L,0]$ 独立均匀取 $m$ 个阈值 $t_1,\ldots,t_m$。逐元相乘后取平均，每个阈值给出 $(h_j-h_i)/L$ 这一因子。由双曲正弦级数，
$$
               W=\mathbb E[\delta_{t_m}\cdots\delta_{t_1}U].
$$
每个样本只保留同时跨过全部阈值的条目。因 $m$ 奇，其符号与首个阈值相同。即样本为 $W_{t_1}$ 在高度小于最小阈值或不小于最大阈值的坐标上的双边压缩。其算子范数至多为 1。

## 2　单个切分一定成对

把 $U$ 按 $P_t$ 和补空间分块为 $\left(\begin{smallmatrix}E&F\\G&H\end{smallmatrix}\right)$。则 $FF^*=I-EE^*$，$G^*G=I-E^*E$，故 $F,G$ 的非零奇异值相同。$W_t$ 的非零奇异值因此出现两次，且若定义 $\mathcal F(Z)=\sum_i f(\sigma_i(Z))$，则
$$
        n-\mathcal F(W_t)=\|E\|_*+\|H\|_*\ge|\operatorname{tr}U|.
$$
这里星号范数为奇异值之和。即得 $|\operatorname{tr}U|\le n-2f(\|W_t\|_{\rm op})$。由上一节压缩和期望公式，有 $\|W\|_{\rm op}\le\mathbb E_t\|W_t\|_{\rm op}$。利用 $f$ 凸且递增就得到 (S2)。

## 3　保留二次项的代价

函数 $\mathcal F_0(Z)=\mathcal F(Z)-\|Z\|_F^2/2$ 在收缩上凸，且受双边压缩不增。事实上 $f(t)-t^2/2$ 展开为系数非负的偶次幂级数，每项对应 Schatten 范数的相应次幂，边界由连续性得到。故 $\mathcal F_0(W)\le\mathbb E_t\mathcal F_0(W_t)$。

逐元看 $\mathbb E_t W_t$ 的系数为 $(h_j-h_i)/L$，与 $W$ 的系数同号且绝对值不小于后者。故 $\Re\langle W,\mathbb E_tW_t\rangle\ge\|W\|_F^2$。展开平方得
$$
 \mathcal F(W)+\tfrac12\mathbb E_t\|W-W_t\|_F^2
              \le\mathbb E_t\mathcal F(W_t)\le n-|\operatorname{tr}U|. \tag{S3}
$$