# 多个秩的误差可由同一组三张对角矩阵控制

## 1　记号

在实数域或复数域上取 $A,B,C$，尺寸依次为 $p\times q,q\times s,s\times p$。本文矩阵范数均为 Frobenius 范数，星号表示共轭转置。记
$$
 \begin{gathered}
 n=\min(p,q,s),\qquad \rho=|\operatorname{tr}(ABC)|,\qquad
 L=\|BC\|_F,\qquad K=\|AB\|_F\|CA\|_F,\\
 e_m(U)=\min_{\operatorname{rank}V\le m}\|U-V\|_F
   =\left(\sum_{i>m}\sigma_i(U)^2\right)^{1/2}.
 \end{gathered}
$$
奇异值按非增顺序排列。末式可由投影看出。投到近似矩阵的列空间后至多保留前 $m$ 个奇异值的平方和，因为每个左奇异向量的投影长度平方至多为 1，总和至多为 $m$。截断奇异值分解达到这个上限。

## 2　同时控制定理

任选分界 $0=m_0<m_1<\cdots<m_b=n$。在每个连续块 $m_{j-1}<i\le m_j$ 内，把 $BC$ 的奇异值换成该块的均方根，所得数列记为 $d_i$。有一组非负、非增、块内常数的 $s_i$，同时满足
$$
 \begin{gathered}
 \sum_i s_i d_i=\rho,\qquad \sum_i s_i^2 d_i\le K,\\
 \sum_{i>m_j}s_i^2\le e_{m_j}(A)^2,\qquad
 \sum_{i>m_j}d_i^2=e_{m_j}(BC)^2\qquad (0\le j\le b).
 \end{gathered}                                                   \tag{St1}
$$
最后一项直接来自分块定义，因 $BC$ 的秩至多为 $n$。只关心一个中间秩时，用两块即可。取所有整数为分界时，整个 $BC$ 奇异值序列保持不变。

## 3　如何实现

将 $s_i,\ c\sqrt{d_i},\ c^{-1}\sqrt{d_i}$ 分别写在三个原尺寸矩阵的前 $n$ 个对角位置，其余补零。所得 $AB,CA$ 的范数分别为 $c\sqrt{\sum s_i^2d_i}$ 与 $c^{-1}\sqrt{\sum s_i^2d_i}$。当 $\rho>0$，取 $c^2$ 等于原来两范数之比，二者都不会增加。若 $\rho=0$，直接取全部 $s_i=0$。

该构造保留 $BC$ 在给定分界处的误差。它没有要求 $B,C$ 本身的误差不增。将 $A,B,C$ 循环置换时，须为新目标重新选择对角矩阵。