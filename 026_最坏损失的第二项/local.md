# 同一组对角因子怎样适应每个窗口

## 1　起点误差的结论

$R$ 的二阶项与 $-hS$ 的交换子为 $O(h^3\delta)$。结合上页的消去及 $Q_0-I=O(h)$，展开平方得 $\|B_p-B_0\|=O(h^2(\delta+h)+\|K_0\|_F)$。这个界也控制 $v-b^0$，因为原凹前缀加上统一的误差上界仍是凹上界。由等和，$\psi'$ 的振幅为 $O(h^2(\delta+h))$，故对 $\|K_0\|_F$ 配方得
$$
                       T-E(v)\le O(h^4(\delta+h)^2).              \tag{R2}
$$

## 2　只在末两轴保留局部损耗

从 $p$ 起的窗口后接缺口 $G$。记 $R_i^p$ 为从 $p$ 到第 $i$ 步前的乘积，令
$$
 Z_i^p=R_i^p(I-e^{-2hX_i})(R_i^p)^*/(2h)=X_i+O(h)a_i .
$$
这些正矩阵之和为 $B_p$，窗口的归一化平方亏损矩阵为 $B_p-Z_G^p$，下标集合表示求和。定义
$$
 d_p(F)=\operatorname{tr} Z_F^p-\lambda_{\min}(B_p)
                       +\lambda_{\min}(B_p-Z_F^p).
$$
这是前 $n-1$ 项之和的减少量。取降序 $w$ 主序支配 $v$，和相同。用 $y_{ij}\ge0$ 表示只放在末两轴的量。记 $Y_j=\sum_i y_{ij}$，$y_j(G)=\sum_{i\in G}y_{ij}$。若
$$
 \begin{gathered}
 Y_j\le L_j/h,\quad L_j=-\log\psi(w_j),\qquad
 \sum_j y_j(G)\le\operatorname{tr} Z_G^p,\\
 \min\{y_{n-1}(G),\,w_{n-1}-w_n+y_n(G)\}\le d_p(G),
 \end{gathered}                                                       \tag{R3}
$$
则取每步负对数 $hy_{ij}+(L_j-hY_j)/d$。窗口第 $j$ 轴的平方亏损至少为 $w_j-y_j(G)$，因 $(1-e^{-2ht})/(2h)$ 导数至多为 1。前 $n-2$ 轴未扣减。排除末轴或倒数第二轴即得所需的第 $n-1$ 阶。全和也足够。这保证每个平方尾和限制。