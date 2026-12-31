# 有多少损耗可以留在原位

## 1　直接在实际乘积上分层

从 $p$ 起的 $d$ 步后接缺口 $G$。设 $R_i$ 是这圈中第 $i$ 步前的前缀乘积。定义
$$
 Z_i^p=R_i(I-e^{-2hX_i})R_i^*/(2h),\qquad Z_G^p=\sum_{i\in G} Z_i^p.
$$
逐项相消得 $\sum_i Z_i^p=B_p$，$B_p-Z_G^p=(I-P_WP_W^*)/(2h)$，后者降序谱记为 $\mu$。因 $\|R_i-I\|_{\rm op}=O(h)$，有 $\|Z_i^p-X_i\|_*=O(h)a_i$。记 $\Pi_j^p$ 是 $B_p$ 的前 $j$ 项投影，逆只取在支撑上。于是
$$
 \sum_{\ell\le m}(b^p_\ell-\mu_\ell)\ge\sum_{i\in G}\sum_{j\le m} w^p_{ji},
 \qquad w^p_{ji}=(b^p_j-b^p_{j+1})\operatorname{tr}(B_p^+\Pi_j^p Z_i^p).
$$
末项后补零。令 $F=I-(B_p^+)^{1/2}Z_G^p(B_p^+)^{1/2}$。对同谱的 $F^{1/2}B_pF^{1/2}$ 按谱隙分层，$j\le m$ 用该层全迹，余层用 $m$ 乘谱隙，即得上式。

## 2　固定有限多个正谱隙

补零后取子列使 $\lambda_j\to l_j$。对有限多个 $l_j>l_{j+1}$，把 $w^p$ 中 $B_p,Z_i^p$ 换为 $S,X_i$，得到 $w_{ji}$，其和为 $j\Delta_j$。误差一致为 $o(1)a_i$，因为投影乘逆在固定正谱隙两侧可用同一连续函数表示，再用多项式一致逼近。取 $y_{ij}=(w_{ji}/j-\epsilon a_i)_+$，$\epsilon\to0$ 足够慢，使其不超过任一 $w^p_{ji}$。其余轴取零。

各轴总量向下截至 $L_j/h$，只损失 $o(1)$，因 $v_j=\lambda_j+O(h)$，这由各前缀误差 $O(h)$ 及凹上包得到。逐渐纳入所有正隙，因 $l_j\le1/j$，由对角选取可使 $\sum y_{ij}=\lambda_1+o(1)$。