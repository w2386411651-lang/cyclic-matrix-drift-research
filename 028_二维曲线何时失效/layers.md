# 哪些损耗可以放回原位置

## 1　按特征值的间隙分层

在 $S$ 的特征基中，取 $F_i\succeq0$，使 $X_i=S^{1/2}F_i S^{1/2}$ 且 $\sum F_i=I$。在支撑上取逆平方根，两边乘 $X_i$，零空间的单位阵任意分配给一步。记 $P_r$ 为前 $r$ 个坐标的投影，$\lambda_{n+1}=0$。写
$$
 S=\sum_{r=1}^n\Delta_rP_r,\qquad
 \Delta_r=\lambda_r-\lambda_{r+1},\qquad
 w_{ri}=\Delta_r\operatorname{tr}(P_r F_i).
$$
第 $r$ 层总量为 $r\Delta_r$，第 $i$ 步总量为 $a_i$。$S_W$ 与 $F_W^{1/2}S F_W^{1/2}$ 同谱。对后者按层求前 $j$ 项特征值之和的上界。$r\le j$ 时用整层的迹，$r>j$ 时用 $F_W\preceq I$，故
$$
 \sum_{\ell\le j}\mu_\ell
 \le\sum_{r\le j}\Delta_r\operatorname{tr}(P_rF_W)
             +j\sum_{r>j}\Delta_r
 =\Lambda_j-\sum_{r\le j}\sum_{i\in G}w_{ri}.                  \tag{U5}
$$

## 2　按可容纳的坐标分配

第 $r$ 层的量只允许保留在第 $r$ 至 $n$ 个坐标中。每个坐标 $\ell$ 的容量为 $\lambda_\ell$。保留意味着不改变该笔量原来的步骤位置，超出容量的部分均匀分配给全圈。若 $y_{i\ell}$ 是留在第 $i$ 步第 $\ell$ 轴上的量，则
$$
 \sum_{\ell\le j}\sum_{i\in G} y_{i\ell}
       \le\sum_{r\le j}\sum_{i\in G}w_{ri}.
$$
从 $r=n$ 向下依次填满可用容量，最少需要均摊的总量是
$$
 \beta=\max_j\left(\sum_{r\ge j}r\Delta_r-\sum_{\ell\ge j}\lambda_\ell\right)
       =\max_j (j-1)\lambda_j\le1-1/n .                          \tag{U6}
$$
理由是处理第 $j$ 层时，先前各层要么已决定必须移走的总量，要么可用位置再次填满，新移走的累计量等于该后缀的供给减容量。两者取大正好递推得到最大值。任意分配也都必须移走每个后缀的超额。最后用 $j\lambda_j\le1$。