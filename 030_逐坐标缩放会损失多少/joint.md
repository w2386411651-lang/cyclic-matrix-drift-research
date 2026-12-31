# 共同测量下，混合坐标也不能消除差距

## 1　接近最优要求两组几乎分开

定义向量 $v$，前 $r$ 项为 $3t/2$，接下来的 $r$ 项为 $t/2$，其余为零。展开平方，用前一节的两个前缀下界，
$$
 \begin{aligned}
 \|u-v\|_2^2+S
  &=(5+2a)rt^2-t\sum_{j\le2r}u_j-2t\sum_{j\le r}u_j\\
  &\le [2a+(3C+11)t]rt^2=:W .
 \end{aligned}                                                     \tag{R7}
$$
若 $p=|I\cap J|$，则前 $2r$ 项中至少 $p$ 个落在并集以外。这些项满足 $t^2/4\le(u_j-v_j)^2+t u_j$，故 $pt^2/4\le W+tJ_0\le2W$。从而
$$
     Z\le2W+(9/2)pt^2\le38W.
$$
在 $z_j<1/2$ 处，$2u_j^2\le3(u_j-v_j)^2$，因为 $u_j>1/2$ 且 $v_j\le3t/2$。于是 $G\le CS+3W$。由 (R6) 得
$$
 (1/4-a)rt^2\le G+Z\le(C+41)W\le(3/64)rt^2 ,
$$
矛盾，(R5) 得证。

## 2　选取块数

给定 $b=1-e^{-B}\le t_0/2$，取 $r=\lceil nb/(2t_0)\rceil$ 及 $t=nb/(2r)$，其中 $B>0$。有 $r\le\lfloor n/2\rfloor$、$t\le t_0$ 且 $V\ge T\ge ne^{-B}$。因此
$$
 \frac VD-1\ge\frac{art^2}n
    =\frac{anb^2}{4r}\ge\frac a8\min(nb^2,2t_0 b).
$$
这里用 $\lceil x\rceil\le2\max(1,x)$。这给出对所有 $n\ge2$ 一致的下界。只使用一个正秩 $n-r$，且只用了两种二阶非单位块。