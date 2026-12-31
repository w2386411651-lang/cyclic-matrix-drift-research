# 一次分配满足全部秩的预算

## 1　分开两类观测圈

设 $2d\le k+1$。记 $v_j=\min_{\alpha_C<1} c_{C,j}$，其中包括单步圈。将 $\alpha_H\ge1$ 的圈称为第二类。若没有第二类圈，由 (L4)、(L16) 即得 $V\le100k^4D$。否则令
$$
 Z=\min_{H:\alpha_H\ge1}\sum_{j=1}^n\min(v_j,c_{H,j}),\qquad
 E_i(l)^2=\sum_{j=l+1}^n b_{ij}^2 .
$$
第 09 章表明所有第一类圈加任意一个第二类圈满足 (L16)，故 $V\le100k^4Z$。以下证明 $D\ge Z/4$，从而 $R\le400k^4$。

取最小的正整数 $r\le n$，使某第二类圈 $H$ 满足
$$
 B_H(r)=(r+1)^{1-\alpha_H}\prod_{i\in H}^{\rm obs}E_i(r)^{1/w_H}\le Z/2.
                                                                    \tag{L23}
$$
这里 $B_H$ 为辅助函数。$B_H(n)=0$，且 $B_H(0)\ge\sum_j c_{H,j}\ge Z$，由 Hölder 及 $1/\alpha_H\le1$ 可得。记 $S_l=\sum_{j\le l}v_j$，超出 $n$ 补零。则 $S_{r+1}\ge Z/2$。否则 $j>r$ 时 $v_j< Z/(2(r+1))$，对触发 (L23) 的圈取 $\alpha=\alpha_H$，有
$$
 \sum_{j>r}\min(v_j,c_{H,j})
 \le\left(\frac{Z}{2(r+1)}\right)^{1-1/\alpha}
     \big((r+1)^{\alpha-1}B_H(r)\big)^{1/\alpha}\le Z/2 .
$$
这里用 $\min(v,c)\le v^{1-1/\alpha}c^{1/\alpha}$ 以及 Hölder。再加 $S_r<Z/2$ 与定义矛盾。

## 2　从后面的坐标转移平方预算

若 $r\ge3$，取 $l=\lceil(r+1)/2\rceil<r$，则 $S_l\ge Z/4$。前 $l$ 个位置先各分配 $q_j=1/r$，剩余 $1-l/r$ 按 $(v_j-Z/(2r))_+$ 的比例追加，全零时均分。把原 $b_{ij}^2$ 在前 $l$ 个位置增加 $q_j E_i(r-1)^2$，其余位置清零。这只把第 $r$ 项及以后的质量移到更早的位置，故各尾和不增。

第一类圈的值至少为 $v_j$。第二类圈用 (L23) 的最小性，得到至少 $q_j Z(q_j r)^{\alpha_H-1}/2\ge q_j Z/2$。用 (L4) 得
$$
 D\ge\min\left(S_l,\ \sum_{j\le l}\min(v_j,Z/(2r))+(1-l/r)Z/2\right)\ge Z/4 .
$$
前一步来自按缺口比例补足。末步若 $v_1\ge Z/(2r)$ 用 $l-1\le r/2$，否则直接用 $S_l$。

若 $r=1$，第一位置取 $E_i(0)$，其余清零，使用 $v_1\ge Z/4$。若 $r=2$，前两位置的平方取 $b_{i1}^2+E_i(1)^2/2$ 和 $E_i(1)^2/2$，其余清零。第二类两项均至少为 $Z/4$，第一类分别至少为 $v_1,v_2/2$，又 $v_1+v_2/2\ge S_3/2\ge Z/4$。证毕。