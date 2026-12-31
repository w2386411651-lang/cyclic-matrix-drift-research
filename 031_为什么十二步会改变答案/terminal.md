# 末秩之后是否还需要多一条圈

## 1　相邻项的费用

记当前末秩为 $m$。若考察的 $j\le\nu L$，则 $u_{a_j}/m_1\le3Y e^{2j}$。故到新秩的费用，不计 $16k^2$，至多
$$
 \begin{aligned}
 \frac Nm\log(2u_{a_j}/m_1)
 &\le 2P^r(\log(6Y)+2)+4A^6Nx/F\\
 &\le x/A^{18},
 \end{aligned}                                                   \tag{P9}
$$
末步用 $Y>A^{47}$、$\log(6Y)+2\le2\sqrt Y$ 及 $N/F\le2\epsilon$。若新秩已不小于 $N$，因 $K(N)\le u_{a_j}$，就此完成最后一项。

其余停止情形均有 $(N/m)J\le x/A^{18}$。上章第一节直接转来时用 $m=m_1$ 及 $J\le Y/A^{20}$。若因 $j>\nu L$ 而停，则 $2A^6xm/F>\nu L-1$，故 $xm/F\ge L/A^8$，再用 $J\le AL$ 和 $N/F\le2\epsilon$。

## 2　最后一个空档

因 $\log(2K(N)/m_1)\le J+G$，若 $G\le A^8J$，最后一项至多 $2x/A^{10}$。若 $G>A^8J$ 且 $u_*\ge N$，则 $K(N)\le u_*<F$，最后一项至多 $x/A^{18}$。

否则 $h_*<N/F\le2\epsilon$。若 $xm/F\ge G/A^6$，直接用 $(N/m)G\le2A^6\epsilon x$。余下 $xm/F<G/A^6$，由 (P6) 有 $xh_*\ge G/A^3$，故 $m<u_*<N$。全部已选圈均满足 (P6) 的不交条件，包括 $xh_v\le A^{-6}$ 的总量圈。因此可把星号圈与秩 $u_*$ 追加到末尾，新费用至多
$$
 \frac Nm J+\frac{N}{u_*}(J+G)\le 2x/A^{18}+2A^3\epsilon x .
$$

## 3　代回原预算

综上，至多 $k$ 项，每项不超过 $2x/A^{10}$。又 $\log(F/N)\le J$，故
$$
 E\le\log(n/F)+J+32k^3x/A^{10}
     \le\log(n/F)+x/2\le B .
$$
分数至少为 $P>\Gamma$，矛盾。(P1) 得证。这个界控制的是给定测量表上的最坏倍率。它没有给出单组实际数据的准确预测，也没有保证枚举圈的时间为多项式。