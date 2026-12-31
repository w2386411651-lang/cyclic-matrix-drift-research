# 一个只与谱分布有关的极值

证明任意非负降序谱、和为 1 时，
$$
                     \mathcal L(\lambda)\le1/16 .               \tag{U13}
$$

## 1　首项不超过三分之二

记 $q=\lambda_1$。固定 $i$，若 $u\in[\lambda_{l+1},\lambda_l]$ 且 $l\ge i$，则 $\max_{j>l}\lambda_j(\lambda_i-\lambda_j)\le\max_{0\le x\le u} x(\lambda_i-x)$。积分在 $u=\lambda_i/2$ 处分开，得到
$$
 \int_0^{\lambda_i}\max_{0\le x\le u}x(\lambda_i-x)\,du=5\lambda_i^3/24 .
$$
乘 $\lambda_i$ 再求和，当 $q\le2/3$ 时有 $\mathcal L\le5q^3/24\le5/81<1/16$。

## 2　首项超过三分之二

令 $b=\lambda_2,\ r=1-q,\ s=r-b$。当 $i=l=1$，贡献为 $qb(q-b)^2$，因为 $b\le q/2$。当 $i=1,l\ge2$ 时，$\lambda_j\le s$，区间长度总和至多 $b$，故贡献至多 $q^2bs$。其余 $i\ge2$ 的贡献至多 $s\sum_{i\ge2}\lambda_i^3\le s b^2r$。于是
$$
 \mathcal L\le A(q,b):=q^2b+(1-2q-2q^2)b^2+(2q-1)b^3 .
$$
在 $2/3\le q\le1,\ 0\le b\le1/3$，有
$$
 \partial_q A=2b[q-(1+2q)b+b^2]\ge0,\qquad
 \partial_b^2 A\le-4q^2<0 .
$$
第一式括号在 $q=2/3,b=1/3$ 最小。若 $q\le.82$，用 $A(.82,b)$ 在 $b=.18$ 的展开及二阶导数不超过 $-2$ 得
$$
 A(q,b)\le.06045696+.02008(b-.18)-(b-.18)^2<1/16 .
$$
若 $q\ge.82$，则 $r\le.18$，在右端点 $b=r$ 的导数为 $1-8r+16r^2-10r^3>0$。由凹性，
$$
 A(q,b)\le A(q,r)=qr(1-4qr)\le1/16 .
$$
最后的二次函数在 $qr=1/8$ 时取等。结合 (U12)、$h\le\xi+\xi^2$ 及 $n/D\to1$，即得 (U1) 第二行的上界。