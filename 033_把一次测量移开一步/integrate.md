# 合并各尺度并保留精确系数

## 1　中间区间

由 (H25)，利用 $P=e^\ell$ 和 $y_i=x-\ell+r_i$，在中间区间得到
$$
     e^{-x}F(x)\le P\sum_{i=0}^h a_i^{-1} e^{-y_i} M_*(y_i) .
$$
每个 $y_i$ 的积分区间都在非负轴上，故由 (H19) 有
$$
 \int_{\ell-r_0}^{X} e^{-x}F(x)\,dx
 \le P\left(\frac{1}{1-\xi}+\frac hA\right)
          \left(\frac2{\lambda(1-\eta)^2}+\eta\right) D .        \tag{H29}
$$

## 2　两端的贡献

记 $d_j=P(a_{\cdot j})$，此处 $P(\cdot)$ 表示 (H5) 的单坐标函数。按实际谱分配有 $D\ge\sum d_j$。若某个 $1\le l\le n$，置 $j=\lceil l/3\rceil$。由 (H6) 及 $c_{C,i}\le1$ 和非增性，
$$
       z_l^l\le \prod_{i=1}^l c_{C,i}\le c_{C,j}^{\,l-j+1}.
$$
因此 $d_j\ge z_l^{3/2}$，每个 $j$ 至多出现三次，故 $\sum_l z_l^{3/2}\le3D$。对 $F(x)$ 每一项用 $\min(1,y^2)\le y^{3/2}$ 得
$$
       \int_{-\infty}^{\ell-r_0}e^{-x}F(x)\,dx
       \le6P^{(1+\theta)/2}D=o(PD) .
$$
在另一端，$F(x)\le n$，故 $X$ 以后的积分至多为 $ne^{-X}\le e^{-\sqrt B}V$。全轴上的积分等于 $2\sum z_j\ge2V$。这里的常数 2 正好与 (H29) 中主项的极限相消。

## 3　常数的取极限顺序

合并并先对固定的辅助参数令 $B\to\infty$。所有误差估计都对满足条件的系统一致，因而
$$
 \limsup_{B\to\infty}\frac{M(B)}{P}
  \le\left(\frac1{1-\xi}+\frac hA\right)
        \left(\frac1{\lambda(1-\eta)^2}+\frac\eta2\right).
$$
固定 $\epsilon>0$，可分别让 $A\to\infty,\ \lambda\uparrow1,\ \eta\downarrow0$，再让 $\xi\downarrow0$。每一次使用 (H25) 时所有 $\gamma_C$ 仍是与 $B$ 无关的正数。最后令 $\epsilon\downarrow0$，得到 (H3) 的上极限至多为 1。与 (H14) 合并，证明完成。