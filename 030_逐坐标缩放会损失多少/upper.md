# 有限维度的明确上界

## 1　利用整圈酉变换的代价

由 $\Re\operatorname{tr}U=n-z^2/2$ 和 $I-\Re U=(I-U)^*(I-U)/2$，有 $\Re\operatorname{tr}(-H_*U)\le-h+hz^2/2$。二次项乘上 $U-I$ 所增加的迹至多为 $zh^2/2$。由第 02 节，
$$
 V\le n-h+\tfrac12\operatorname{tr} H_*^2
       -\tfrac{1-h}{2}z^2+zh^2/2+h^3 .
$$
代入对角解下界，使用 $e^{-h}\ge1-h+h^2/2-h^3/6$。整理得
$$
 V-D\le\tfrac12(h^2-\operatorname{tr}H_*^2)
       +10h^3+6.5zh^2-0.48z^2.
$$
最后两项之和至多 $23h^4$。故由 $\operatorname{tr}H_*^2\ge h^2/n$ 和 $h\le-\log(1-\delta)\le\delta+\delta^2$，得到
$$
       V-D\le \tfrac12(1-1/n)\delta^2+16\delta^3,
                \qquad 0\le\delta\le1/32.                        \tag{R4}
$$
当 $\delta=0$ 时，各段前 $n$ 个奇异值全为 1，对角解直接可取。固定 $n$ 时 $\delta\le nB$ 且 $D\to n$，因此得到 (R2) 上界。

## 2　当维度不固定

对任何信号，每个观测段前 $n$ 项奇异值之和至少为 $V$，因整圈等于该段再乘收缩且秩至多 $n$。用柯西不等式，该段每个 $j<n$ 的平方尾和至少为 $f(j)=(V-j)_+^2/(n-j)$。置 $f(n)=0$。其连续插入的函数凸且递减，斜率在 $[-1,0]$。故 $w_j=\sqrt{f(j-1)-f(j)}$ 非增且不超过 1。

当 $2d\ge k$，各因子取相同的对角元 $w_j^{1/d}$，得 $D\ge\sum w_j^{k/d}\ge V^2/n$，即 $V/D-1\le e^B-1$。当 $2d<k$，同一构造由幂平均给出 $D\ge n(V/n)^{k/d}$。所以任意固定 $k,d$ 都有 $O_{k,d}(B)$ 上界。

若 $nB\le1/32$，由 (R4) 得 $V/D-1\le2nB^2$。其余情形 $B\le32nB^2$，用刚才的线性界即得 (R1) 的上界。