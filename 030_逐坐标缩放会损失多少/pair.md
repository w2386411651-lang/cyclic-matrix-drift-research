# 只看两个乘积时，能否精确算出答案

## 1　一个直接可测的问题

取两个二阶收缩 $A,B$，要求
$$
      \|AB\|_F^2\le H,\qquad \sigma_2(BA)\le l .                 \tag{R8}
$$
目标是最大化 $|\operatorname{tr}AB|$。可将 $H,l$ 分别截到 $[0,2]$ 和 $[0,1]$。这一节的 $V,D$ 对应这两个因子。它也是四步看三步、仅在起点 0 限制总量、在起点 2 限制秩一误差的问题。给定四个因子，取前两步为 $A$、后两步为 $B$，补上收缩不会增大任一奇异值。反过来取 $A,I,B,I$ 即可。

由两个对角乘积相同，最佳对角解的两个坐标为
$$
        b=\min(l,\sqrt{H/2}),\qquad a=\min(1,\sqrt{H-b^2}),
        \qquad D=a+b .
$$
固定较小值时把较大值用满，再使较小值增加至上限即得。若 $H\le2l^2$，由柯西不等式有 $V\le\sqrt{2H}=D$。若 $H\ge1+l^2$，用 $BA$ 的核范数有 $V\le1+l=D$。若 $l=0$，两乘积均奇异，$V\le\min(1,\sqrt H)=D$。

## 2　严格有差距的全部情形

以下设 $l>0,\ 2l^2<H<1+l^2$。令 $p=|\det AB|,\ p_0=l\sqrt{H-l^2},\ p_1=\min(l,H/2)$。因 $|\operatorname{tr} AB|^2\le\|AB\|_F^2+2p$，$p\le p_0$ 时不超过 $D$。另外 $p\le p_1$。对 $p_0\le p\le p_1$，取第一象限的角
$$
 \cos\alpha=\frac{1+p}{1-p}\sqrt{\frac{H-2p}{H+2p}},
 \quad\cos\phi=\frac{p-l^2}{l(1-p)} .
$$
则实数和复数情形的答案相同，
$$
 V=\max_{p_0\le p\le p_1}
       \sqrt{H+2p}\cos\big((\alpha-\phi)_+\big)>D .             \tag{R9}
$$
其中 $x_+=\max(x,0)$。在 $p_0$ 有 $\alpha<\phi$，因为 $\sqrt{H-2p_0}=\sqrt{H-l^2}-l$ 且 $1+p_0>\sqrt{H+2p_0}$。故从 $p_0$ 略向右就能取得严格改进。下一节证明公式。