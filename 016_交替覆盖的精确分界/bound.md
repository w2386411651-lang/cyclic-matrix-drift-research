# 峰值能否超过原有成本

由于 (R7) 给出
$$
 M(b)\ge z=L-\sinh(\log a)-2\sinh\bigl(\log(r/a)/2\bigr),
$$
且右端关于 $\log a$ 凹，只需检验 $a=c$ 和 $a=1$。当 $a=c$ 时用 (R10)，结论立即成立。这里 $E+X\ge b F(M(b))$ 来自实际末端 $M(b)>1$，再用 $F$ 的单调性代入任一下界。

## 1　最坏情形只在两端

当 $a=1$，置 $q=\sqrt r,\ h=L-q+1/q$。只需证明
$$
 q^2(1+h^2)\ge c(1+c^2),\qquad c\le q^2\le R_L ,                 \tag{R14}
$$
其中取
$$
 R_L=\begin{cases}
 \exp(L-1.57),&1.57\le L\le3.5,\\
 L+\sqrt{L^2-1},&L>3.5 .
 \end{cases}
$$
第一支用 $r\le t e^{-\ell}=e^{L-P(t)}$。第二支利用目标 $2u$ 对应的 $t=u+\sqrt{u^2-1}$ 满足 $d\log t/du=1/\sqrt{u^2-1}<1$，从 $u=L$ 积分到 $X/2$ 即得。

在区间非空时 $h\ge1$，见下段和第 11 节。左边对 $q$ 的导数是 $2q(h-q)(h-1/q)$，只可能从正变负。因此最小值在端点。$q^2=c$ 时由 $D\ge\omega$ 得 $h\ge c$。

## 2　检验较大的端点

若 $L\ge8$，有 $1.9L\le R_L\le2L,\ c\le0.7L,\ h\ge L-\sqrt{2L}\ge L/2$。于是左端至少 $0.475L^3$，右端小于 $0.36L^3$。其余范围由下一节的区间证明覆盖。
