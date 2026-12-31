# 只有两条约束时，首项降到四次

## 1　对任意复矩阵的上界

只在 (R8) 的两项预算中取上确界，记为 $M_{\rm pair}(B)$。令 $t=|\operatorname{tr}AB|=V=2-\eta>1$。有正差距时，由 (R9) 可以取两项都紧的最优矩阵，$\sigma_2(BA)=l<\sigma_2(AB)$。通过奇异值分解与调相取
$$
 A=\operatorname{diag}(a,b)=\operatorname{diag}(c+h,c-h),\quad
 B_{\rm mat}=\begin{pmatrix}x&y\\z&w\end{pmatrix},
 \qquad ax+bw=t,\qquad v=(z+\bar y)/2,\quad f=(z-\bar y)/2 .
$$
这里 $B_{\rm mat}$ 为第二个矩阵。记 $s=\sigma_1(BA)$，$S=s+l$。有
$$
 \|BA\|_F^2-H=16ch\Re(v\bar f),\qquad
 S^2-t^2\ge |az-b\bar y|^2=4|hv+cf|^2 .
$$
第二式用 $|\det B_{\rm mat}|\ge\Re\det B_{\rm mat}$ 展开。又 $s+\sqrt{H-l^2}\ge t$，因为两项均至少为 $\sigma_1(AB)$。由 $S+t\le4$ 并配方，
$$
 t-D\le(16/t)\Re((hv)\overline{cf})-|hv+cf|^2
       \le16(4-t)h^2|v|^2/t^2 .
$$
置 $\rho=2-a-b\le\eta$。由 $I-\Re B_{\rm mat}\succeq0$ 得 $2(1-\rho)|v|\le\eta-\rho$，且 $2h\le\rho$。故 $h|v|\le(1-\sqrt{1-\eta})^2/4$，由在 $[0,\eta]$ 上最大化 $\rho(\eta-\rho)/(4(1-\rho))$ 得出。于是 $t-D\le\eta^4/32+O(\eta^5)$。

## 2　取到首项的实矩阵

取 $h>0$ 充分小，$c=1-h,\ f=3h^2/c,\ x=\sqrt{c^2-f^2}$。取 $A=\operatorname{diag}(1,1-2h)$，第二个矩阵两对角元均为 $x$，非对角元为 $h-f,h+f$。其算子范数为 $c+h=1$。预算按实际两段取。可行迹 $t=2cx$，上面两条平方差分别为 $48h^4,64h^4$。因此 $t-D\ge(24-32/t)h^4$，这里用 $s+\sqrt{H-l^2}\le2$ 和 $S+t\ge2t$。

选 $2cx=2e^{-B}$，有 $h=B/2+O(B^2)$。结合上界与 $\eta\le2(1-e^{-B})$ 得
$$
                 M_{\rm pair}(B)=B^4/4+O(B^5).                  \tag{R10}
$$
式 (R2) 允许更多观测约束。两条预算的极值不代表所有测量方案。