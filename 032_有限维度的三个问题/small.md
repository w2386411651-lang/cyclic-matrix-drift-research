# 两个普通矩阵就能看出差距

## 1　调换乘积起点

令 $k=4,d=3$，取四个方阵 $Q,I,C,I$。$S$ 表示上移一格的矩阵，令 $J(y)=(I-yS)^{-1}$。设 $0<\delta<1,\ \rho>1,\ 0<\alpha<1$，取
$$
 \begin{gathered}
 Q=\operatorname{diag}(\rho^{1-n},\rho^{2-n},\ldots,1),\quad
 t=\alpha\rho^{1-n},\quad C=tQ^{-1}J(\delta),\\
       QC=tJ(\delta),\qquad CQ=tJ(x),\quad x=\rho\delta .
 \end{gathered}                                                  \tag{F3}
$$
起点 0 和 2 的观测段恰为这两种乘积。若 $\alpha^2\le(1-\rho^{-2})(1-\delta^2)$，则 $\|C\|_F\le1$，由逐行求和再用两次几何级数得到。整圈的迹为 $nt$。

## 2　给定预算

在起点 0 取总量平方上限 $t^2 H$，在起点 2 取秩一平方误差上限 $t^2 E$。其余预算取 $n$。对于 $x>1$，令
$$
     H=\sum_{j=0}^{n-1}(n-j)\delta^{2j},\qquad
     E=\sum_{j=1}^{n-1}(n-j)x^{-2j}.                           \tag{F4}
$$
$H$ 是 $J(\delta)$ 的平方范数。从 $J(x)$ 减去秩一矩阵 $(x^{b-a})_{a,b=1}^n$，只剩严格下三角部分，平方范数为 $E$。所以矩阵可行。第 04 章第一行直接计算奇异值，另行指定 $E$。

## 3　对角最优值可精确求出

设 $t^2H\le1,\ 0\le E\le(n-1)H/n$。对角解整圈乘积的各坐标不超过任一段的对应坐标。降序排列后，总平方和不超过 $t^2H$，去掉首项后不超过 $t^2E$。若尾部平方和是 $t^2u$，则坐标之和至多为 $t(\sqrt{H-u}+\sqrt{(n-1)u})$，在 $[0,E]$ 非减。

把首项 $t\sqrt{H-E}$ 和其余各项 $t\sqrt{E/(n-1)}$ 放在第 0 个因子上，其他因子都取单位矩阵。两条受限段都经过它，故
$$
        D=t(\sqrt{H-E}+\sqrt{(n-1)E}),\qquad R\ge nt/D .        \tag{F5}
$$
若干位置都要测同一正秩时，可以把其余附加预算放宽到 $n$。