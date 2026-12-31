# 所有换轴方式都受两张表约束

## 1　若整组换轴

任何整组的前两项都必须包含第一轴，因为 $w_2+w_3\le2\mu-t$，而整组的要求是 $2\mu+O(\varepsilon^3)$。第一轴合计扣量只可能是 $O(T)$。若某一组必须选第一、三轴，则 $w_2\le c+d(Y_i)$。写 $w_2=\mu+y\varepsilon^3$，$y$ 有上界。平方代价为
$$
 (t-y\varepsilon^3)^2+(4t-y\varepsilon^3)v+v^2.
$$
若 $y\to-\infty$，用 $\gamma\ge\mu-O(T)$ 已足以严格胜过 (W24)。否则取子列令 $y$ 收敛，下文沿用同一字母记极限。平方代价除以 $\rho$ 至少为
$$
                  \mu-\tfrac23(x-\kappa+y)\varepsilon+o(\varepsilon).
$$
若 $y\le-x$，同一粗界也足够。否则第二、三组只能选第一、二轴，其中第二轴合计扣量为 $O(T)$。因此为了不损失固定正量，中间格必须能在第二轴保留正的极限量。若不能，整条第二轴只保留 $o(1)$，代价已超出目标。

## 2　由每个纯端点窗口收费

把中间格与左侧一起取，再与右侧一起取。两次均必须能选第一、三轴，否则第二轴至多扣 $O(T)$。由 (W22) 的截取版有 $y\le q_1+m$，即 $z=q_1-y\ge-m$。

凡 $L_j>z$，由 (W23) 及 $w_2>c+d(Y)$，对应前缀只能用第一、二轴，其中第二轴只能保留 $O(T)$。每侧取最长者，去掉的质量合计为 $P(z)\varepsilon+o(\varepsilon)$。故
$$
 \gamma\ge\mu+P(z)\varepsilon+o(\varepsilon),\qquad
                    P(z)\ge\tfrac23(x+y).
$$
在 $z=-m$ 取右极限也成立。相加后多出 $2\kappa\varepsilon/3+o(\varepsilon)$，所以 (W24) 总成立。先令 $\varepsilon\to0$，再令 $\kappa\to0$，对所有表取上确界，即得 (W3)。