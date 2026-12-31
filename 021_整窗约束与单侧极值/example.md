# 同时满足三条限制的反例

## 1　给定矩阵与分配

取 $b=3,\ x=4/5,\ \kappa=x/8,\ t=T-(x-\kappa)\varepsilon^3$，$A=\mu+t,\ c=\mu-2t$。选正单位向量 $u$，平方坐标为 $\mu-2x\varepsilon/3,\mu+x\varepsilon/3,\mu+x\varepsilon/3$。置
$$
 S=A I_3-3tuu^\top,\quad Y_i=S^{1/2}e_ie_i^\top S^{1/2},
 \quad M_i=\operatorname{tr}Y_i .
$$
第一组把 $Y_1$ 按迹 $x\varepsilon,M_1-2x\varepsilon,x\varepsilon$ 同向拆成三格，另两组各一格，每组间隔至少三空格。对应旧表左右各一行，长度 $x$、斜率零，门槛 $2/x>3x$，满足旧求和条件。

取 $w_3=c,\ w_2=\mu+7x\varepsilon^3/4,\ w_1=1-w_2-c$。仅在中间格给第二轴 $M_1-x\varepsilon$，在第二组给第三轴 $c$。充分小的 $\varepsilon$ 下有 $w_1\ge A$，容量及整窗总量均足够。不含中间格时用第一、二轴。含中间格时用第一、三轴，所需前两项至多为 $2\mu-2x\varepsilon^3+O(\varepsilon^4)$，因为整组与少一端的截取均有固定正质量，见第 13 节的试向量估计。

## 2　与旧下界的差距

旧稿 (W24) 的显式部分减去这份可行分配的代价除以 $\rho$，恰为
$$
 \frac35\varepsilon-\frac{747}{100}\varepsilon^2+
           \frac{29}5\varepsilon^3-\frac{28}{25}\varepsilon^4 .       \tag{Y4}
$$
正差在一阶已经出现，旧稿的三阶小余项无法补上。第 25 节另用有理数逐窗核对。