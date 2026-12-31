# 一组非负权重怎样给出成本下界

## 1　固定端点的单表计算

给 $y_i$ 配非负乘子 $\lambda_i$。记 $\beta=1+\sum_i\lambda_i$，
$$
 p_i=\frac{\beta}{1+\sum_{l>i}\lambda_l},\qquad
 1=p_0\le p_1\le\cdots\le p_k=\beta,\quad
 \Delta_i=p_i-p_{i-1}.
$$
反过来 $\lambda_i=\beta(1/p_{i-1}-1/p_i)$。在全部非负、有限支撑的阶梯斜率上，设
$$
 T(\lambda)=\sup_V\left\{\sum_i\lambda_i Z(y_i)-E\right\}
            =\beta\sum_i\frac{\Delta_i}{y_i}. \tag{M5}
$$

## 2　证明

上式花括号内的二次部分至多为 $-\int V^2$，因为每个 $Z$ 的二次部分由柯西不等式知非正。故函数严格凹。取
$$
 V_i=\sum_{l\ge i}\frac{\Delta_l}{y_l}
 \quad(y_{i-1}<y\le y_i),\qquad V_{k+1}=0.
$$
直接累加得 $m(y_i)=V_i+p_{i-1}/y_i=V_{i+1}+p_i/y_i$。相邻项相消给出
$$
 \sum_{l\ge i}\lambda_l m(y_l)
       =\Big(1+\sum_{l\ge i}\lambda_l\Big)V_i .
$$
这使每一段上的一阶变分均为零，且 $X$ 后取零。故此解唯一，允许段内继续细分也无改善。用驻点恒等式消去二次项，最大值等于常数项加线性项的一半，即 $\sum_i\lambda_i m(y_i)=\beta V_1$，证得 (M5)。
