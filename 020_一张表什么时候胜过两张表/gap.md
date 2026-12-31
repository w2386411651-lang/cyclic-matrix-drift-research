# 混用多张表要付出多少代价

## 1　把所有表放进同一个比较式

现在取任意标记与正权重，仍令 $P=r-\lambda_{k+1}$。第 07 节的 $a_i,b_j,\kappa$ 始终取自同样行数的单表最优解。记
$$
 \Gamma_c=P_c-1,\quad u_j=\sum_{i<j:c_i\ne c_j}\lambda_i,\quad
 W=\sum_j\lambda_j u_j=\sum_{c<d}\Gamma_c\Gamma_d ,
$$
其中 $j$ 只取到 $k$。下面证明
$$
                  J_c(\lambda)\le M_k-W/250 .                     \tag{F8}
$$
这个余量度量的是对偶权重被分散的程度。它不直接估计原表的行长或能量。

## 2　保留算术与几何平均之差

令 $R_i$ 为下式的平方余项。因 $a_i b_{i+1}=1$，逐边定义
$$
 R_i=\left(\sqrt{a_i\lambda_i h_i}
        -\sqrt{b_{i+1}\lambda_{i+1} h'_i}\right)^2 .
$$
将 (F5) 按节点收集。若将每个右侧因子 $h'_{j-1}$ 换成 $h_j$，末端换成 $P$，所需修正恰为
$$
 \begin{aligned}
 J_c={}&\sum_{i=1}^k (a_i+b_i)\lambda_i h_i+bP\lambda_{k+1}\\
  &+\sum_{j=2}^k b_j\lambda_j(h'_{j-1}-h_j)
     -b\lambda_{k+1}u_k-\sum_{i=1}^k R_i .
 \end{aligned}                                                     \tag{F9}
$$
这里 $P-P_{c_k}=u_k$。下一节控制第一行，之后用平方余项控制第二行。单表时没有换表修正，最优解处每个平方都为零。
