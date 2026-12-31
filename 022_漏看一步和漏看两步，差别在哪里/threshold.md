# 切开一组时要付多少

## 1　整组、纯端点和含中间格的窗口

记 $Y_i$ 为第 $i$ 组总矩阵。用第 15 节的分块消去，三组有
$$
       d(Y_i)=2t+(q_i+H_i)\varepsilon^3+o(\varepsilon^3),
                   \qquad(H_1,H_2,H_3)=(H,0,0).                    \tag{W22}
$$
具体地，对第一组中任意含中间格的截取，质量趋于 $\mu$，沿 $p$ 的交叉块为 $O(\varepsilon^2)$，故最小根的配方误差只有 $O(\varepsilon^4)$。又 $p^\top(S-\mu I_3)p=q_1\varepsilon^3+o(\varepsilon^3)$。方向外迹的三阶系数就是所含的表能量。其余两组同样计算。

只看某一侧前 $j$ 行，交叉块缩放极限恰为 $-B_j g$，所以 (W21) 给
$$
              d(Y)=2t+(q_1-L_j)\varepsilon^3+o(\varepsilon^3).
                                                                    \tag{W23}
$$
上述前缀、后缀和整组都能由真实缺口单独取到。

## 2　先处理三个整组都能选前两轴的情形

取内层最优解，将 $w$ 降序排列。取 $w=(A,B,c)$、$z_i=0$ 可知最优代价至多 $\rho$，于是各 $w_i=\mu+O(T)$。写 $w_3=c-v$，$v\ge0$，由空集约束可知。若三个整组的 (W1) 在 $j=2$ 时都能用第一、二轴达到，两轴合计至多扣去 $\sum d(Y_i)+3v$。故
$$
 \gamma\ge2c-H\varepsilon^3-2v+o(\varepsilon^3).
$$
平方代价至少 $3tv$，得到
$$
         f_b/\rho\ge2\mu-4T+(4x-4\kappa-H)\varepsilon^3
                                      +o(\varepsilon^3).            \tag{W24}
$$