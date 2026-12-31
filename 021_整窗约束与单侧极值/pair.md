# 两段合作给出的必要条件

## 1　分开已记录与未记录部分

在第一主段选一格，使其左右两边各自质量至多 $a_1/2$。不含该格，从两端分别取最多 $B_0\varepsilon$ 质量，最后一格可按比例取，$B_0$ 为足够大的固定常数。令 $p=p_1,\ P_1=pp^*$。对每个所取的非零格块 $Y$ 建一行
$$
 a=\operatorname{tr}Y/\varepsilon,\qquad
 v=\|(I_3-P_1)Yp\|/(\sqrt2\,a\varepsilon^2).
$$
正半定性给 $2av^2\le\operatorname{tr}((I_3-P_1)Y)/\varepsilon^3$。总行数至多 $b-1$。记表能量之和为 $H$，置
$$
 R_1=\sum e_i/\varepsilon^3-H\ge0,\qquad
 \omega=\varepsilon+\sqrt{\varepsilon R_1}.
$$
对任意主段中质量有固定正下界的截取 $Y$，有
$$
                  d(Y)\ge2t+\varepsilon^3(q_i-O(\omega)).           \tag{Y8}
$$
沿 $p_i$ 分块，已记录部分交叉块为 $O(\varepsilon^2)$，未记录部分为 $O(\varepsilon^{3/2}\sqrt{R_1})$。最小方向与 $p_i$ 的夹角为 $O(\varepsilon^2+\varepsilon^{3/2}\sqrt{R_1})$。用 (W11) 舍去非负迹并用 $p_i^*(S-\mu I_3)p_i=Q_i+O(\varepsilon^4)$ 即得。

## 2　固定质量的换轴

取第 1、2 段给第二轴，第 3 段给第三轴。取 $y=q_2-C\omega$，由 (Y8) 和第 07 节可行，$\gamma\le\mu+r_3\varepsilon+O(\varepsilon^2)$。再交换 2、3，合并 (Y7) 与第 06 节的和式，有
$$
 q_1\ge2x+6r_1+\tfrac92(r_2+r_3)+h^2/\varepsilon^5-O(\omega).
                                                                    \tag{Y9}
$$