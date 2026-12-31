# 允许一个可控的窗口误差

## 1　为什么预留误差

为同时处理原环，下文允许 (Y3) 的每条右侧减 $\delta=O(\varepsilon^6)$。仅对三组以内保留 $z$，仍有 $\sum z_i\le w$。用空集条件，如有需要从第三轴向第一轴移至多 $\delta$，使 $w$ 降序且精确主序于 $S$ 的谱。以下先假定已调整，同步裁减第三轴超额保留量，损失至多 $\delta$，窗口误差允许加大常数。第 23 节另计这笔调整费。纯分配问题直接取 $\delta=0$。

记归一化目标为 $J=\gamma+(\|w\|^2-\operatorname{tr}S^2)/(2\rho)$。只需考虑 $J\le1$，故 $w_i=\mu+O(T)$。置 $w_3=c-v,\ v\ge0$。每整组都必须在第二条限制中选第一轴，因为 $w_2+w_3\le2\mu-t$，要求至少 $2\mu-O(\varepsilon^3)$。

## 2　三个整组都可选第一、二轴

两轴合计每组至多扣 $v+d(Y_i')+\delta$。第三轴至多扣 $c-v$，故
$$
 \gamma\ge2c-H\varepsilon^3-2v-O(\varepsilon^4).
$$
平方代价除以 $\rho$ 至少为 $3tv/\rho$，足以补回 $2v$。因此
$$
       J\ge2\mu-4T+(4x-H)\varepsilon^3-O(\varepsilon^4).             \tag{Y15}
$$

## 3　有一组必须换轴

若只能用第一、三轴，则 $w_2\le c+d(Y_i')+\delta$。写 $w_2=\mu+y\varepsilon^3$，则 $y\le 2x+H+O(\varepsilon)\le50$。每整组在第一轴能扣的量为 $O(T)$，故 $\gamma\ge\mu-O(T)$。下一节处理 $y$ 的下界和端点收费。