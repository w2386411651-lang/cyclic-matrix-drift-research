# 为什么端点的尺度是平方根

## 1　任意较长的截取都能换轴

设 $Y$ 是主段 $i$ 内一段的矩阵，质量 $a\ge\varepsilon$。在 $p_i$ 方向外的迹至多 $e_i$。将 $S-Y$ 按这个方向分块，首项与其余谱的间距至少 $a-O(T+E)$，交叉块范数至多 $O(T)+\sqrt{ae_i}$。由最小根的下界
$$
      d(Y)\ge2t+Q_i-O(T^{3/2}+E).              \tag{W16}
$$
这里直接配方给出 $O(T^2/a+T\sqrt{e_i/a}+e_i)$，其中混合项也可由其余两项吸收。

## 2　强迫参数接近到下一阶

记 $\Delta=(T-t)/T=o(1)$。若 $\Delta/\varepsilon\to\infty$，由 (W13) 有 $K=O(\Delta),\ E=O(T\Delta)$。此时 (W16) 的粗界还不够。改用 (W11)，最小单位方向偏离 $p_i$ 至多
$$
                    O(T/a+\sqrt{e_i/a}) .
$$
舍去方向外的非负迹，得到 $d(Y)\ge2t+Q_i-o(T\Delta)$，因为 $\sqrt{T\Delta/\varepsilon}=o(\Delta)$。

取 $Q_i$ 最大段，按第 12 节的单段方式，两端另各剪去 $\varepsilon$。令 $w_2=\mu+Q_i-o(T\Delta)$，负向调整足以用上式。第一轴与第三轴仍按第 06 节选取。由 (W14) 有 $Q_i\ge-o(T\Delta)$。得到 $\gamma\le\mu+\mu K+o(\Delta)$，平方代价除以 $\rho$ 至多 $\mu-2\Delta/3+o(\Delta)$。若 $K$ 接近 $2\Delta$，还需保留 $Q_i\ge(2/3+o(1))tK-o(T\Delta)$ 带来的 $-4K/9$。于是总成本除以 $\rho$ 至多 $2\mu-2\Delta/3-K/9+o(\Delta)$，矛盾。

故 $\Delta=O(\varepsilon),K=O(\varepsilon),E=O(\varepsilon^3)$。再次使用同一单段方式及方向估计，若 $\max Q_i/\varepsilon^3\to\infty$，谱代价的下降将超过 $O(\varepsilon)$，仍矛盾。由 (W14) 得全部 $Q_i=O(\varepsilon^3)$。