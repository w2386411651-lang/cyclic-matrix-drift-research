# 反向选择秩表，并找出偏差最大的量级

## 1　构造达到联合上界的量级

若 $Y>U^{2\alpha}$，(G22) 右侧有界，只测 $n-1$ 即得常数下界。以下设 $Y\le U^{2\alpha}$。令 $H=B/Y$，则 $H\le\log n$，且 $H\ge B^{1-2\alpha}$，故 $H/\log U\to\infty$。取
$$
 \begin{gathered}
 m_1=\lceil n e^{-H}\rceil,\qquad
 m_j=m_1\lceil L_{b-j}(Y)\rceil\quad(2\le j\le b),\\
 N=m_1\lfloor c_0 U\rfloor ,
 \end{gathered}
$$
$c_0>0$ 为足够小的固定常数。当 $b=2$ 时没有中间秩。因 $\log(n/m_1)\in[H-\log2,H]$ 且 $Y=o(U)$，各秩严格递增且小于 $N\le n$。

取第 02 章的 $b+1$ 条同型圈。由第 13 章的截面论证，每条用正秩的圈都能在同一组连续 $g$ 个顶点中找到观测起点。只在这些位置分别测相应正秩，各处另测总量。于是 $K(N)=n$，且所有正秩的单段补路两两相交。

(G4) 的首个对数至多为 $H=o(B)$。求和部分乘上 $16k^2$ 后至多为
$$
        C_{k,d}c_0 U\big(L_{b-1}(B)+H/Y\big).
$$
因为从 $m_1$ 到 $m_2$ 的对数是 $O(L_{b-1}(B))$，其后到 $m_b$ 为止每一项的对数除以相应 $m_j/m_1$ 有界。末项用 $\log(2n/m_1)\le H+\log2$。由 $UH/Y=UB/Y^2\le B$，可使总代价不超过 $B$。

这给出 $\mathcal M\gtrsim U^\alpha$。而 (G5) 最多用一个正秩。若有效维度不大于 $m_b$，分数平方至多为 $\lceil Y\rceil$。否则终点为 $n$，分数平方至多为 $1+2B/\log(n/m_b)=O(Y)$，因为 $\log(n/m_b)\sim H$。得 (G22) 下界。

## 2　固定维度时的最大偏差

令 $n\to\infty$。在 (G22) 中，$U^{\alpha-1/4}$ 最终递增，$U^\alpha/\sqrt B$ 最终递减。在 $B=(\log n)^2/L_b(n)$ 两项同阶。较小的有界 $B$ 由 (F16) 控制。故
$$
 \sup_{B\ge0}\mathcal D(n,B)\asymp
       \left(\frac{\log n}{L_b(n)}\right)^{(\beta-1)/2}.         \tag{G24}
$$
该式要求 $\beta>1$，只定位量级，不指定唯一的最大点。