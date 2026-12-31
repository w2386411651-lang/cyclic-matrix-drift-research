# 一步时怎样得到精确值

## 1　达到目标的输入

取 $t=t_*,h=0$。取正交基 $v_i$，末坐标均为 $\sqrt\mu$，三格各放 $S^{1/2}v_iv_i^* S^{1/2}$。每格质量 $\mu$，漏掉一格后的前两项要求分别为 $A,2\mu$。将 $w$ 降序排列，写 $w_3=c-v$，$v\ge0$。若每格都可选前两轴，则它们在每格合计至多扣 $2t+v$，故 $\gamma\ge2(c-v)$。平方代价至少为 $3tv$，足够。

若某格必须选第三轴，则 $w_2=\mu-u\le\mu$。第一轴始终必选，在该格至多扣 $u$，其余两格各至多扣 $t+u+v$。于是 $\gamma\ge\mu-2u-v$，平方代价为 $(t+u)^2+(4t+u)v+v^2$。总成本至少 $\rho\mu+t^2=2\rho c$。这就给出 (W5) 下界。

## 2　反向在最有利的一格换轴

若存在严格超过 (W5) 的序列，由第 06 至 09 节有 $4(t_*-t)>E$。令 $\Delta_i=d_i-2t$。取商 $y^*(I_3-F_i)y/(y^* S^{-1}y)$ 的单位极小向量。它渐近平行于 $v_i$，分母为 $\mu^{-1}+o(t)$。分子至少为 $k_i$，取 $y=v_i$ 时恰为 $k_i$。因此
$$
 \begin{gathered}
 \lambda_{\min}(S-X_i)=k_i(\mu+o(t)),\\
 \Delta_i=Q_i+O(E),\qquad
       \sum\Delta_i\ge(2+o(1))tK-o(E).
 \end{gathered}                                                       \tag{W15}
$$
最后一式用 $\Delta_i\ge Q_i-o(t)k_i+c\nu_i$ 和 (W14)。

选主格 $i$，令 $w_2=c+d_i=\mu+\Delta_i$，$w_3=c$，$u_i=B-w_2\sim t$。把 $a_i$ 全给第二轴，余缺恰为 $\lambda_{\min}(S-X_i)$。该格选第一、三轴。其余主格 $j$ 在第一轴各留 $u_i$，剩余 $d_j-u_i$ 可补第二轴，再由 $a_j-d_j$ 填满第三轴。故
$$
                   \gamma\le\mu+o(t)+(\mu+o(1))K .
$$