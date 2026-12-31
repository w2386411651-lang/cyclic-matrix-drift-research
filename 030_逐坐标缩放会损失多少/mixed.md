# 二阶时精确计算分组造成的损失

## 1　两坐标都不超过平均值

设 $n=2,m\ge3$，定义
$$
 \Delta=\min_{T\subseteq\{1,\ldots,m\}}
          \left|\sum_{i\in T}L_i-L\right| .
$$
将整圈两个对角乘积写作 $qu,qv$。我们先处理 $u,v\le1$。这个分支的最大迹恰为
$$
                 q(1+e^{-\Delta/m}).                           \tag{R12}
$$
可忽略零乘积，因为此时这一分支的值不超过 $q$。每个漏 $i>0$ 的观测段选择一项为较大，允许并列。必有一个坐标在作为较大项的那些位置上，$L_i$ 之和不超过 $L-\Delta$。称该坐标为第一坐标，位置集为 $T$。有 $|T|\le m-1$。

记第 0 步第一对角元为 $a_0$。由漏 0 的约束 $a_0\ge u/\sqrt{2-v^2}$。对 $i\in T$，第一项不超过 $q\sqrt{1+e^{2L_i}-v^2}\le q e^{L_i}/v$，其余不超过 $q$。对所有 $i>0$ 相乘，
$$
      (qu)^{m-1}a_0\le q^m e^{L-\Delta}v^{-|T|}.
$$
用 $\sqrt{2-v^2}\le1/v$ 得 $(uv)^m\le e^{-\Delta}$，故 $u+v\le1+uv\le1+e^{-\Delta/m}$。

## 2　达到上界

选取最接近 $L$ 且和不超过 $L$ 的子集 $T$，其和为 $L-\Delta$。置 $u=e^{-\Delta/m}$，第 0 步取 $(u,1)$。其余对角元取
$$
      (u e^{-L_i},1)\quad(i\in T),\qquad
      (u,e^{-\beta_i})\quad(i\notin T),
      \qquad\beta_i=L_i L/(L+\Delta).
$$
整圈乘积为 $(qu,q)$。漏 0 得 $(q,q)$。漏 $i\in T$ 得 $(q e^{L_i},q)$，漏 $i\notin T$ 得 $(q,q e^{\beta_i})$。所有预算均满足。这就证明了 (R12)。