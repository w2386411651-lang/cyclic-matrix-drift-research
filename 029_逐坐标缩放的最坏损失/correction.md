# 两种二阶修正的代价互补

## 1　每段需要多少修正

给第 $i$ 步的两个坐标分配一阶对数损耗 $h x_i$ 和 $h(a_i-x_i)$，其余坐标不变。对任一观测段简记 $a=a_W,\ x=x(W)$。为满足总平方范数限制，二阶需要覆盖
$$
      G_W=(a-x)^2+x^2-p_W\ge0 .
$$
非负性来自 $p_W\le a\lambda_W$ 及 $2x\le a-\lambda_W$。考虑两套分配
$$
 \begin{aligned}
  b_i^A&=a_i-\operatorname{tr}(X_i S)-2(1-q)x_i,\\
  b_i^B&=(1/2+q)a_i-x_i .
 \end{aligned}
$$
二者均在 $[-a_i,a_i]$ 内。对第一套，令 $Y=S-S_W$，则
$$
 \begin{aligned}
 b^A(W)-G_W
 &=a(1-a)-\operatorname{tr}(S_W Y)-2x(1-a-q+x)\\
 &\ge(1-a)(a-\lambda_W-2x)\ge0 .
 \end{aligned}
$$
这里利用了 $\operatorname{tr}(S_WY)\le\lambda_W(1-a)$ 和 $q\ge x$。

## 2　第二套只用一次切分的下界

由 (T3)，$b^B(W)-G_W\ge F-\varepsilon a^2$，其中
$$
 F=(1/2+q)a-x-(a-x)^2-x^2+\tfrac12(a-2q)_+^2 .
$$
若 $a\le2q$，这是关于 $x$ 的凹二次式，在 $0,a/2$ 两端分别为 $a(1/2+q-a)$ 和 $a(q-a/2)$，都非负。

若 $a\ge2q$，置 $y=q-x$。段外可分配量给出 $0\le y\le(1-a)/2$。此时
$$
 F=(1-a)(a/2-q)+y(1-2a+4q-2y).
$$
在这两个端点分别为 $(1-a)(a/2-q)$ 和 $(1-a)q$，故仍非负。

## 3　看整圈时选代价较低的一套

两套总修正量恰为 $1-p-2q(1-q)$ 和 $1/2$。对每套方案单独构造完整的对角解，再取迹较高者。不能在各段分别选择方案，因为同一步会出现在多个段中。