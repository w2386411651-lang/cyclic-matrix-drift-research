# 三个几乎正交的方向

## 1　精确值可以化为两组小公式

令 $\mu=1/3$，$0<\tau\le1/12$，$a=\mu+\tau$，$b=\mu-2\tau$。取 $S=\operatorname{diag}(a,a,b)$，实正交基 $u_i$ 的末坐标全为 $\sqrt\mu$。在三个连续位置取 $X_i=S^{1/2}u_i u_i^\top S^{1/2}$，缺口长 1。则 $\operatorname{tr}X_i=\mu$，$S-X_i$ 的谱为 $(a,\mu-\tau,0)$。令
$$
 \begin{aligned}
 C_0&=\min_{0\le v\le b}
       \{2\rho(b-v)+3\tau v+3v^2/4\},\\
 C_1&=\min_{\substack{0\le u\le\tau\\0\le v\le b}}
       \{\rho(\mu-2u-v)+(\tau+u)^2+(4\tau+u)v+v^2\}.
 \end{aligned}
$$
则该输入的 (V3) 内层解为
$$
                          f_1(X;\rho)=\min(C_0,C_1).                \tag{V14}
$$
$C_0$ 的最优 $v$ 为 $(2\rho-3\tau)/(3/2)$ 截到 $[0,b]$。$C_1$ 的最优 $u$ 为 $\rho-\tau$ 截到 $[0,\tau]$，$v$ 为 $(\rho-5\tau)/2$ 截到 $[0,b]$。分别代回检查偏导的边界符号即可，两目标均凸。

## 2　每个窗口都能排除第三轴

把 $w$ 降序排。由空集约束，$w_3=b-v$，$0\le v\le b$。如果三个位置都能用前两轴达到 $2\mu$，每次这两轴最多扣掉 $Z=2\tau+v$。故 $\gamma\ge w_1+w_2-3Z=2(b-v)$。平方代价在 $w_1=w_2=A=a+v/2$ 时最小，即 $3\tau v+3v^2/4$。

可达构造在三处的前两轴分别保留 $(Z,0),(x,Z-x),(x,Z-x)$，其中 $x=(2Z-A)_+/2$。第三轴各留 $(b-v)/3$。由 $3Z\le2A$、$x\le v/2$ 和 $Z\le\mu$，容量、最大项、前两项以及总量均合格。这里 $x\le v/2$ 用了 $\tau\le1/12$。