# 附录　两组奇异值尾和约束下的最大循环迹

## 1　输入和精度

设 $A,B,C$ 分别为 $p\times q,q\times s,s\times p$ 的实矩阵或复矩阵，$n=\min(p,q,s)\ge1$。范数取 Frobenius 范数。记 $e_m(D)^2$ 为 $D$ 的奇异值中去掉最大 $m$ 项后的平方和。给定有限非负上界，求
$$
 \begin{aligned}
 V={}&\max |\operatorname{tr}(ABC)|,\\
 &\|AB\|_F\le P,\qquad \|CA\|_F\le Q,\\
 &e_m(A)^2\le U_m,\qquad e_m(BC)^2\le V_m
                 \qquad(0\le m<n).
 \end{aligned}                                                     \tag{Pa1}
$$
两组上界可以在不同的秩上给出。第零项给出总平方范数上界，缺少的后续项沿用之前的上界。分别取前缀最小值不会改变问题，因为实际尾和非增。超过所列范围的秩无需限制，下面的对角实现使两张表的秩均不超过 $n$。

**定理。** 给定 $0<\varepsilon\le1$，令 $\delta=\varepsilon/16$。若 $V=0$，下述算法直接返回零。其余情形可计算数值 $D_{\rm out}$，使
$$
 \frac{D_{\rm out}}{1+7\delta}\le V\le
             \frac{D_{\rm out}}{1-\delta}.                       \tag{Pa2}
$$
因此 $|D_{\rm out}-V|\le\varepsilon V$。按每次实数四则运算、开平方和比较各计一步，时间和额外空间分别为
$$
 O\!\left(n+\varepsilon^{-3}\log^4(2n/\varepsilon)\right),
 \qquad O\!\left(\varepsilon^{-2}\log^2(2n/\varepsilon)\right).
                                                                    \tag{Pa3}
$$
这里求的是最优值及其区间。定理不包括输出最优矩阵或控制浮点舍入所需的位数。输入为上界数组，无需求给定矩阵的奇异值。

## 2　等价的凸问题

令 $K=PQ$。若 $K U_0 V_0=0$，迹必为零，以下只讨论正值。由[同时控制定理](diagonal.md)的 (St1)，取全部整数为分界，可用非负数列 $s_i,d_i$ 表示相同的迹绝对值，同时满足 $\sum_i s_i^2d_i\le K$ 及所给两组尾和上界。见[证明](majorization.md)。反过来，即使数列未经排序，按原顺序放在对角线上，最大的 $m$ 个奇异值的平方和仍至少等于原顺序前 $m$ 项的平方和。令三个因子的对角元依次为 $s_i,c\sqrt{d_i},c^{-1}\sqrt{d_i}$，取 $c^2=P/Q$ 即可分别满足两个乘积范数上界，其余位置补零。

置 $x_i=s_i d_i,\ y_i=d_i^2$，得到完全等价的问题
$$
 \begin{aligned}
 \max\quad &\sum_i x_i,\qquad x_i,y_i\ge0,\\
 &\sum_i x_i^2/\sqrt{y_i}\le K,\\
 &\sum_{i>m}x_i^2/y_i\le U_m,\qquad
   \sum_{i>m} y_i\le V_m \qquad(0\le m<n).
 \end{aligned}                                                     \tag{Pa4}
$$
当 $y=0$ 时，两种分式在 $x=0$ 取零，在 $x>0$ 取正无穷。逆变换在 $y_i=0$ 处取 $s_i=d_i=0$。对 $0<\alpha\le1$，函数 $x^2/y^\alpha$ 在 $y>0$ 上的二阶导数矩阵首个对角元为 $2y^{-\alpha}$，行列式为 $2\alpha(1-\alpha)x^2 y^{-2\alpha-2}$。上述边界定义给出闭凸延拓。总预算使可行集有界，故最大值存在。

## 3　把数据范围限制在可控区间

将 $x_i$ 除以 $R$，将 $y_i$ 除以原来的 $V_0$，其中
$$
 R=\min\!\left(\sqrt{U_0V_0},\sqrt K\, V_0^{1/4}\right).
$$
相应地将 $U_m,V_m,K$ 分别乘以 $V_0/R^2,1/V_0,\sqrt{V_0}/R^2$，等式右边均用原值。此后沿用原字母，已有 $V_0=1$ 和 $\min(U_0,K)=1$。当 $K>1$ 时，$U_0=1$，由 $0\le y_i\le1$ 得 $\sum_i x_i^2/\sqrt{y_i}\le\sum_i x_i^2/y_i\le1$，故也可取 $K=1$。写 $\Omega=V/R$。只在第一项取 $x_1=y_1=1$ 可行。用柯西不等式得
$$
  1\le\Omega\le n^{1/4},\qquad
  \left(\sum_i x_i\right)^2
      \le \left(\sum_i x_i^2/\sqrt{y_i}\right)\sum_i\sqrt{y_i},
  \qquad x_i\le y_i^{1/4}.                                      \tag{Pa5}
$$

取 $h=\delta/n$。若某个 $m$ 满足 $U_m<h^2$ 或 $V_m<h^4$，在最早这样的 $m$ 后截断全表，记保留长度为 $N$。没有这样的 $m$ 则 $N=n$。对保留的上界再取 $U_m\leftarrow\min(U_m,h^{-2})$。只需考虑 $0\le m<N$ 的约束。

这一收紧使最优值至多下降 $\delta$。取原最优解，除去截断的坐标，再把 $y_i<h^4$ 的坐标一起置零。因 $U_m<h^2$ 被截的项满足 $x_i\le h\sqrt{y_i}\le h$，其余被清零的项由 (Pa5) 也满足 $x_i\le h$。总损失至多 $nh=\delta$。保留项满足 $\sum x_i^2/y_i\le h^{-2}\sum x_i^2/\sqrt{y_i}\le h^{-2}$，所以新上限有效。

## 4　只保留预算改变的秩

将保留的两组预算各自向上取到数列 $h^4(1+\delta)^j$ 的首个不小于原数的项，$j=0,1,\ldots$。同一上界连续出现时只需最早的一条约束。合并两组变化点，得 $0=m_0<m_1<\cdots<m_b=N$，块长 $\ell_j=m_j-m_{j-1}$。记两组取整后在 $m_{j-1}$ 处的预算为 $u_j,v_j$。置 $u_{b+1}=v_{b+1}=0$。这里 $u_j,v_j$ 都非增。每一组取整值至多有
$$
 J=O\!\left(\delta^{-1}\log(2n/\delta)\right)
$$
种，所以 $b=O(J)$。从大到小扫描网格，读入每项预算时同步维护其前缀最小值。两支网格指针各只需走过整张网格一次。

记压缩后问题的最优值为 $\widehat\Omega$。把任一取整后的可行解在原变量中作 $s_i,d_i$ 同除 $\sqrt{1+\delta}$，即可补回所有取整前约束。于是
$$
             \Omega-\delta\le\widehat\Omega\le(1+\delta)\Omega .
                                                                    \tag{Pa6}
$$
每块中的 $x_i,y_i$ 取块内平均，由凸性保持可行，且不改变目标值。因此即使只保留块变量也无损失。

## 5　从尾和约束得到两列非减乘子

给总预算乘子 $a\ge0$，给第 $j$ 块起点的两个尾和约束分别配乘子 $\beta_j-\beta_{j-1},\gamma_j-\gamma_{j-1}$，其中 $\beta_0=\gamma_0=0$，两列均非减。每个块内坐标的拉格朗日项为 $x-a x^2/\sqrt y-\beta_j x^2/y-\gamma_j y$。定义
$$
 \begin{aligned}
 \phi(a,\beta,\gamma)&=\sup_{x,y\ge0}
         \left(x-a x^2/\sqrt y-\beta x^2/y-\gamma y\right),\\
 F(a,\beta,\gamma)&=a+\sum_{j=1}^b
 \left((u_j-u_{j+1})\beta_j+(v_j-v_{j+1})\gamma_j
                      +\ell_j\phi(a,\beta_j,\gamma_j)\right),\\
 g(a)&=\min_{0\le\beta_1\le\cdots\le\beta_b,\ 
             0\le\gamma_1\le\cdots\le\gamma_b} F(a,\beta,\gamma).
 \end{aligned}                                                     \tag{Pa7}
$$
在上确界中只取两个分式都有限的点。第二行的线性项由分部求和得到，每个系数非负。$\phi$ 是仿射函数族的上确界，故凸、下半连续，对三个参数分别非增，并且取值非负。

有 $\widehat\Omega=\min_{a\ge0}g(a)$。为说明等号，考虑由全部实际资源消耗和负收益构成的向量，再允许各分量任意增大。所得集合凸且闭。事实上，收敛的上界向量控制总 $y$ 与总 $x^2/y$，因而控制所有 $x,y$。取收敛子列，再用下半连续性即可。给定预算和负最优值构成该集合的边界点。取此处支撑超平面，法向量取指向集合内部的一侧，各坐标权重非负。负收益的权重必为正，否则全零解的资源消耗严格小于每个正预算，与支撑性矛盾。把该权重归一到 1，得到一组非负乘子，使所有坐标上的拉格朗日上确界加上预算线性项等于 $\widehat\Omega$。反向不等式直接把可行解代入即可。

固定 $a$ 时，令所有 $\beta_j=\gamma_j=1$ 即可使 $\phi=0$。设 $L=u_1+v_1$，则 $a\le g(a)\le a+L$。线性代价至少为 $u_b\beta_b+v_b\gamma_b$，故最小值可在 $\beta_b\le L/u_b,\gamma_b\le L/v_b$ 中取得。由联合凸性和参数非增性，分别有
$$
  g\ \text{为凸函数},\qquad g(a+\Delta)\le g(a)+\Delta
                  \quad(\Delta\ge0).                            \tag{Pa8}
$$
第一条用两组最优乘子的凸组合，第二条保持原乘子不变。

## 6　每个网格点只需一次二次方程

实际求值只需 $a,\beta,\gamma>0$。先固定 $y$ 优化 $x$，得
$$
 \phi=\max_{y\ge0}\left(\frac{y}{4(a\sqrt y+\beta)}-\gamma y\right).
$$
令 $w=a\sqrt y+\beta$。括号内函数对 $y$ 的导数为 $(w+\beta)/(8w^2)-\gamma$，随 $y$ 严格下降。若 $4\beta\gamma\ge1$，则 $\phi=0$。否则
$$
 w=\frac{1+\sqrt{1+32\beta\gamma}}{16\gamma},\qquad
 d=\frac{w-\beta}{a},\qquad
 \phi=\frac{a d^3}{8w^2}.                                       \tag{Pa9}
$$
最后一步由 $w+\beta=8\gamma w^2$ 代回。最优坐标为 $y=d^2,\ x=d^2/(2w)$。

## 7　二维前缀最小值

两列乘子共用正网格 $z_l=(\delta/L)(1+\delta)^l$，从 $l=0$ 起，至首个不小于 $\max(1,L/u_b,L/v_b)$ 的点为止。由 $u_b,v_b\ge h^4$、$1\le L\le(1+\delta)(h^{-2}+1)$，网格点数也是 $O(J)$。令 $G(a)$ 为两列乘子均限在网格上的最小值。将连续最优乘子逐个向上取整，非减次序保留，每个新值至多为旧值的 $1+\delta$ 倍再加 $\delta/L$。全部线性系数之和为 $L$，非线性项只会下降，故
$$
                  g(a)\le G(a)\le(1+\delta)g(a)+\delta.         \tag{Pa10}
$$

用 $F_j(l,k)$ 表示 (Pa7) 求和号中第 $j$ 项在 $\beta_j=z_l,\gamma_j=z_k$ 处的值。令 $D_0(l,k)=0$，逐块计算
$$
 D_j(l,k)=F_j(l,k)+\min_{l'\le l,\ k'\le k}D_{j-1}(l',k'),
 \qquad G(a)=a+\min_{l,k}D_b(l,k).                               \tag{Pa11}
$$
两个前驱指标的限制恰好是两列非减。每层先沿行取前缀最小值，再沿列取前缀最小值，便得到全部矩形的最小值。只保留前后两层，单次评价耗时 $O(bJ^2)$，空间 $O(J^2)$。

## 8　有误差的三分搜索

由 (Pa5)、(Pa6) 及 $g(a)\ge a$，某个最优 $a$ 位于 $[0,2n]$。若它小于 $\delta$，按 (Pa8) 向右取到 $\delta$ 至多损失 $\delta$。故区间 $[\delta,2n]$ 上的最小值 $g_*$ 至多为 $\widehat\Omega+\delta$。

每轮取当前区间的两个三分点 $x<y$。若 $G(x)\le G(y)$ 则丢弃 $y$ 右边的部分，否则丢弃 $x$ 左边的部分。区间长度至多 $\delta$ 时再评价右端点。记全部评价值中最小者为 $D$，包括已经离开当前区间的点。

需要处理比较误差，因为网格函数 $G$ 未必凸。若第一次丢掉所有原区间最小点时保留了左边，取被丢弃的最小点 $a_*>y$。由 $a_*-y\le y-x$、$g$ 的凸性和 (Pa10)，
$$
  g(y)-g_*\le g(x)-g(y)\le\delta g(y)+\delta .
$$
丢掉左边时交换 $x,y$ 即可。仅这一轮已评价过的点就给出 $g$ 值至多 $(\widehat\Omega+2\delta)/(1-\delta)$。若一直保留了某个最小点，末轮右端点由 (Pa8) 给出 $g$ 值至多 $\widehat\Omega+2\delta$。两种情况均有
$$
 \begin{aligned}
 (1-\delta)\Omega&\le\widehat\Omega\le D\\
 &\le(1+\delta)\frac{\widehat\Omega+2\delta}{1-\delta}+\delta
 \le (1+7\delta)\Omega .
 \end{aligned}                                                     \tag{Pa12}
$$
末步用 $\Omega\ge1$、$\delta\le1/16$。取 $D_{\rm out}=RD$ 得 (Pa2)。这里仅使用首次误删的比较，不把误差乘上迭代次数。共需 $O(\log(2n/\delta))$ 次评价，结合第 4 节和 (Pa11) 即得 (Pa3)。

## 9　有限核验的范围

[核验程序](paired_test.py)用二分求驻点来独立核对 (Pa9)。在 12 张小表上穷举 2,165 对非减乘子序列，与 (Pa11) 比较。另检查预算压缩、凸性，以及第一次比较就丢掉最小点的两种情形。

9 组取等例子先选正的非减乘子，逐项求出使 (Pa7) 的上确界达到的坐标，再把实际消耗设为各项预算。原始值和对偶值相等，故知道最优值。还检验了乘积上界不紧的秩一例子、奇异值全相等的例子和零预算。在等奇异值例子中 $K=V_0=1$，$U_0=\sqrt n$，各尾界沿用第零项。取 $d_i=n^{-1/2},s_i=n^{-1/4}$ 即达到 (Pa5) 的 $n^{1/4}$。

[运行记录](paired_test-results.json)包含 1,802 次比较。完整网格的 13 组正值例子取 $\varepsilon=1/2$ 或 $1$，最大网格边长为 160。程序没有测试极小步长的完整搜索，也没有测定大规模运行时间。实数算术下的误差保证依赖以上证明。
