# 若一个坐标超过平均值

## 1　用一个实变量表示全部限制

仍取 (R11) 的二阶问题。若 $u>1$，必有 $v<1$。记 $x=\log u,\ y=-\log v$，第 $i$ 步对角元为 $(e^{-x_i},e^{-y_i})$。因存在 (R12) 的正值构造，零坐标另需比较。若 $v=0$，则 $u\le\sqrt2$ 且 $u\le1/q$，可把第二坐标各步改成足够小的正数，只要第一坐标各约束有余量。先将第一坐标各步等比例缩小，再取极限即可。所以取正坐标的上确界足够。

取 $c$ 为 $\sum_{i=1}^m\min(c,L_i/L)=1+c$ 的最小非负根。有 $0<c\le1$，且至少两项 $L_i\ge cL$。这是因为左边减右边从 $-1$ 出发，在第二大权重处已非负。定义
$$
 \begin{gathered}
 x_c=\tfrac12\log(2-e^{-2cL}),\qquad S(x)=-\tfrac12\log(2-e^{2x}),\\
 \theta_i(x)=\max(0,-\tfrac12\log(1+e^{2L_i}-e^{2x})),\\
 Y(x)=\big(L+S(x)+\sum_{i=1}^m\theta_i(x)\big)/m,\qquad
 y(x)=\max(S(x),Y(x)).
 \end{gathered}
$$
则完整答案是
$$
       \frac Dq=\max\left\{1+e^{-\Delta/m},
                \ \max_{0\le x\le x_c}(e^x+e^{-y(x)})\right\}.    \tag{R13}
$$

## 2　必要条件和达到方法

漏 0 得 $y-y_0\ge S(x)$，因第一项至少为 $q e^x$。漏掉 $i>0$ 时第二项必不大于 $q$，结合总量条件得 $y_i\le y-\theta_i(x)$。而 $\sum_{i>0}y_i=L+y-y_0\ge L+S(x)$，故 $y\ge y(x)$。

对 $0\le x\le x_c<cL$，取 $x_0=0,\ y_0=y(x)-S(x)$。把 $L+S(x)$ 分到各区间 $[0,y(x)-\theta_i(x)]$，因 $\theta_i\le S$ 且总容量足够。把 $L-x$ 分到 $[0,(L_i-x)_+]$。总容量足够由 $\sum_i\min(x,L_i)\le L+x$ 得出。若 $L_i<x$，第一坐标的步长 $x_i=0$，由 $\theta_i$ 的定义保证总量。若 $L_i\ge x$，两项分别至多为 $q e^{L_i},q$。构造成立。