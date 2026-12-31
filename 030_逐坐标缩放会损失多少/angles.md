# 把所有复矩阵压到一条实曲线上

## 1　先固定两个乘积的奇异值

令 $p>0$，记 $x=\|AB\|_*/(2\sqrt p),\ y=\|BA\|_*/(2\sqrt p)$。这里星号范数表示奇异值之和。先设 $x\le y$。把 $A,B$ 各自的奇异值写成相应行列式模的平方根乘以 $e^{\pm r},e^{\pm s}$，$r,s\ge0$。令
$$
 L=\cosh(r+s),\quad M=\cosh(r-s),\quad
 1\le M\le x\le y\le L\le L_0=(1+p)/(2\sqrt p).
$$
最后一个界来自收缩。两次奇异值分解之间有两个酉矩阵，元素模长分别由第一象限的角 $\theta,\beta$ 表示。逐项展开总平方范数和迹即得
$$
 \begin{aligned}
 x^2&=L^2\cos^2\theta+M^2\sin^2\theta,\qquad
 y^2=L^2\cos^2\beta+M^2\sin^2\beta,\\
 \frac{|\operatorname{tr}AB|}{2\sqrt p}
      &\le L\cos\theta\cos\beta+M\sin\theta\sin\beta
       =x\cos(\omega-\beta),\qquad \cos\omega=L\cos\theta/x .
 \end{aligned}
$$
不等式只用三角不等式，两个酉矩阵分别取旋转 $\theta,-\beta$ 即可取等。

## 2　选择伸缩程度

令 $f(z)=\sqrt{(z^2-M^2)/(L^2-z^2)}$。对固定 $x,y$ 和 $\Delta=\omega-\beta$ 直接求导，
$$
 \begin{aligned}
 (L^2-M^2)\partial_L\Delta&=-L f(y)+M f(x)\le0,\\
 (L^2-M^2)\partial_M\Delta&=-M/f(y)+L/f(x)\ge0 .
 \end{aligned}
$$
内部求导后取端点极限。$x=y$ 时直接用核范数界即可。因此正角差在 $L=L_0,M=1$ 时最小，负角差只须用 $\cos\Delta\le1$。

在 (R8) 中 $x\le\sqrt{H+2p}/(2\sqrt p)$，而 $p\ge p_0>l^2$ 保证 $y\ge(l+p/l)/(2\sqrt p)$。这两个界依次非降排列，因为 $(p/l-l)^2\ge H-2p$。增大 $x$、减小 $y$ 只会使正角差变小。取上述边界值与 $L_0,1$，正是 (R9) 的角。

令 $A=\operatorname{diag}(1,\sqrt p),\ B=R_\theta A R_{-\min(\alpha,\phi)}$，其中 $R$ 为实旋转，$\cos\theta=\sqrt{H-2p}/(1-p)$。有 $1+p^2-H>0$，因该式在 $p_0$ 为 $(1-l^2)(1-H+l^2)>0$。故角度存在。缩小第二个角只会增大 $y$、降低 $BA$ 的小奇异值。构造达到 (R9)。