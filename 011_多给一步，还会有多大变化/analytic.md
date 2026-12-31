# 指数精度的近似式与全部固定阶差分

起点为第 02 节的 (J3)，即有限步稿的 (S1)。记 $D_k$ 为单表得分，$N=k+1$，$c=r-1$，$\ell=\log r$。只需
$$
 1<r<2+2\ell.
$$
此条件在原权重 $r=7/3$ 成立。对多表的转用限于已证明单表化的权重。所有误差阶先固定 $r$。下文的 $U$ 与 (S1) 的成本比 $u$ 是不同变量。

## 1　只需求两个实数

令 $s=N^{-1/2}$，求 $h,v$，并记
$$
 U=h^2,\quad L=-\log(1-U),\quad
 \theta=\operatorname{atanh}h,\quad F=NU-2h+v,\quad \beta=r-v^2 .
$$
方程是
$$
 \begin{aligned}
 NL-2\theta&=\log\beta-\log(1+v),\\
 2v(F+1-U)&=\frac{\beta(v+U)}{1+v}.
 \end{aligned} \tag{H1}
$$
令 $h=sH,\ v=s^2V$ 后，第二式除以 $s^2$。在 $s=0$ 附近两式均实解析，首式用 $-\log(1-s^2H^2)/s^2$ 的可去奇点。极限方程为
$$
 H^2=\ell,\qquad 2V(1+H^2)=r(V+H^2).
$$
取 $H_0=\sqrt\ell,\ V_0=r\ell/(2+2\ell-r)$。雅可比矩阵为下三角，对角元为 $2\sqrt\ell$ 与 $2+2\ell-r$。故在此点存在唯一局部实解析支。定义
$$
 X=2(F+1-U),\quad t=\beta/X,\quad w=1-t+v,\quad
 a=2(1-U),\quad D^\circ(N)=2\beta F .
$$
由 (H1) 有 $vw=tU$ 和 $1-w=t(1-U)/(1+v)$，从而
$$
 X(1-w)=e^{(N-1)L-2\theta},\qquad
 c+w^2-t^2=t(X-a),\qquad D^\circ=X(c+w^2-t^2).
 \tag{H2}
$$
写 $t_0=r/(2+2\ell)$。由 $r>1+\ell$ 和参数假设可知 $1/2<t_0<1$。因此 $w\to1-t_0$，$0<h<w<1$，$0<a<X$，$0<t^2-w^2<c$ 对充分大 $N$ 成立。最后一对严格不等式也可由极限 $2t_0-1>0$ 和 $r-2t_0>0$ 直接看出。

## 2　两条精确的半无限解

令 $\phi=\operatorname{atanh}(h/w)>\theta$，
$$
 z_i=h\coth(i\theta),\qquad b_j=h\coth(\phi+(j-1)\theta).
$$
有 $z_1=1,\ b_1=w,\ b_0=w/t$。后一等式由 $b_0=(w-U)/(1-w)$ 与 $vw=tU$ 得到。这两条数列都满足
$$
 z_{i+1}=\frac{z_i+U}{1+z_i},\quad
 z_{i-1}=\frac{z_i-U}{1-z_i},\quad
 z_{i-1}+z_{i+1}=\frac{a z_i}{1-z_i^2}.
 \tag{H3}
$$
左端从 $i=2$ 开始用后两式，右端以 $b_j$ 代 $z_i$，从 $j=1$ 起成立。这使第 03 节的切平面斜率在两端内部为零，此处乘积参数取理想值 $a$。取 $m+n=k,\ m,n\ge2$，依次拼合
$$
 \sqrt{q_i}\ =\ z_1,\ldots,z_m,b_n,\ldots,b_1 .
$$
记 $\delta=z_m-h,\ \eta=b_n-h$，
$$
 A=\prod_{i=2}^k(1-q_i)^{-1},\quad
 S=\sum_{i=1}^{k-1}\sqrt{q_i q_{i+1}},\quad
 S_0=(k-1)U+1+w-2h.
$$
则
$$
 \begin{aligned}
 A&=aX/R,\qquad
 R=\frac{(1+h+\delta)(1+h+\eta)}{(1+h)^2},\\
 S&=S_0-(1-h)(\delta+\eta)+\delta\eta,\qquad
 X+a=2S_0+2t.
 \end{aligned} \tag{H4}
$$

确实，由 (H3) 有 $1-z_{i+1}=(1-U)/(1+z_i)$。因此左侧 $\prod_{i=2}^m(1-z_i^2)=(1-U)^{m-1}(1+z_m)/2$，右侧 $\prod_{j=1}^n(1-b_j^2)=(1-U)^{n-1}(1-w)(1+b_n)$。相乘并用 (H2)，即得 $A$。每条边满足 $z_i z_{i+1}=U+z_i-z_{i+1}$。分别累加两条尾，再补上交界项 $z_m b_n$，即得 $S$。

## 3　两边误差都只用交界附近的量

记
$$
 \begin{aligned}
 B&=\delta^2+\eta^2,\quad \lambda=t(1-a/X),\\
 d&=t(b_n-z_{m+1})/z_m,\qquad e=t(z_m-b_{n+1})/b_n,\\
 E&=2t\delta\eta+\frac{d^2+e^2}{2ta}.
 \end{aligned}
$$
对满足第 1 节正性条件且 $(t+B)^2-w^2<c$ 的任一解，具备显式误差界
$$
 -X B(2t+B)\ \le D_k-D^\circ(N)
          \le X E+\frac{E^2}{4\lambda}. \tag{H5}
$$

下界。由 (H4) 得
$$
 g=X+A/X-2S-2t=a(1/R-1)+2(1-h)(\delta+\eta)-2\delta\eta.
$$
用 $[(1+x)(1+y)]^{-1}\le 1-x-y+x^2+xy+y^2$ 对 $x,y\ge0$ 成立，取 $x=\delta/(1+h), y=\eta/(1+h)$ 得 $g\le2B$。故在 (S1) 取成本比 $(t+B)^2-w^2$ 即是可行点，下界得证。

上界。任取 (S1) 可行点 $x,p$ 与 $u$，令 $b=\sqrt{p_k+u}$，$D=x(c+p_k-b^2)$。与第 03 节一样，
$$
 2\sqrt{\lambda D}
 \le\lambda x+c+p_k-b^2-t(x+A(p)/x-2S(p)-2b).
$$
其中 $-b^2+2tb\le t^2$。另用 $y\ge 1+\log y$，
$$
 -tA(p)/x\le-ta\big[1+\log(A(p)/(aX))+\log(X/x)\big].
$$
标量项 $(\lambda-t)x+ta\log x$ 在 $X$ 取到最大值。余下关于 $p_2,\ldots,p_k$ 的函数，略去常数为
$$
 2tS(p)+p_k+ta\sum_{i=2}^k\log(1-p_i).
$$
由于几何平均凹且对数项的二阶导不超过 $-ta$，此函数由任一点切平面减去 $ta/2$ 乘距离平方从上控制。取拼合点 $q$，由 (H3) 和 $b_0=w/t$，仅第 $m,m+1$ 个偏导可能非零，分别是 $d,e$。故能再提高的量至多为 $(d^2+e^2)/(2ta)$。

利用 $D^\circ=\lambda X^2$ 与 (H4)，上述上界在 $p=q,x=X,b=t$ 的值等于
$$
 2\lambda X+2t(S-S_0)+ta\log R\ \le\ 2\lambda X+2t\delta\eta.
$$
最后一步用 $\log R\le(\delta+\eta)/(1+h)$。所以 $2\sqrt{\lambda D}\le2\lambda X+E$，平方整理得 (H5)。

## 4　所有代数阶之外的误差

取 $m=\lfloor k/2\rfloor$，$n=k-m$。由显式双曲函数式，
$$
 0<\delta=\frac{2h}{e^{2m\theta}-1},\quad
 0<\eta=\frac{2h}{e^{2(\phi+(n-1)\theta)}-1}\le\delta .
$$
有 $2m\theta=\sqrt{\ell N}+O(1)$。另外，$\delta$ 与 $\eta$ 的指数参数之差为 $O(h)$，因为 $0<\phi=O(h)$，且 $n-m\le1$。由均值定理，$|\delta-\eta|=O(h^2 e^{-\sqrt{\ell N}})$，同理对两尾再移一格仍成立。故 $d,e=O(h e^{-\sqrt{\ell N}})$。由 (H5) 即得
$$
 D_{N-1}=D^\circ(N)+O_r(N^{-1}e^{-2\sqrt{\ell N}}). \tag{H6}
$$
这里 $X,t,a,\lambda$ 均趋于严格正的有限常数。误差控制无需假设真最优解等于两条尾的拼合，也没有对未知误差作求导。

## 5　每个固定阶的差分

令 $N$ 连续变化。只对 (H1) 确定的解析支求导。对第一式微分有
$$
 dF=[U-(1-U)L]\,dN+
 \left[1-(1-U)\left(\frac{2v}\beta+\frac1{1+v}\right)\right]dv.
$$
代入 $dD^\circ=2\beta\,dF-4vF\,dv$，由 (H1) 第二式，$dv$ 的系数恰好为零。因此
$$
 (D^\circ)'(N)=2\beta [U-(1-U)L]. \tag{H7}
$$
因为 $U\sim\ell/N$ 且 $D^\circ(\infty)=2r\ell$，得 $D^\circ=2r\ell-r\ell^2/N+O_r(N^{-3/2})$。解析性保证对任意固定阶数都可对其收敛的半整数次幂展开逐项求导。记前向差分 $\Delta f(N)=f(N+1)-f(N)$。对任意固定整数 $j\ge1$，
$$
 (-1)^{j-1}\Delta^j D_{N-1}
    =j!\,r\ell^2 N^{-j-1}(1+O_{r,j}(N^{-1/2})). \tag{H8}
$$
证明只需将光滑部分的 $j$ 阶差分写成 $j$ 阶导数在单位立方体上的积分，再对 (H6) 的误差用三角不等式。于是每个固定阶都有最终严格符号。这里的起始步数可以依赖 $j$，不能推出在同一位置对所有差分阶成立。

## 6　头五个修正系数

记 $A_0=\sqrt{\ell}$，$C=2+2\ell-r$，$b=r/C$。有
$$
 2r\ell-D_{N-1}
  =\sum_{j=0}^4\frac{2rJ_j}{j+2}\,s^{j+2}+O_r(s^7). \tag{H9}
$$
其中
$$
 \begin{aligned}
 J_0&=\ell^2,\qquad J_1=4A_0^3,\\
 J_2&=8\ell-2b\ell^2-\tfrac23\ell^3,\\
 J_3&=10A_0-10bA_0^3-\tfrac{11}3 A_0^5,\\
 J_4&=8-24b\ell-10\ell^2+(3b+2b^3)\ell^3+\ell^4/4\\
    &\quad +3b^2\ell^2\left[1+\ell-\ell(2+\ell)/r\right].
 \end{aligned}
$$

具体地，令 $H=A_0+s+a_2s^2+a_3s^3+a_4s^4+O(s^5)$，$V=v_2+v_3s+v_4s^2+O(s^3)$。在 (H1) 按次幂比较，
$$
 \begin{aligned}
 v_2&=b\ell,\quad v_3=2bA_0,\quad
 T=1-\ell^2/2-b\ell,\quad a_2=T/(2A_0),\\
 a_3&=-b-2\ell/3,\\
 v_4&=b(1+T)-\frac{b\ell}{C}\big((2+2\ell)b\ell-2\ell-\ell^2\big),\\
 2A_0 a_4&=-v_4+(1/2-1/r)v_2^2-a_2^2-2A_0^3 a_2-\ell-\ell^3/3.
 \end{aligned}
$$
代入 (H7)，有
$$
 \frac{(D^\circ)'(N)}{rs^4}
 =\left(1-\frac{v^2}{r}\right)
   \left(H^4+\frac{s^2}3 H^6+\frac{s^4}6 H^8\right)+O_r(s^5).
$$
右侧从 0 到 4 次项即 $J_j$。从 $N$ 到无穷积分，再用 (H6)，得到 (H9)。

原权重 $r=7/3$ 时，(H9) 五项系数按次序约为
$$
 \begin{aligned}
 &1.67513188317,\quad 4.85288144987,\quad 4.56366594530,\\
 &-6.14774126191,\quad -15.17040914196 .
 \end{aligned}
$$
换成矩阵表系数须整体乘 $\sqrt3$。本次只用单表公式重新导出了前两项，并给出其后三项。
