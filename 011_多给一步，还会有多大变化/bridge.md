# 用两个参数逼近任意长的最优解

## 1　两端有显式递推

取 $N=G=k+1$。附录 A 的推导从两端出发，分别使用同一递推 $z\mapsto(z+h^2)/(1+z)$。当 $0<h<1$，起点高于 $h$ 时两端序列都下降到 $h$。将它们在中间接上，误差只受接缝附近的两个数控制。以下给出原权重的统一常数，避免把渐近结论直接用于某个有限步数。

## 2　消去增长的变量

取 $0<h\le1/20$，$3/2\le p\le2$，令
$$
 \begin{aligned}
 y&=h^2,\quad v=py,\quad \beta=r-v^2,\quad
 \theta=\operatorname{atanh}h,\quad b=-\log(1-y)/y,\\
 w&=(1+v)/(1+p),\quad t=pw,\quad X=\beta/t,\\
 K_0&=[\log\beta-\log(1+v)+2\theta]/b,\\
 f(h,p)&=\beta/(2t)-1-v-K_0+y+2h .
 \end{aligned} \tag{J4}
$$
解 $f=0$，再取 $N=K_0/y$，就得到附录 (H1) 的两式。其中 $U=y$，$v=t+w-1$。定义
$$
 F=Ny-2h+v,\qquad D^\circ(N)=2\beta F .
$$
附录 (H5) 给出 $D_{N-1}$ 与 $D^\circ(N)$ 之间的双侧误差，(H7) 给出
$$
 (D^\circ)'(N)=2\beta[y+(1-y)\log(1-y)] . \tag{J5}
$$
这里对连续近似求导。离散最优值与它的偏差只通过上下界进入比较。
