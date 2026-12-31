# 在给定维度和信号代价下，最多能漏掉多少

## 1　两个参数一起固定

固定 $k,d$ 和最小维度 $n\ge2$。在所有至少含一个正秩的测量表上，定义
$$
      \mathcal D(n,B)=\sup_{(I_i)}\frac{\mathcal M}{\Phi}.
$$
同一个比值的分子与分母使用相同的尺寸、信号代价和秩表。下文 $\asymp$ 表示上下均由只依赖 $k,d$ 的正常数倍控制。

若 $\beta=1$，则 $\mathcal D\asymp1$，上界见 (G19)，下界可只测正秩 $n-1$，此时 $\Phi\le\sqrt2$ 且 $\mathcal M\ge1$。下设 $\beta>1$。令 $(p,t)$ 是 (G19) 中使指数最大的整数对。它唯一，因为指数严格随 $t/p$ 下降且该分数已约分。记
$$
 l=(g+1)p-kt,\qquad
 b=\lfloor k/l\rfloor-1\ge2,\qquad \alpha=\beta/4\in(1/4,1/2).
$$

## 2　联合量级公式

令 $L_j(x)$ 为连续取 $j$ 次自然对数，$L_0(x)=x$。只在自变量充分大时使用。令
$$
 U=\frac{B}{L_{b-1}(B)},\qquad Y=\max\left(\sqrt U,\frac{B}{\log n}\right).
$$
则对充分大的 $B$，一致地对所有 $n\ge2$ 有
$$
 \boxed{\quad\mathcal D(n,B)\asymp1+\frac{U^\alpha}{\sqrt Y}.\quad} \tag{G22}
$$

例如十二步看九步时 $b=2,\alpha=1/3$，故
$$
 \mathcal D(n,B)\asymp 1+
 \min\left\{(B/\log B)^{1/12},
            \frac{\sqrt{\log n}}{B^{1/6}(\log B)^{1/3}}\right\}.
$$
第二项受两种条件中较紧的一项控制。固定 $n$ 而不断放宽信号限制，原指标相对最坏倍率的不足不会一直增大。这里讨论两种数学量之比，并非实际系统的效率随 $B$ 改变的规律。