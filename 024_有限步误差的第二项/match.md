# 从有限的扰动取到精确上界

## 1　收紧行数预算

定义
$$
 B_\psi=A\sum_{b=1,r}\int_{\mathbb R}
       \left(\frac1{\phi_b(x)}-\frac{\mathbf1_{\{x>0\}}}{bk}\right)dx .
$$
正半轴的差在远端为零，负半轴尾积分为 $O(1/H)$。第 15 节三部分相加，先在固定 $H>H_0$ 上展开 $\ell/h$，再令 $H\to\infty$，总行数为
$$
            G+\epsilon^{-1}(B_\psi-K_0+o(1)).
$$
其中中心截掉的 $H(1+1/r)/(L\epsilon)$ 正好对应积分里的减项。固定任意 $K_0>B_\psi$，对充分大的 $G$ 就能留出至少一行，满足 $G-1$ 的限制。

## 2　逐次取极限

把 (B18) 代入所得可行上界，取上极限，再让 $K_0\downarrow B_\psi$。来自 $h$ 的第三阶项为 $rAL^2 B_\psi$。在每个内侧，把倒数项、减项及 $\psi_b/b^2$ 合并，恰得 $(\phi_b/b-k)^2/\phi_b$。所以
$$
 \limsup_{G\to\infty}
 \frac{2rL-D_G-rAL^2\epsilon^2}{\epsilon^3}
           \le\sum_b\mathcal I_b(\phi_b).                            \tag{B19}
$$
最后用第 10 节的 $g$。令 $g_j=g$ 于 $[-j,j]$，左边延伸为常数 $g(-j)$，右边在 $[j,j+1]$ 线性降到零，此后恒为零。取 $\psi_b(x)=bk\,g_j(x/(b\sqrt k))$。由该节尾部估计，负侧倒数尾积分 $O(1/j)$，导数平方尾积分趋零，正侧误差指数衰减。于是每端代价趋于 $4rk^{3/2}/3$。合并 (B12) 和 (B19) 即证 (B4)。