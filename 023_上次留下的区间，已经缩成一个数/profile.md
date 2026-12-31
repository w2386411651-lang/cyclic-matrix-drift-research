# 一条为离散节点留出空间的曲线

## 1　沿长度方向略微伸长

取小的 $h>0$，$q=e^h$，令
$$
 \lambda=\left(\frac1m\sum_{j=1}^m q^{-j}\right)^{-1}
    =1+\tfrac12(m+1)h+O(h^2),\qquad
 V_0=(X_*-1-1/\lambda)/2 .
$$
在各表用同一条辅助曲线，以 $s=\lambda t$ 记长度，定义
$$
 V(\lambda t)=\begin{cases}
 V_0,&0<t<1,\\
 1/\lambda+V_0-(1+\log t)/\sqrt\lambda,&1<t<r,\\
 0,&t>r .
 \end{cases}
$$
中段最小值为 $(1-1/\sqrt\lambda)^2/2+L(1-1/\sqrt\lambda)\ge0$。由积分，中段有 $p(\lambda t)=1/\lambda+V_0-\log(t)/\sqrt\lambda$，$Z(\lambda t)=X_*-t$。置 $p_r=p(\lambda r)$，则每表能量为
$$
        E_\lambda=\lambda r p_r^2-X_*+r
                         =E_*+rL(\lambda-1)+O(h^2).                 \tag{L14}
$$

## 2　主区间之外可以跳得更远

令 $F(t)=X_*-Z(\lambda t)$，$t>0$。它连续严格递增。直接计算，
$$
 t-F(t)=\begin{cases}
 (t-1/\sqrt\lambda)^2/t-(1-1/\sqrt\lambda)^2,&t<1,\\
 0,&1\le t\le r,\\
 (t-r\sqrt\lambda p_r)^2/t-r(\sqrt\lambda p_r-1)^2,&t>r .
 \end{cases}
$$
所以对任意固定 $U>r$，可取 $\eta=C_{m,r,U}h^2$，使所有 $0<t\le U$ 满足
$$
         t-F(t)+\eta\ge c_0\operatorname{dist}(t,[1,r])^2 .
$$
在零附近第一式趋于无穷，远离零后用平方配方即可。