# 用同一段乘积连接两种损失

## 1　将两个小量相乘

置 $b=m+\lfloor4\eta^2\sqrt L\,m\rfloor=m(1+o(1/L))$，$h=p-b$。由 $e_m(H)\le E_i$ 有 $\sigma_{b+1}(H)\le uL^{-1/4}$。令
$$
 C=(uI-A)A^{-1},\qquad Q=H(uI-H)^{-1}.
$$
若逆不存在，先把这里的 $u$ 换为附近可逆的参数，以下消去 $Q$ 后再取极限。由 $AX=XH$ 得 $X=CXQ$。记 $P_j$ 和 $S_j$ 分别为最大与最小 $j$ 个奇异值之积。从 $Q$ 删去前 $b$ 个奇异方向，右端改变的秩至多为 $b$，故由奇异值极值公式和外幂，
$$
 S_h(X)\le P_h(C)P_h(X)S_h(Q),\qquad
 S_b(A)\le S_b(X)\le P_h(C)S_h(Q) .
$$
第二式用 $A=XY$ 和 $S_h(X)/P_h(X)=S_b(X)/P_b(X)\ge S_b(X)$。对 $j>b$，在 $H$ 的第 $j$ 个及以后右奇异向量所张空间上，$uI-H$ 至少放大 $u-\sigma_j(H)$ 倍。取该空间的像得 $\sigma_j(Q)\le\sigma_j(H)/(u-\sigma_j(H))$。故
$$
 S_h(Q)^{1/h}\le\frac{E_i}{u(1-L^{-1/4})\sqrt h}
                         \le(1+o(1))\eta/R.
$$

## 2　常数项

对 $j=b,h$，$P_j(A)\le u^j(N/j)^{j/2}=u^j e^{o(N)}$，结合行列式得 $S_j(A)\ge u^j e^{-o(N)}$。因此
$$
 P_h(C)\le\frac{(Nu^2\rho/h)^{h/2}}{S_h(A)}
                \le\rho^{h/2} e^{o(N)} .
$$
合并以上各式并用 $B\ge\log(1/u)$。因 $h/(bR^2)=(1+\rho)/a^2+o(1/L)$，且 $\eta\ge1/R,\ \rho\ge L^{-3}/2$，有
$$
 \begin{aligned}
 B/R^2&\ge\frac{1+\rho}{a^2}(L-\log\eta-\tfrac12\log\rho)-o(1)\\
      &\ge L+2\eta L+\rho L-\log\eta-\tfrac12\log\rho-o(1).
 \end{aligned}
$$
末式用 $1-a=\eta-1/R$。两项分别在 $\eta=\rho=1/(2L)$ 取最小，得 $L+\tfrac32\log L+\tfrac32(1+\log2)-o(1)$，与构造吻合。
