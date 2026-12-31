# 下一条边的平方可以补足本条缺口

## 1　换表时的额外扣减

记 $d_j=(b_j-C)_+$。对 $2\le j\le k$，若 $b_j\le r C$，则
$$
 C u_j-b_j(h'_{j-1}-h_j)
 \ge -d_j u_j+(b_j/r)u_{j-1}.                                     \tag{F11}
$$
同表时差为零且 $u_j=u_{j-1}$。换表时，设早于 $j$ 的权重中，前一表有 $v$，当前表有 $w$，其余有 $q$。则 $u_j=v+q,\ u_{j-1}=w+q$。又 $h'_{j-1}\le1+v$，$h_j\ge1+w/r$，由此得 (F11)。

## 2　分别配给每一条边

把 (F11) 乘 $\lambda_j$。其最后一项配给 $R_{j-1}$。对 $i<k$ 把 $\sqrt{\lambda_{i+1}}$ 当作自由变量作二次最小化，得到
$$
 R_i+\frac{b_{i+1}}r\lambda_{i+1}u_i
 \ge\frac{\lambda_i h_i u_i}{b_{i+1}(r h'_i+u_i)}
 \ge\frac{\lambda_i u_i}{r^2 b_{i+1}} .
$$
用到 $h_i\ge1,\ h'_i\le P_{c_i}\le r-u_i$。同样，末边给出
$$
 R_k+b\lambda_{k+1}u_k\ge\frac{\lambda_k h_k u_k}{bP}
             \ge\frac{\lambda_k u_k}{rb}.
$$
每个平方只用一次。因 $u_1=0$，结合 (F9) 至 (F11)，要证 (F8) 只需
$$
 \begin{gathered}
 b_j\le r C\ (j\le k),\qquad
 (d_j+1/250)b_{j+1}\le1/r^2\ (j<k),\\
 (d_k+1/250)b\le1/r .
 \end{gathered}                                                     \tag{F12}
$$
