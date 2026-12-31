# 固定节点后，斜率可精确消去

## 1　一个带权上界

以 $\lambda_i\ge0$ 乘 (F3) 的第 $i$ 条，最后一条用 $\lambda_{k+1}$，令总和为 $\Gamma$。写
$$
 P_c=1+\sum_{j:c_j=c}\lambda_j,\quad
 U_i=1+\sum_{j\ge i:c_j=c_i}\lambda_j,\quad U'_i=U_i-\lambda_i,
 \quad h_i=P_{c_i}/U_i,\quad h'_i=P_{c_i}/U'_i .
$$
所有带表号的和只到 $k$。把右端加权求和再减去总能量，关于斜率的最大值为
$$
 \Phi_s(\lambda)=\sum_{i=1}^k
 \left(\lambda_{i+1}s_i+\frac{\lambda_i h_i h'_i}{s_i}\right).
                                                                    \tag{F4}
$$

## 2　为什么能逐项配方

对同一张表，$j^+$ 指同表下一节点，末项取 $s_{j^+}=\infty$。令 $f_s=\mathbf 1_{[0,s]}/s,\ f_\infty=0$。函数 $e_j=f_{s_j}-f_{s_{j^+}}$ 两两正交，平方范数 $D_j=1/s_j-1/s_{j^+}$。它们张成该表的阶梯函数，写 $V_c=\sum_j v_j e_j$。

在 $s_i$ 以前，$j\ge i$ 的项为常数，较早各项积分为零。因此 $B_c(s_i)/s_i=\sum_{j\ge i}v_jD_j$，去均值后的平方积分为 $\sum_{j<i}v_j^2D_j$。含门槛与能量的该表贡献为
$$
 \sum_j D_j\left[(P_c-U'_j)(1+2v_j)-U'_jv_j^2\right].
$$
唯一最大点 $v_j=h'_j-1$。代回得到 $\sum_j D_j(P_c^2/U'_j-P_c)$，逐项相减即为 (F4) 的反长度项。第 $i$ 行实际斜率为 $\sum_{j\ge i:c_j=c_i}(h'_j-h_j)/s_j\ge0$。
