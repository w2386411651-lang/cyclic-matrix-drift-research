# 为什么只需考察接近均匀的谱

## 1　筛选可能达到上界的序列

记 $J=n(V/D-1)/\xi^2$。证明上界只需考虑
$$
              Q=(A-J/\rho)/\epsilon
$$
有上界的序列。前稿 (T4)、(U6)、(U7) 给出 $n/D=1+O(\xi)$，以及
$$
 T-D\le\eta h\max_{j}(j-1)\lambda_j+O(\eta h^2+h^4).
$$
除以 $\eta\xi$，余项为 $o(1)$。因 $(j-1)\lambda_j\le1-1/j$，有 $h/\xi\to1$，$\delta=o(1)$。所以 $B_p$ 一致正定。

由 (R3) 构造的全圈相较 $E(w)$ 最多再损失 $\eta(\sum L_j-h\sum Y_j)$。用 $\sum L_j=h+O(h^2)$ 与 (R2)，有
$$
 \frac{J}{\rho}\le 1-\sum Y_j+\frac{E(v)-E(w)}{\eta\xi}
              +O(\xi)+O\left(\frac{\xi^2}{\epsilon^2}(\delta+h)^2\right).
                                                                    \tag{R4}
$$
由 $\sum Y_j\le1+O(h)$，即便括号为负，去掉 $h/\xi$ 最多产生 $O(\xi)$ 误差。这里 $n/D$ 带来的相对误差可用上面的粗界直接吸收到 $O(\xi)$。

## 2　先固定目标谱

对每个 $p$ 都有
$$
 d_p(G)\ge\sum_{i\in G}\operatorname{tr}
       [(I-\lambda_{\min}(B_p)B_p^{-1})Z_i^p].
$$
因为 $Z_G^p\preceq t B_p$，可取 $t=\operatorname{tr}(B_p^{-1}Z_G^p)$，在 $t>1$ 时直接用半正定性。右边逐步与用 $S,X_i$ 的对应值相差 $O(h)a_i$。取各步对 $p$ 的最小值，总和为 $n\delta+O(h)$，放到倒数第二轴。因各步所用仅为 $O(\delta+h)a_i$，可从每步 $(1-Ch)a_i$ 中未用的量取足 $v_n$ 给末轴，常数 $C$ 使该步总量不超过任一 $\operatorname{tr}Z_i^p$。

以 $w=v$ 代入 (R4)，得 $(n-1)\delta\le O(\epsilon)+o(1)(\delta+h)^2$，故 $\delta=O(\epsilon)$。此后 (R4) 两个误差之和为 $o(\epsilon)$。