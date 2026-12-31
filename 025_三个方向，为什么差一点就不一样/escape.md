# 质量分散到无穷多个方向时

## 1　另加一组均匀的小坐标

最后设 $p=\sum\lambda_j<1$。取 $b_0$ 足够大使 $1/b_0<\epsilon$。此处 $b_0$ 仅表示额外维度。记 $P$ 为前 $m$ 轴投影，$T=\operatorname{tr}((I-P)S)$。选充分大的固定 $m$ 及固定 $\alpha>0$，使最终有
$$
 2\lambda_{m+1}(S)<\alpha,\qquad
 m\alpha<\epsilon T/2,\qquad \alpha<\epsilon T/(2b_0).
$$
这是因为 $T$ 的下极限至少为 $1-p>0$，且单调可和序列满足 $m\lambda_{m+1}\to0$。取辅助总矩阵及非散余原子
$$
 \begin{aligned}
 S'&=(PSP+\alpha I_m)\oplus (T-m\alpha)I_{b_0}/b_0,\\
 X'_i&=(1-\epsilon)\left[PX_iP\oplus
                    \operatorname{tr}((I-P)X_i)I_{b_0}/b_0\right].
 \end{aligned}
$$
压缩块只在 $P$ 的像内书写。补到散余位置的矩阵为正，其迹至多为 $t_*+\epsilon$。平方迹变化至多 $O(\epsilon)$，因为原尾部平方迹至多 $\lambda_{m+1}(S)T$。

## 2　逐项胜过原来的谱

对 $Y=S-X_I$，有 $\lambda_j(Y)\le\lambda_j(PYP)+\lambda_{m+1}(S)$，$j\le m$。这是第 06 节的分解配合特征值单调性。$S'-X'_I$ 在前块至少为 $PYP+\alpha I_m$，在后块每一项至少 $\epsilon T/(2b_0)>\alpha$。所以它在前 $m+b_0$ 项逐项都比 $Y$ 至少大 $\alpha/2$，将 $Y$ 的谱按需补零。

辅助问题只有 $m+b_0$ 维，最终不超过 $l$。按第 08 节截断散余量并删除极小窗口，即满足 (V7)。综上，所有子列均有
$$
                \limsup U_l\le F_{N,G}(\rho)+O_\rho(\epsilon).
$$
令 $\epsilon\downarrow0$，同 (V8) 和第 03 节合并，得到 (V1)。