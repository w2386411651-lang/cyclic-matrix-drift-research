# 质量没有丢失，但秩不断增加

现在 $p=1$，有无限多个 $\lambda_j>0$，故 $N=\infty$。这里不需要第 08 节的中间质量删除。以下所有截断位置在 $l$ 变化前固定。

## 1　只需让有限个前缀严格增大

取 $J$ 使 $\sum_{j>J}\lambda_j<\epsilon$。记 $\lambda_j(S)$ 为当前谱。再取 $q>J$，满足 $\lambda_{q+1}<\epsilon\lambda_J/4$。令
$$
     D=P_q-q e_{q+1}e_{q+1}^*,\qquad S'=S+\delta D,\quad
     X'_i=(1-\epsilon)X_i ,
$$
其中 $P_q$ 投影到前 $q$ 轴，余量放散余位置。取足够小的固定 $\delta>0$，使 $\delta q<\epsilon\lambda_{q+1}/2$，$\|\delta D\|_*\le\epsilon$。因此补量为正。

对任意 $0\preceq X\preceq S$，令 $Y=S-X$，$B=Y+\epsilon X$。则 $B\succeq\epsilon S$。取 $Y$ 的前 $j\le J$ 个特征向量的投影 $P$，若 $\operatorname{tr}PD\ge1/2$，则 $K_j(B+\delta D)\ge K_j(Y)+\delta/2$。还需处理此投影主要落在前 $q$ 轴之外的情形。

若 $K_j(B)-K_j(Y)\le c$，则 $\epsilon\operatorname{tr}(PX)\le c$，且 $\lambda_j(Y)\ge\epsilon\lambda_J(S)-c$，因为各单项差都非负。取小常数 $c>0$，使该界比 $\lambda_{q+1}(S)$ 至少高 $\epsilon\lambda_J/3$。对 $Y$ 的相应单位特征向量 $u$，把 $(S-\lambda_i(Y) I)u=Xu$ 投影到 $q$ 以后，可得尾部平方和至多 $9c/(\epsilon^3\lambda_J^2)$，用到了 $X^2\preceq X$。故 $c$ 足够小时 $\operatorname{tr}PD\ge1/2$。若差大于 $c$，再要求 $q\delta<c/2$ 即仍剩 $c/2$。

## 2　怎样剪掉辅助解的尾部

一旦 $K_j(S'-X'_I)$ 对 $K_j(S-X_I)$ 的前 $J$ 项均有固定正余量，取辅助游戏的最优分配。把 $w$ 降序排列，把第 $J$ 项以后的总量移入第一轴，去掉这些尾轴的全部保留量。由 $w$ 主序支配 $S'$，移走至多 $\epsilon+o(1)$，代价改变 $O_\rho(\epsilon)+o(1)$。

需要注意，删轴后某个窗口的前 $j$ 大项原先可能使用尾轴。不能单凭全程的主序就断言窗口的前缀都增大。这里把尾部全部并入第一轴，扣除保留量后，该轴至少增加原窗口所有尾部项之和。合并非负项只会提高前缀最大和，故每段的余量均保留。最后按第 08 节删极小窗口。