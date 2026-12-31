# 如何制造一组达到界限的矩阵

## 1　三组质量彼此只差三阶

固定满足 (W7) 的两张有限表与 $x>0$。取 $0<\kappa<x$，令
$$
            t=T-(x-\kappa)\varepsilon^3,\qquad
            S=(\mu+t)I_3-3t uu^\top .
$$
取实单位向量 $u$，三个坐标平方依次为 $\mu-2x\varepsilon/3,\mu+x\varepsilon/3,\mu+x\varepsilon/3$，均取正根。原始三组为 $S^{1/2}e_i e_i^\top S^{1/2}$，此处 $e_i$ 为标准基。它们的迹为
$$
        M_i=\mu+q_i\varepsilon^3+o(\varepsilon^3),
                    \qquad(q_1,q_2,q_3)=(2x,-x,-x).
$$
令 $p=S^{1/2}e_1/\sqrt{M_1}$，$g$ 如 (W21)，取 $d$ 为 $-(I_3-pp^\top)Sp$ 的单位方向，极限为 $-g/\sqrt2$。

## 2　把第一组拆开

从两端向中间，每行放一个秩一矩阵，迹为 $a_j\varepsilon$，单位方向为 $p$ 朝 $d$ 旋转 $\sqrt2 v_j\varepsilon$ 弧度。第一组余下的质量全部放在中间一格。中间方向取角度 $O(\varepsilon^2)$，恰使整组在 $(p,d)$ 基里的交叉项为零。其存在性由两端交叉项合计 $O(\varepsilon^2)$、中间质量趋于 $\mu$ 得到。

暂时的总矩阵 $\widetilde S$ 与 $S$ 相差 $O(\varepsilon^3)$。用 $C=S^{1/2}\widetilde S^{-1/2}$ 作同一合同变换 $Y\mapsto CYC^\top$，总和精确恢复为 $S$。因 $C=I_3+O(\varepsilon^3)$，各端点缩放后的质量、交叉块和方向外迹极限不变。中间方向外迹仍为 $O(\varepsilon^4)$。

第一组连续放置，另两组各一格。取 $b$ 为第一组总格数，各组之间留至少 $b$ 个空位。任何组外位置都被一个空缺口覆盖，因此那里不能保留任何量。