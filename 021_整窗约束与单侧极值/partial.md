# 反向只需最小根的上界

## 1　纯端点的截取

第一组内一侧前 $j$ 行的和为
$$
 Y=\varepsilon s_j[p]+\sqrt2\varepsilon^2B_j(pd_1^\top+d_1p^\top)
                      +\varepsilon^3H_j[d_1]+O(\varepsilon^4).
$$
这是先求和再作合同变换，误差与行数无关。用 $p+\beta\varepsilon d_1$ 作 $S-Y$ 的试向量，除以它的平方范数。因 $d_1^\top Sp=-\sqrt2\varepsilon^2+O(\varepsilon^3)$，对 $0\le\beta\le100$ 有
$$
 d(Y)\le 2t+\varepsilon^3\{q_1+H_j+s_j\beta^2
               -2\sqrt2(1+B_j)\beta\}+O(\varepsilon^4).
$$
取 $\beta=\min(100,\sqrt2(1+B_j)/s_j)$。截到 100 时，花括号中除 $q_1$ 外的部分至多 $32-100\sqrt2<-64$。故一致有
$$
 d(Y)\le 2t+\varepsilon^3(q_1-\min(L_j,64))+O(\varepsilon^4).         \tag{Y14}
$$

## 2　包含中间格的截取

取 $\beta=0$，只用截取的方向外迹。含中间格的前缀或后缀有 $d(Y)\le2t+\varepsilon^3(q_1+H_{\rm in})+O(\varepsilon^4)$，其中 $H_{\rm in}$ 为所含的行能量。中间格本身的方向外迹为 $O(\varepsilon^4)$，合同变换的交叉修正也在该误差内。另两组用各自原来的方向作试向量。

特别地，三整组 $Y_i'$ 均有 $d(Y_i')\le2t+(q_i+H_i)\varepsilon^3+O(\varepsilon^4)$，其中 $(H_1,H_2,H_3)=(H,0,0)$。