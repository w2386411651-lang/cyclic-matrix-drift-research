# 核验方法

解压后，在目录里用 Python 3.12 运行 `python -I -B -X utf8 verify.py`。程序只用标准库，比较文件校验值，重建三组数值记录，核对论文中的主要数值及公式标记。断言应保持启用。

* [chains.py](chains.py) 按第 03、04 节的递推计算两侧至九侧的成本系数。小数点后保留 110 位整数刻度，所有舍入朝区间外。第九侧以后用尾界覆盖。见[区间记录](chains-results.json)。
* [witness.py](witness.py) 取链坐标的有理中点，生成实际有限表，在每个跳点按严格门槛核验。对两跳点之间的需求，门槛降低时所需长度增加，到下一个跳点恰为最严格处。共 384 组。还核验第 17 节不能任意平移的反例。见[有限表结果](witness-results.json)。
* [threshold.py](threshold.py) 用有理级数余项核对附录两个搜索端点的函数符号及目标分界。见[分界记录](threshold-results.json)。

另可用 Node.js 运行 `node calculator-test.cjs`。该程序模拟下拉框切换，逐一比较 384 组构造成本与 Python 程序生成的结果。页面内的长度、斜率、成本和节省下界使用整数分数运算。图形与表格显示值经过舍入，完整分数可展开查看。

阅读 PDF 或运行复算无需排版软件。[正文源码](paper.tex) 和 [完整排版源码](complete.tex) 采用 XeTeX。若重新排版，需要自备中文字体 localcn.ttc 和 localbd.ttc 或替换相应字体声明。压缩包没有系统字体文件。

数值复算不能替代对数学推导的检查。