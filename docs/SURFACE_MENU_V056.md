# Surface 菜单与绘图更新（v0.1.56）

- 删除旧 `04 → 05 Strain-distributed registry slip without mandatory row deletion`。
  其专属 Python 实现及 `surface strain-slip` 命令不再提供；共享代码与历史结果保留。
- 原 06 改为 05：**Strain-distributed registry slip with three empty channels**。
  参数、算法、`surface triangle-contraction-slip` 命令和输出路径不变。
- 04 Local surface registry slip 的每个新结构目录新增两张图片：
  - `top_view.png`：局部顶视图；
  - `periodic_top_view.png`：扩展周期顶视图。

橙色：滑移域（含外围）；蓝色：未滑移域；绿色方块：重构接缝；紫色菱形：新增接缝原子。
只有存在对应原子时才显示该图例。图片只显示最表面原子及其周期像，标题标注
单胞顶层原子数与 ΔN，坐标为 Å。三角形轮廓来自实际生成位置。
04 的接缝可能含有原子，不能照搬新 05 的红色“空通道”标记。

绘图只发生在写出阶段；结构坐标、候选数量、筛选、Selective Dynamics 和 VASP
设置均不改变。兼容 staged legacy 时每个结构子目录也有图片。
复用旧输出目录不会自动补图或覆盖旧文件；需要图片时请使用新的输出目录。

旧 05 的源码可从保留的 v0.1.55 历史 ZIP 恢复。用户已有计算数据没有删除。
