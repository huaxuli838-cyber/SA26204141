# SA26204141 · 有序多分类 Youden 指数

**李华旭　|　统计计算　|　2026 年秋**

给定按严重程度排列的独立标志物样本，比较经验分布和共享 Box–Cox 密度比模型的最优分类规则。包内提供有序路径优化器、半参数区间估计与 Gibbs 抽样实例。

## 本地安装

从包含源码归档的目录执行以下命令。源码安装需要适用于当前 R 的 C++ 工具链与 Rcpp。预编译的长文档随归档安装。

```r
if (!requireNamespace("Rcpp", quietly = TRUE)) install.packages("Rcpp")
install.packages("SA26204141_1.0.0.tar.gz", repos = NULL, type = "source")
library(SA26204141)
set.seed(4141)
s <- lapply(0:2, function(mu) rlnorm(160, mu))
youden_empirical(s)
fit <- youden_drm(s)
fit$reason
fit$ci[c("J","c1","c2"), ]
vignette("youden", package = "SA26204141")
vignette("homework", package = "SA26204141")
```

| 入口 | 内容 |
| --- | --- |
| `?youden_empirical` | 经验分布、允许相等的有序切点 |
| `?youden_drm` | 共享变换、联合协方差、逐项置信区间 |
| `?ordered_path_cpp` | 前缀最大值与最优路径回溯 |
| `?gibbs_cpp` | 二项与 Beta 条件抽样 |

## 复现

重新生成文档需安装 knitr、rmarkdown、microbenchmark 并提供 Pandoc。用 `R CMD build SA26204141` 构建，再运行 `R CMD check SA26204141_1.0.0.tar.gz`。生成 PDF 手册需要 LaTeX。配对实验脚本在 `inst/examples/compare.R`，运行后会在当前目录生成 paired.csv。习题集现收录第 6、7、9、10 次作业。

## 适用范围

组序已知，各组相互独立。模型要求正值数据且组间有足够重叠。若切点合并或估计触及变换参数搜索边界，查看 `reason`，此时不提供普通正态区间。示例用于方法学习，未进行临床验证。
