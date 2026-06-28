
<!-- README.md is generated from README.Rmd. Please edit that file -->

# GGMNIRA

`GGMNIRA` provides functions for implementing the Gaussian Graphical
Model NodeIdentifyR Algorithm. The package computes Kullback-Leibler
divergence values for simulated manipulations, extracts compact result
tables, visualizes manipulation effects, and evaluates the stability of
KL divergence estimates. It also supports bootstrap difference testing
for pairwise comparisons of KL divergence values.

## Installation

You can install the development version from GitHub:

``` r
install.packages("remotes")
remotes::install_github("ywu6888/GGMNIRA")
```

## Example: Rest Intolerance data

``` r
library(GGMNIRA)

data(RIdata)

net <- bootnet::estimateNetwork(RIdata,default = "EBICglasso",corMethod = "cor_auto")

RI_res <- GGM_NIRA(net = net, type = rep(c("Rest Intolerance"),8))

GGMNIRA_result(RI_res)

GGMNIRA_plot(RI_res, manipulation_I = 1)

boot_result <- bootnet_KL(data = RIdata, type = rep(c("Rest Intolerance"),8), nBoots = 1000, nCores = 8, seed = 2026)

CS_result <- corStability_KL(boot_result = boot_result)

plot_KL(CS_result = CS_result, boot_result = boot_result)

boot_nonparametric_result <- bootnet_KL_nonparametric(
  data = RIdata,
  net = net,
  type = rep(c("Rest Intolerance"),8),
  nBoots = 1000,
  manipulation_I = 1,
  seed = 2026)

diff_result <- differenceTest_KL(boot_nonparametric_result)

plot_KL_difference(
  diff_result = diff_result,
  sample_KL   = boot_nonparametric_result$sample_KL,
  order       = "sample"
)
```

## Example: Depression and anxiety data

``` r
data(DAdata)

DAnet <- bootnet::estimateNetwork(DAdata,default = "EBICglasso",corMethod = "cor_auto")

DA_res <- GGM_NIRA(
  net         = DAnet,
  type        = c(rep("Depression", 9), rep("Anxiety", 7)),
  result_type = "node_joint"  # change to "cross_marginal" or
)                             # "construct_joint" as needed

DA_tab <-  GGMNIRA_result(
  DA_res,
  result_type = "node_joint"  ## match the result_type used in GGM_NIRA
  # source_construct = "Depression",     ## uncomment when result_type =
  # target_construct = "Anxiety"   ## "cross_marginal" to specify
)                                     ## direction of cross-construct analysis

GGMNIRA_plot(DA_tab, manipulation_I = 2)

boot_result_bridge <- bootnet_KL(
   data        = DAdata,
   type        = c(rep("Depression", 9), rep("Anxiety", 7)),
   result_type = "node_joint",  ## change to "cross_marginal" or
   # source_construct = "Depression",   ## "construct_joint" as needed;
   # target_construct = "Anxiety", ## uncomment for cross_marginal
   nBoots      = 1000,
   nCores      = 8,
   seed        = 2026)
 
CS_bridge <- corStability_KL(boot_result = boot_result_bridge)

plot_KL(CS_result = CS_bridge, boot_result = boot_result_bridge)
 
boot_np_bridge <- bootnet_KL_nonparametric(
   data             = DAdata,
   net              = DAnet,
   type             = c(rep("Depression", 9), rep("Anxiety", 7)),
   result_type      = "node_joint",  ## change as needed
   # source_construct = "Depression",  ## uncomment for cross_marginal
   # target_construct = "Anxiety",
   nBoots           = 1000,
   manipulation_I   = 2, ## change to 1 when result_type = "cross_joint"
   seed             = 2026)
 
diff_result_bridge <- differenceTest_KL(boot_np_bridge)

plot_KL_difference(
   diff_result = diff_result_bridge,
   sample_KL   = boot_np_bridge$sample_KL,
   order       = "sample")
```

## Main functions

- `GGM_NIRA()`: computes the KL divergence as an indicator of node
  projected importance.
- `GGMNIRA_result()`: extracts compact result tables.
- `GGMNIRA_plot()`: visualizes KL divergence results.
- `bootnet_KL()`: performs case-dropping bootstrap for KL divergence.
- `corStability_KL()`: computes the correlation stability coefficient.
- `plot_KL()`: plot Case-Dropping Stability for KL Divergence.
- `bootnet_KL_nonparametric()`: performs nonparametric bootstrap for KL
  divergence.
- `differenceTest_KL()`: performs bootstrap difference testing.
- `plot_KL_difference()`: plot the Bootstrap Difference Matrix for KL
  divergence.
