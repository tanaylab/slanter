# slanter 0.3-0

* Match the orders and trees of the Julia Slanter package, except for tie breaks and floating point precision.
* Allow negative data in `slanted_orders` when `squared_order` is set, and reject it otherwise.
* Place each `oclust` merge at its distance, raised to the heights of its children.
* Add `ehclust`, to cluster constrained by an order or by groups and subgroups, and to choose the branch order.
* Make `oclust` and `sheatmap` accept the `ward.D2`, `ward.D`, `single`, `complete` and `average` methods.
* Add the `groups_rows`, `groups_cols`, `subgroups_rows` and `subgroups_cols` parameters to `sheatmap`.
* Fix `sheatmap` ignoring `same_order='column'`.
* Fix `sheatmap` ignoring `same_order='row'`, `patch_rows_order` and `patch_cols_order` when reordering a given or
  `hclust` tree.
* Remove the dependency on `pracma`.

# slanter 0.2-0

* Fix a bug when computing column reordering distances.
* Report the best discovered order, even if final spinning degrades it.
* Remove the use of a normalization epsilon for more stable results.
* Provide a `discount_outliers` parameter to control whether or not run the 2nd ordering phase.
* Link to the rdocumentation web site in the README file.
* Add more options to the `same_order` flag.
* Add optional `patch_cols_order` and `patch_rows_order` flags.

# slanter 0.1-0

* Initial Release.
