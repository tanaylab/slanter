test_that("reorder_hclust flips branches toward the order without changing the tree", {
    clusters <- stats::hclust(dist(mtcars[1:10, ]))

    reordered <- reorder_hclust(clusters, clusters$order)
    expect_equal(reordered$order, clusters$order)

    reordered <- reorder_hclust(clusters, rev(clusters$order))
    expect_equal(reordered$order, rev(clusters$order))
    expect_equal(reordered$merge, clusters$merge)
    expect_equal(reordered$height, clusters$height)
})
