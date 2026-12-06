# A square matrix whose slanted rows and columns orders differ.
sheatmap_data <- matrix(c(1, 9, 2, 0, 3,
                          8, 1, 0, 4, 2,
                          0, 2, 7, 1, 9,
                          3, 0, 1, 8, 1,
                          2, 6, 3, 0, 5), nrow=5, byrow=TRUE,
                        dimnames=list(paste0('r', 1:5), paste0('c', 1:5)))

# The data that sheatmap passes to pheatmap, in the order it is shown.
shown_data <- function(...) {
    testthat::local_mocked_bindings(pheatmap=function(data, ...) list(data=data), .package='pheatmap')
    return (sheatmap(sheatmap_data, ...)$data)
}

test_that("sheatmap applies the same order of one axis to both", {
    orders <- slanted_orders(sheatmap_data)

    data <- shown_data(same_order='column', cluster_rows=FALSE, cluster_cols=FALSE)
    expect_equal(rownames(data), rownames(sheatmap_data)[orders$cols])
    expect_equal(colnames(data), colnames(sheatmap_data)[orders$cols])

    clusters <- stats::hclust(stats::dist(t(sheatmap_data)), method='ward.D2')
    data <- shown_data(same_order='row', cluster_rows=FALSE, oclust_cols=FALSE)
    expect_equal(rownames(data), rownames(sheatmap_data)[orders$rows])
    expect_equal(colnames(data), colnames(sheatmap_data)[reorder_hclust(clusters, orders$rows)$order])
})

test_that("sheatmap reorders a tree toward the patched order", {
    orders <- slanted_orders(sheatmap_data)
    clusters <- stats::hclust(stats::dist(sheatmap_data), method='ward.D2')
    data <- shown_data(patch_rows_order=rev, oclust_rows=FALSE, cluster_cols=FALSE)
    expect_equal(rownames(data), rownames(sheatmap_data)[reorder_hclust(clusters, rev(orders$rows))$order])
})

test_that("sheatmap clusters by any method", {
    orders <- slanted_orders(sheatmap_data)
    for (method in c('ward.D2', 'ward.D', 'single', 'complete', 'average')) {
        data <- shown_data(clustering_method=method, cluster_cols=FALSE)
        expect_equal(rownames(data), rownames(sheatmap_data)[orders$rows])
    }
})
