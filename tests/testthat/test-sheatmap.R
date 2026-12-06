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

# The level of each shown entry, given the level of each entry of the data.
shown_level <- function(shown_names, names, level) {
    return (level[match(shown_names, names)])
}

test_that("sheatmap places numbered groups in the order of their numbers", {
    groups <- c(2, 1, 2, 1, 2)
    data <- shown_data(groups_rows=groups, groups_cols=groups)
    expect_false(is.unsorted(shown_level(rownames(data), rownames(sheatmap_data), groups)))
    expect_false(is.unsorted(shown_level(colnames(data), colnames(sheatmap_data), groups)))

    orders <- slanted_orders(sheatmap_data)
    data <- shown_data(groups_rows=groups, cluster_rows=FALSE, cluster_cols=FALSE)
    expect_equal(rownames(data), rownames(sheatmap_data)[orders$rows[order(groups[orders$rows])]])
})

test_that("sheatmap keeps named groups together", {
    groups <- c('b', 'a', 'b', 'a', 'b')
    for (is_clustered in c(TRUE, FALSE)) {
        data <- shown_data(groups_rows=groups, cluster_rows=is_clustered, cluster_cols=FALSE)
        runs <- rle(shown_level(rownames(data), rownames(sheatmap_data), groups))
        expect_equal(length(runs$values), 2)
    }
})

test_that("sheatmap places numbered subgroups in their groups", {
    groups <- c('b', 'a', 'b', 'a', 'b')
    subgroups <- c(2, 1, 1, 2, 2)
    data <- shown_data(groups_rows=groups, subgroups_rows=subgroups, cluster_cols=FALSE)
    shown_groups <- shown_level(rownames(data), rownames(sheatmap_data), groups)
    shown_subgroups <- shown_level(rownames(data), rownames(sheatmap_data), subgroups)
    expect_equal(length(rle(shown_groups)$values), 2)
    for (group in unique(groups)) {
        expect_false(is.unsorted(shown_subgroups[shown_groups == group]))
    }
})

test_that("sheatmap takes groups from the annotations", {
    annotation_row <- data.frame(kind=c('b', 'a', 'b', 'a', 'b'), row.names=rownames(sheatmap_data))
    by_name <- shown_data(annotation_row=annotation_row, groups_rows='kind', cluster_cols=FALSE)
    by_vector <- shown_data(annotation_row=annotation_row, groups_rows=annotation_row$kind, cluster_cols=FALSE)
    expect_equal(rownames(by_name), rownames(by_vector))
})

test_that("sheatmap rejects invalid groups", {
    groups <- c(2, 1, 2, 1, 2)
    expect_error(shown_data(groups_rows=groups, oclust_rows=FALSE))
    expect_error(shown_data(groups_rows=groups, same_order=TRUE))
    expect_error(shown_data(subgroups_rows=groups))
    expect_error(shown_data(groups_rows=c(1, 2)))
})

test_that("sheatmap ranks the target order inside numbered blocks", {
    # Within a numbered group, the target position of a column is its rank among the columns of the group, so the
    # positions of the columns of other groups don't weigh in. This is the same case as the SomeGraphs ranks test.
    values <- c(0, 1, 3, 7, 100, 101, 103, 107)
    groups <- c(1, 1, 1, 1, 2, 2, 2, 2)
    ranks <- target_ranks(c(1, 5, 6, 7, 3, 4, 8, 2), groups, NULL)
    expect_equal(ranks, c(1, 4, 2, 3, 5, 6, 7, 8))
    clusters <- ehclust(dist(t(rbind(values, values * 2))), groups=groups, branch_order=ranks)
    expect_equal(clusters$order, c(3, 1, 2, 4, 5, 6, 7, 8))
})
