# The trees Julia's Slanter computes for the same data, with leaves as positions in the reordered data.
test_that("oclust matches Julia", {
    clusters <- oclust(dist(c(0, 1, 3, 7, 8.5)), method='ward.D', order=c(2, 1, 3, 5, 4))
    expect_equal(clusters$merge, matrix(c(-1, -2, -4, -5, 1, -3, 3, 2), ncol=2, byrow=TRUE))
    expect_equal(clusters$height, c(1, 1.5, 3, 12.9))
    expect_equal(clusters$order, 1:5)

    # A merge whose distance is below the height of a child is raised to it.
    clusters <- oclust(dist(c(7, 9, 5, 11, 6)), method='ward.D2', order=c(3, 2, 4, 1, 5))
    expect_equal(clusters$merge, matrix(c(-4, -5, -2, -3, 2, 1, -1, 3), ncol=2, byrow=TRUE))
    expect_equal(clusters$height, c(1, 2, 4.949747468305833, 4.949747468305833))
    expect_equal(clusters$order, 1:5)
})

test_that("oclust is ehclust with an order, renumbered by positions", {
    distances <- dist(mtcars[1:10, ])
    order <- c(3, 1, 4, 5, 9, 2, 6, 8, 7, 10)
    for (method in c('ward.D2', 'ward.D', 'single', 'complete', 'average')) {
        clusters <- oclust(distances, method=method, order=order)
        expected <- ehclust(distances, method=method, order=order)
        new_of_old <- Matrix::invPerm(order)
        expected_merge <- expected$merge
        is_leaf <- expected_merge < 0
        expected_merge[is_leaf] <- -new_of_old[-expected_merge[is_leaf]]
        expect_equal(clusters$merge, expected_merge)
        expect_equal(clusters$height, expected$height)
        expect_equal(clusters$order, 1:10)
        expect_equal(clusters$labels, rownames(mtcars)[order])
    }
})
