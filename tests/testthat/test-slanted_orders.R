# The orders Julia's Slanter computes for the same data.
test_that("slanted_orders matches Julia", {
    mirrored <- matrix(c(1, 8, 3, 8, 1,
                         6, 5, 3, 0, 7,
                         0, 2, 3, 3, 2,
                         5, 10, 3, 6, 8), nrow=4, byrow=TRUE)
    expect_equal(slanted_orders(mirrored), list(rows=c(2, 4, 3, 1), cols=c(1, 5, 3, 2, 4)))

    both <- matrix(c(4, 0, 6, 0, 4,
                     9, 8, 6, 3, 10,
                     3, 5, 6, 6, 5,
                     8, 2, 6, 9, 0), nrow=4, byrow=TRUE)
    expect_equal(slanted_orders(both), list(rows=c(2, 1, 3, 4), cols=c(5, 2, 1, 3, 4)))

    same <- matrix(c(9, 5, 0, 5, 9,
                     3, 2, 0, 8, 4,
                     8, 10, 0, 0, 10,
                     2, 7, 0, 3, 5,
                     7, 4, 0, 6, 0), nrow=5, byrow=TRUE)
    expect_equal(slanted_orders(same, same_order=TRUE), list(rows=c(3, 1, 5, 2, 4), cols=c(3, 1, 5, 2, 4)))
})

test_that("slanted_orders rejects negative data only without squared_order", {
    data <- matrix(c(1, -2, 3, 4), nrow=2, byrow=TRUE)
    expect_error(slanted_orders(data, squared_order=FALSE), "negative data with squared_order=FALSE")
    expect_equal(sort(slanted_orders(data)$rows), c(1, 2))
})
