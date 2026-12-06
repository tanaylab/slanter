test_that("reorder_frame reorders a frame with one column", {
    frame <- data.frame(foo=c(1, 2, 3), row.names=c('a', 'b', 'c'))
    reordered <- reorder_frame(frame, c(1, 3, 2))
    expect_true(is.data.frame(reordered))
    expect_equal(reordered$foo, c(1, 3, 2))
    expect_equal(rownames(reordered), c('a', 'c', 'b'))
})

test_that("reorder_frame reorders a frame with several columns", {
    frame <- data.frame(foo=c(1, 2, 3), bar=c('x', 'y', 'z'), row.names=c('a', 'b', 'c'))
    reordered <- reorder_frame(frame, c(3, 1, 2))
    expect_equal(reordered$foo, c(3, 1, 2))
    expect_equal(reordered$bar, c('z', 'x', 'y'))
    expect_equal(rownames(reordered), c('c', 'a', 'b'))
})
