test_that("slanted_reorder applies the slanted orders", {
    data <- cor(t(mtcars))
    orders <- slanted_orders(data)
    expect_equal(slanted_reorder(data), data[orders$rows, orders$cols])

    order_data <- abs(data)
    orders <- slanted_orders(order_data)
    expect_equal(slanted_reorder(data, order_data=order_data), data[orders$rows, orders$cols])
})
