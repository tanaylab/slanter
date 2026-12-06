# Each merge of a tree as its sorted leaves, with its height, sorted by these leaves.
sorted_merges <- function(leaves, height) {
    merges_order <- order(leaves)
    return (list(leaves=leaves[merges_order], height=height[merges_order]))
}

tree_merges <- function(clusters) {
    leaves <- list()
    for (merge_index in 1:dim(clusters$merge)[1]) {
        merged <- c()
        for (node in clusters$merge[merge_index, ]) {
            merged <- c(merged, if (node < 0) -node else leaves[[node]])
        }
        leaves[[merge_index]] <- sort(merged)
    }
    return (sorted_merges(sapply(leaves, paste, collapse=','), clusters$height))
}

ehclust_points <- function(points, ...) {
    return (ehclust(dist(matrix(points, ncol=2)), ...))
}

test_that("ehclust trees match Julia", {
    clusters <- ehclust_points(c(5.0, 8.0, 1.1, 8.6, 9.1, 7.7, 4.9, 2.4, 4.4, 5.6, 4.5, 5.3), method='ward.D')
    expect_equal(tree_merges(clusters),
                 sorted_merges(c('4,6', '4,5,6', '2,4,5,6', '1,3', '1,2,3,4,5,6'),
                               c(0.9486832980505132, 1.5642763319959396, 3.642707084922652, 3.9319206502674997,
                                 9.947695038712107)))

    clusters <- ehclust_points(c(6.1, 7.0, 0.7, 8.8, 7.7, 8.1, 8.7, 0.4, 9.6, 6.3, 1.1, 0.9, 2.6, 8.8, 2.2, 1.7),
                               method='single', order=c(3, 5, 2, 4, 8, 7, 1, 6))
    expect_equal(tree_merges(clusters),
                 sorted_merges(c('1,6', '2,5', '2,4,5', '1,6,7', '2,3,4,5', '2,3,4,5,8', '1,2,3,4,5,6,7,8'),
                               c(2.1540659228538015, 3.7656340767525456, 3.7656340767525456, 6.627216610312357,
                                 7.158910531638177, 7.158910531638177, 7.158910531638177)))

    clusters <- ehclust_points(c(7.0, 4.8, 1.4, 3.2, 2.5, 8.1, 5.4, 2.0, 7.8, 9.0, 6.9, 6.3, 2.9, 4.0, 4.3, 6.8),
                               method='complete', groups=c('c', 'a', 'a', 'a', 'b', 'c', 'b', 'c'))
    expect_equal(tree_merges(clusters),
                 sorted_merges(c('3,4', '5,7', '1,6', '2,3,4', '2,3,4,5,7', '1,6,8', '1,2,3,4,5,6,7,8'),
                               c(1.897366596101028, 3.2202484376209237, 3.9560080889704965, 3.9962482405376165,
                                 6.519202405202648, 6.711929677819933, 7.3006848993775915)))

    clusters <- ehclust_points(c(8.2, 0.1, 4.8, 7.2, 5.9, 0.4, 2.1, 5.8, 9.5, 5.4, 7.8, 7.6),
                               method='average', groups=c(7, 7, 3, 3, 7, 7))
    expect_equal(tree_merges(clusters),
                 sorted_merges(c('3,4', '2,6', '2,5,6', '1,2,5,6', '1,2,3,4,5,6'),
                               c(4.750789408087881, 1.8248287590894656, 5.819389911198996, 8.198568872919747,
                                 8.198568872919747)))

    clusters <- ehclust_points(c(6.8, 8.3, 9.4, 4.0, 4.1, 0.9, 1.1, 3.9, 7.5, 3.3, 0.3, 2.1), method='ward.D2',
                               groups=c('b', 'c', 'c', 'b', 'c', 'a'), subgroups=c('y', 'y', 'y', 'x', 'x', 'x'))
    expect_equal(tree_merges(clusters),
                 sorted_merges(c('1,4', '2,3', '2,3,5', '1,2,3,4,5', '1,2,3,4,5,6'),
                               c(3.560898762952971, 3.7643060449437424, 8.304416495656595, 8.304416495656595,
                                 8.304416495656595)))

    clusters <- ehclust_points(c(9.0, 3.5, 0.6, 6.0, 9.2, 9.3, 6.6, 1.2, 1.2, 1.1, 9.3, 9.6, 5.9, 0.9, 6.9, 0.0),
                               method='ward.D', groups=c('a', 'c', 'b', 'a', 'b', 'c', 'c', 'c'),
                               subgroups=c(1, 2, 1, 3, 2, 1, 3, 2))
    expect_equal(tree_merges(clusters),
                 sorted_merges(c('2,8', '2,6,8', '2,6,7,8', '1,4', '3,5', '1,3,4,5', '1,2,3,4,5,6,7,8'),
                               c(2.5495097567963922, 8.45235933156283, 8.45235933156283, 8.919641248391104,
                                 9.247702417357514, 9.247702417357514, 9.247702417357514)))

    clusters <- ehclust_points(c(2.1, 0.5, 0.9, 1.6, 4.9, 5.3, 1.2, 8.8, 4.8, 4.4, 6.0, 5.8, 7.8, 2.9),
                               method='single', groups=c(7, 3, 10, 3, 7, 7, 10),
                               subgroups=c('y', 'y', 'y', 'y', 'y', 'y', 'y'))
    expect_equal(tree_merges(clusters),
                 sorted_merges(c('5,6', '1,5,6', '2,4', '3,7', '1,2,4,5,6', '1,2,3,4,5,6,7'),
                               c(2.0396078054371136, 3.352610922848042, 1.6278820596099708, 1.5297058540778359,
                                 3.352610922848042, 3.352610922848042)))

    clusters <- ehclust_points(c(9.7, 6.4, 5.9, 7.9, 4.6, 1.0, 0.0, 4.0, 9.7, 5.4, 8.4, 7.2, 1.8, 8.8),
                               method='complete', groups=c(3, 10, 7, 3, 7, 7, 10), subgroups=c(1, 1, 3, 2, 2, 1, 2))
    expect_equal(tree_merges(clusters),
                 sorted_merges(c('1,4', '3,5', '3,5,6', '2,7', '1,3,4,5,6', '1,2,3,4,5,6,7'),
                               c(4.7539457296018846, 2.220360331117452, 6.489992295835181, 6.46297145282261,
                                 9.54829827770373, 10.822661410207749)))
})

test_that("ehclust without an order or groups is hclust", {
    distances <- dist(mtcars)
    for (method in c('ward.D2', 'ward.D', 'single', 'complete', 'average')) {
        clusters <- ehclust(distances, method=method)
        expected <- stats::hclust(distances, method=method)
        expect_equal(clusters$merge, expected$merge)
        expect_equal(clusters$height, expected$height)
        expect_equal(clusters$order, expected$order)
        expect_equal(clusters$labels, expected$labels)
    }
})

test_that("ehclust of a single named group is hclust", {
    distances <- dist(mtcars)
    members <- rep(c(1, 2, 3), length.out=dim(mtcars)[1])
    for (method in c('ward.D2', 'ward.D', 'single', 'complete', 'average')) {
        clusters <- ehclust(distances, method=method, groups=rep('all', dim(mtcars)[1]), members=members)
        expected <- stats::hclust(distances, method=method, members=members)
        expect_equal(tree_merges(clusters), tree_merges(expected))
        expect_false(is.unsorted(clusters$height))
    }
})

test_that("ehclust preserves the order", {
    order <- c(3, 1, 4, 5, 9, 2, 6, 8, 7, 10)
    clusters <- ehclust(dist(mtcars[1:10, ]), order=order)
    expect_equal(clusters$order, order)
})

test_that("ehclust places numbered groups in the order of their numbers", {
    groups <- mtcars$cyl
    clusters <- ehclust(dist(mtcars), groups=groups)
    expect_false(is.unsorted(groups[clusters$order]))

    levels_groups <- factor(groups, levels=c(8, 4, 6))
    clusters <- ehclust(dist(mtcars), groups=levels_groups)
    expect_equal(clusters$merge, ehclust(dist(mtcars), groups=as.integer(levels_groups))$merge)
    expect_false(is.unsorted(as.integer(levels_groups)[clusters$order]))
})

test_that("ehclust keeps each named group together", {
    groups <- as.character(mtcars$gear)
    clusters <- ehclust(dist(mtcars), groups=groups)
    runs <- rle(groups[clusters$order])
    expect_equal(length(runs$values), length(unique(groups)))
})

test_that("ehclust rejects invalid parameters", {
    distances <- dist(mtcars[1:4, ])
    expect_error(ehclust(distances, method='centroid'))
    expect_error(ehclust(distances, order=1:4, groups=c(1, 1, 2, 2)))
    expect_error(ehclust(distances, subgroups=c(1, 1, 2, 2)))
    expect_error(ehclust(distances, groups=c(1, 2)))
    expect_error(ehclust(distances, order=c(1, 1, 2, 3)))
    expect_error(ehclust(distances, branch_order='optimal'))
    expect_error(ehclust(distances, branch_order=c(1, 2)))
})

test_that("ehclust orders branches the same as Julia", {
    clusters <- ehclust_points(c(7.5, 6.5, 6.3, 1.8, 7.5, 4.2, 5.1, 3.0, 2.4, 2.2, 0.6, 5.2), method='single',
                               order=c(4, 1, 3, 5, 2, 6), branch_order='r')
    expect_equal(clusters$order, c(4, 6, 1, 2, 3, 5))

    clusters <- ehclust_points(c(1.0, 5.1, 5.0, 2.9, 9.6, 8.8, 8.3, 4.7, 6.2, 9.7, 1.2, 9.7, 9.5, 4.4, 1.7, 4.0),
                               method='complete', groups=c('a', 'a', 'c', 'c', 'b', 'a', 'c', 'a'),
                               branch_order='gruvaeus_wainer')
    expect_equal(clusters$order, c(5, 6, 8, 1, 2, 4, 3, 7))
})

test_that("ehclust orders branches by Gruvaeus and Wainer", {
    # The tree is (((1, 2), 3), 4), and 'r' places each leaf before the sub-tree it is merged with. Leaf 1 is nearer to
    # 3 than leaf 2 is, so placing 3 keeps (1, 2) as is, giving (3, 1, 2). Placing 4 then compares its distances to
    # the ends of that sub-tree, 3 and 2, and keeps it as is.
    clusters <- ehclust_points(c(0, 1, -1.5, -0.5, 0, 0, 0, 5), branch_order='gruvaeus_wainer')
    expect_equal(clusters$order, c(4, 3, 1, 2))

    # The tree is ((1, 2), (3, 4)). The nearest ends of its sub-trees are 2 and the leaf of (3, 4) at 10.
    clusters <- ehclust(dist(c(0, 1, 11, 10)), method='single', branch_order='gruvaeus_wainer')
    expect_equal(clusters$order, c(1, 2, 4, 3))

    # The tree is ((1, 2), (3, 4)), and (3, 4) is the lower merge, so 'r' places it on the left. The nearest ends of the
    # sub-trees are 3 and 2, so the order is reversed.
    clusters <- ehclust(dist(c(0, 2, 10, 11)), method='single', branch_order='gruvaeus_wainer')
    expect_equal(clusters$order, c(4, 3, 2, 1))
})

test_that("ehclust orders branches by positions", {
    positions <- c(0.7, 0.1, 0.9, 0.3, 0.5, 0.2, 0.8, 0.4, 0.6, 1.0)
    clusters <- ehclust(dist(mtcars[1:10, ]), branch_order=positions)
    merges_count <- dim(clusters$merge)[1]
    sums <- rep(0, merges_count)
    counts <- rep(0, merges_count)
    for (merge_index in 1:merges_count) {
        sides <- clusters$merge[merge_index, ]
        side_sums <- sapply(sides, function(node) if (node < 0) positions[-node] else sums[node])
        side_counts <- sapply(sides, function(node) if (node < 0) 1 else counts[node])
        expect_lte(side_sums[1] / side_counts[1], side_sums[2] / side_counts[2])
        sums[merge_index] <- sum(side_sums)
        counts[merge_index] <- sum(side_counts)
    }
})

test_that("ehclust ordering the branches may break the given order", {
    order <- c(3, 1, 4, 5, 9, 2, 6, 8, 7, 10)
    clusters <- ehclust(dist(mtcars[1:10, ]), order=order, branch_order='r')
    expect_false(identical(clusters$order, order))
})

test_that("ehclust restores numbered levels the same as Julia", {
    clusters <- ehclust_points(c(2.0, 5.0, 6.6, 4.7, 9.9, 3.9, 7.4, 9.8, 9.9, 3.3, 2.1, 9.3), method='ward.D',
                               groups=c('c', 'a', 'a', 'a', 'a', 'c'), subgroups=c(1, 2, 1, 1, 3, 1), branch_order='r')
    expect_equal(clusters$order, c(1, 6, 3, 4, 2, 5))

    clusters <- ehclust_points(c(0.2, 3.2, 9.4, 9.1, 8.3, 8.3, 7.6, 7.8, 6.4, 1.5, 6.7, 6.7, 4.0, 7.6), method='single',
                               groups=c(10, 10, 10, 3, 10, 7, 3), subgroups=c('x', 'x', 'x', 'x', 'x', 'y', 'y'),
                               branch_order='gruvaeus_wainer')
    expect_equal(clusters$order, c(7, 4, 6, 3, 5, 2, 1))

    clusters <- ehclust_points(c(5.1, 8.7, 3.7, 6.8, 8.4, 9.1, 1.4, 5.9, 4.0, 2.0, 1.7, 3.9, 0.6, 9.2, 4.0, 9.6),
                               method='complete', groups=c(3, 7, 7, 3, 7, 3, 7, 10),
                               subgroups=c(3, 3, 3, 3, 3, 3, 2, 1),
                               branch_order=c(0.02631882437395694, 0.41238188797462194, 0.12603850658647597,
                                              0.43448396159674774, 0.7467471493114546, 0.6004784868687039,
                                              0.5088733065286641, 0.2250378337407808))
    expect_equal(clusters$order, c(1, 4, 6, 7, 3, 2, 5, 8))
})

test_that("ehclust keeps numbered levels in order when ordering the branches", {
    groups <- mtcars$cyl
    subgroups <- mtcars$gear
    for (branch_order in list('r', 'gruvaeus_wainer', rev(1:dim(mtcars)[1]))) {
        clusters <- ehclust(dist(mtcars), groups=groups, subgroups=subgroups, branch_order=branch_order)
        expect_false(is.unsorted(groups[clusters$order]))
        for (group in unique(groups)) {
            expect_false(is.unsorted(subgroups[clusters$order][groups[clusters$order] == group]))
        }
    }
})
