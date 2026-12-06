#' Hierarchically cluster data, possibly constrained by an order or by groups.
#'
#' This is similar to \code{stats::hclust}, with the following extensions:
#'
#' \itemize{
#'   \item If \code{order} is specified, it must be a permutation of the entries. The tree is constrained so that
#'         each of its nodes covers a contiguous range of the entries in this order.
#'   \item If \code{groups} is specified, the entries of each group are clustered together, and then the groups
#'         are combined. Groups given as strings are placed by the clustering. Groups given as numbers are placed
#'         in the order of these numbers, which need not be consecutive. A factor is placed in the order of its
#'         levels.
#'   \item If \code{subgroups} is also specified, the entries of each subgroup are clustered together, then the
#'         subgroups of each group are combined the same way, and then the groups. A subgroup is nested in its
#'         group, so the same subgroup in two different groups is two different subgroups.
#' }
#'
#' The \code{order} and \code{groups} are mutually exclusive.
#'
#' The height of each merge is the distance between its two sub-trees. If this is lower than the height of one of
#' them, it is raised to that height. A negative height is raised to zero.
#'
#' The \code{branch_order} chooses which branch of each merge is on the left. This does not change the tree, but it
#' may break the specified \code{order}. Numbered groups and subgroups stay in the order of their numbers.
#'
#' @param distances A distances object (as created by \code{stats::dist}), or a symmetric square matrix.
#' @param method The clustering method to use: \code{ward.D2}, \code{ward.D}, \code{single}, \code{complete} or
#'        \code{average} (as in \code{stats::hclust}).
#' @param order If specified, a permutation of the entries that the tree must preserve.
#' @param groups If specified, the group of each entry (strings, numbers or a factor).
#' @param subgroups If specified, the subgroup of each entry in its group (strings, numbers or a factor).
#'        This requires \code{groups}.
#' @param branch_order If specified, how to order the branches of the tree: \code{'r'} the way
#'        \code{stats::hclust} does, \code{'gruvaeus_wainer'} to place the nearest end leaves of the two branches of
#'        each merge next to each other (starting from the \code{'r'} order), or a vector of the ideal position of
#'        each entry, to place the branch with the lower mean position on the left. By default, this is \code{'r'},
#'        unless an \code{order} or numbered groups are specified, in which case the branches stay in the order the
#'        tree was built in.
#' @param members Optionally, the number of members for each entry (by default, one each).
#' @return A clustering object (as created by \code{stats::hclust}).
#'
#' @export
#'
#' @examples
#' clusters <- slanter::ehclust(dist(mtcars), groups=mtcars$cyl)
#' mtcars$cyl[clusters$order]
#'
#' clusters <- slanter::ehclust(dist(mtcars), branch_order='gruvaeus_wainer')
#' rownames(mtcars)[clusters$order]
ehclust <- function(distances, method='ward.D2', order=NULL, groups=NULL, subgroups=NULL, branch_order=NULL,
                    members=NULL) {
    stopifnot(method %in% c('ward.D2', 'ward.D', 'single', 'complete', 'average'))

    dist_method <- attr(distances, 'method')
    distances <- as.matrix(distances)
    stopifnot(is.numeric(distances))
    stopifnot(dim(distances)[1] == dim(distances)[2])
    stopifnot(isSymmetric(unname(distances)))
    entities_count <- dim(distances)[1]
    stopifnot(entities_count >= 2)

    if (is.null(members)) {
        members <- rep(1, entities_count)
    }
    stopifnot(length(members) == entities_count)

    stopifnot(is.null(order) || is.null(groups))
    stopifnot(is.null(subgroups) || !is.null(groups))
    if (!is.null(order)) {
        stopifnot(length(order) == entities_count)
        stopifnot(all(sort(order) == 1:entities_count))
    }
    groups <- level_of_entries(groups, entities_count)
    subgroups <- level_of_entries(subgroups, entities_count)

    if (is.null(branch_order) && is.null(order) && !is.numeric(groups)) {
        branch_order <- 'r'
    }
    if (is.character(branch_order)) {
        stopifnot(length(branch_order) == 1)
        stopifnot(branch_order %in% c('r', 'gruvaeus_wainer'))
    } else if (!is.null(branch_order)) {
        stopifnot(is.numeric(branch_order))
        stopifnot(length(branch_order) == entities_count)
    }

    if (is.null(order) && is.null(groups)) {
        clusters <- stats::hclust(stats::as.dist(distances), method=method, members=members)
    } else {
        if (method == 'ward.D2') {
            trees <- new_trees(distances * distances, members, method)
        } else {
            trees <- new_trees(distances, members, method)
        }

        if (!is.null(order)) {
            trees$position <- Matrix::invPerm(order)
            ordered_clustering(trees)
        } else {
            if (is.null(subgroups)) {
                trees$group <- level_index_per_entry(groups)
                for (group_index in 1:max(trees$group)) {
                    chain_clustering(trees, group_index)
                }
            } else {
                collapse_subgroups(trees, groups, subgroups)
            }

            if (is.character(groups)) {
                trees$group[1:trees$count] <- 1
                chain_clustering(trees, 1)
            } else {
                trees$position <- trees$group[1:trees$count]
                ordered_clustering(trees)
            }
        }

        clusters <- hclust_of_trees(trees, method, rownames(distances))
    }

    if (identical(branch_order, 'r')) {
        clusters$merge <- r_merge(clusters$merge)
    } else if (identical(branch_order, 'gruvaeus_wainer')) {
        clusters$merge <- gruvaeus_wainer_merge(r_merge(clusters$merge), distances)
    } else if (!is.null(branch_order)) {
        clusters$merge <- positions_merge(clusters$merge, branch_order)
    }

    # Ordering the branches may flip a whole sub-tree, which undoes the order of a numbered level. This restores it by
    # sorting the leaves by their levels and their current positions.
    if (is.numeric(groups) || is.numeric(subgroups)) {
        positions <- Matrix::invPerm(leaves_order(clusters$merge))
        restored_order <- grouped_order(groups, subgroups, positions)
        clusters$merge <- positions_merge(clusters$merge, Matrix::invPerm(restored_order))
    }
    clusters$order <- leaves_order(clusters$merge)

    clusters$call <- match.call()
    clusters$dist.method <- dist_method
    return (clusters)
}

# Normalize a level (groups or subgroups) of the entries. A factor becomes the numbers of its levels.
level_of_entries <- function(level, entities_count) {
    if (is.null(level)) {
        return (NULL)
    }
    stopifnot(length(level) == entities_count)
    if (is.factor(level)) {
        level <- as.integer(level)
    }
    stopifnot(is.character(level) || is.numeric(level))
    return (level)
}

# The dense 1-based index of the level of each entry. A named level is indexed in the order of first appearance, and
# a numbered level in the order of its numbers.
level_index_per_entry <- function(level) {
    if (is.character(level)) {
        return (match(level, unique(level)))
    } else {
        return (match(level, sort(unique(level))))
    }
}

# The trees of a bottom-up clustering, kept in the same slots as Clustering.jl keeps them, so ties break the same way.
# The trees are in slots 1:count. Merging two trees puts the merged tree in the lower slot of the two, and
# moves the last tree into the higher slot. Each slot has a node (a negative leaf or a positive merge index), a size,
# a group and a position.
new_trees <- function(distances, members, method) {
    entities_count <- dim(distances)[1]
    trees <- new.env()
    trees$method <- method
    trees$distances <- distances
    trees$count <- entities_count
    trees$node <- -(1:entities_count)
    trees$size <- members
    trees$group <- rep(1, entities_count)
    trees$position <- 1:entities_count
    trees$merge <- matrix(0L, nrow=entities_count - 1, ncol=2)
    trees$height <- rep(0, entities_count - 1)
    trees$merges_count <- 0L
    return (trees)
}

# Merge two trees, with the left one first. The height of the merge is the distance between the trees, raised to the
# heights of both of them, and to zero.
merge_trees <- function(trees, left_tree, right_tree, distance) {
    low_tree <- min(left_tree, right_tree)
    high_tree <- max(left_tree, right_tree)
    last_tree <- trees$count

    other_trees <- setdiff(1:last_tree, c(low_tree, high_tree))
    merged_distances <- merged_distances(trees$method,
                                         trees$distances[other_trees, low_tree],
                                         trees$distances[other_trees, high_tree],
                                         trees$distances[low_tree, high_tree],
                                         trees$size[low_tree],
                                         trees$size[high_tree],
                                         trees$size[other_trees])
    trees$distances[other_trees, low_tree] <- merged_distances
    trees$distances[low_tree, other_trees] <- merged_distances

    children <- trees$node[c(left_tree, right_tree)]
    merge_index <- trees$merges_count + 1L
    trees$merges_count <- merge_index
    trees$merge[merge_index, ] <- children
    trees$height[merge_index] <- max(0, distance, trees$height[children[children > 0]])

    trees$node[low_tree] <- merge_index
    trees$size[low_tree] <- trees$size[low_tree] + trees$size[high_tree]

    if (high_tree < last_tree) {
        trees$distances[high_tree, ] <- trees$distances[last_tree, ]
        trees$distances[, high_tree] <- trees$distances[, last_tree]
        trees$node[high_tree] <- trees$node[last_tree]
        trees$size[high_tree] <- trees$size[last_tree]
        trees$group[high_tree] <- trees$group[last_tree]
        trees$position[high_tree] <- trees$position[last_tree]
    }
    trees$count <- last_tree - 1
}

# The Lance-Williams distances from other trees to the merge of the low and high trees.
merged_distances <- function(method, low_distances, high_distances, low_high_distance,
                             low_size, high_size, other_sizes) {
    if (method == 'single') {
        return (pmin(low_distances, high_distances))
    } else if (method == 'complete') {
        return (pmax(low_distances, high_distances))
    } else if (method == 'average') {
        return ((low_size * low_distances + high_size * high_distances) / (low_size + high_size))
    } else {
        return (((low_size + other_sizes) * low_distances + (high_size + other_sizes) * high_distances
                 - other_sizes * low_high_distance) / (low_size + high_size + other_sizes))
    }
}

# Merge the trees of one group by following a chain of nearest neighbors, until one tree is left.
chain_clustering <- function(trees, group_index) {
    chain <- c()
    group_trees_count <- sum(trees$group[1:trees$count] == group_index)
    while (group_trees_count > 1) {
        if (length(chain) == 0) {
            chain <- which(trees$group[1:trees$count] == group_index)[1]
        }

        repeat {
            tree <- chain[length(chain)]
            candidate_trees <- which(trees$group[1:trees$count] == group_index)
            candidate_trees <- candidate_trees[candidate_trees != tree]
            candidate_distances <- trees$distances[tree, candidate_trees]
            nearest_index <- which.min(candidate_distances)
            nearest_tree <- candidate_trees[nearest_index]
            if (length(chain) > 1 && nearest_tree == chain[length(chain) - 1]) {
                break
            }
            chain <- c(chain, nearest_tree)
        }

        low_tree <- min(tree, nearest_tree)
        high_tree <- max(tree, nearest_tree)
        chain <- chain[seq_len(length(chain) - 2)]
        last_tree <- trees$count
        merge_trees(trees, low_tree, high_tree, candidate_distances[nearest_index])
        group_trees_count <- group_trees_count - 1

        # With equal distances, a merged tree may still be in the chain, so the chain restarts.
        if (any(chain == low_tree | chain == high_tree)) {
            chain <- c()
        } else {
            chain[chain == last_tree] <- high_tree
        }
    }
}

# Merge all the trees, in the order of their positions, by merging the nearest adjacent pair each time. The
# positions of the trees are dense, and stay so.
ordered_clustering <- function(trees) {
    while (trees$count > 1) {
        tree_in_position <- order(trees$position[1:trees$count])
        left_trees <- tree_in_position[-trees$count]
        right_trees <- tree_in_position[-1]
        adjacent_distances <- trees$distances[cbind(left_trees, right_trees)]
        left_position <- which.min(adjacent_distances)
        left_tree <- left_trees[left_position]
        right_tree <- right_trees[left_position]

        trees$position[min(left_tree, right_tree)] <- left_position
        merge_trees(trees, left_tree, right_tree, adjacent_distances[left_position])
        is_after <- trees$position[1:trees$count] > left_position + 1
        trees$position[which(is_after)] <- trees$position[which(is_after)] - 1
    }
}

# Merge the trees of one group in the order of their positions, by merging the nearest adjacent pair each time. The
# merged tree takes the lower position of the two.
ordered_group_clustering <- function(trees, group_index) {
    repeat {
        group_trees <- which(trees$group[1:trees$count] == group_index)
        if (length(group_trees) <= 1) {
            break
        }
        group_trees <- group_trees[order(trees$position[group_trees])]
        left_trees <- group_trees[-length(group_trees)]
        right_trees <- group_trees[-1]
        adjacent_distances <- trees$distances[cbind(left_trees, right_trees)]
        nearest_index <- which.min(adjacent_distances)
        low_tree <- min(left_trees[nearest_index], right_trees[nearest_index])
        high_tree <- max(left_trees[nearest_index], right_trees[nearest_index])

        trees$position[low_tree] <- min(trees$position[c(low_tree, high_tree)])
        merge_trees(trees, low_tree, high_tree, adjacent_distances[nearest_index])
    }
}

# The order of the entries by their groups, then by their subgroups, then by their positions. Numbered levels are
# sorted by their numbers. Named levels stay where the positions place them.
grouped_order <- function(groups, subgroups, positions) {
    groups_key <- level_sort_key(groups, positions)
    if (is.character(subgroups)) {
        subgroups_key <- level_sort_key(as.character(subgroup_index_per_entry(groups, subgroups)), positions)
    } else {
        subgroups_key <- level_sort_key(subgroups, positions)
    }
    return (order(groups_key, subgroups_key, positions))
}

# The key to sort each entry by, to restore the order of a level after the branches were ordered. A numbered level is
# sorted by its numbers. A named level is sorted by the first position of each of its values, which leaves it where
# the clustering placed it. A missing level isn't sorted.
level_sort_key <- function(level, positions) {
    if (is.null(level)) {
        return (rep(0, length(positions)))
    } else if (is.numeric(level)) {
        return (level)
    } else {
        return (stats::ave(positions, level, FUN=min))
    }
}

# The dense 1-based index of the subgroup of each entry. A subgroup is identified by its (group, subgroup) pair, so the
# same subgroup in two groups is two different subgroups. The subgroups are indexed in the order of first appearance.
subgroup_index_per_entry <- function(groups, subgroups) {
    group_index_per_entry <- level_index_per_entry(groups)
    pairs_order <- order(group_index_per_entry, subgroups)
    sorted_groups <- group_index_per_entry[pairs_order]
    sorted_subgroups <- subgroups[pairs_order]
    entities_count <- length(subgroups)
    is_new_pair <- c(TRUE, sorted_groups[-1] != sorted_groups[-entities_count]
                     | sorted_subgroups[-1] != sorted_subgroups[-entities_count])
    sorted_pair_index_per_entry <- rep(0, entities_count)
    sorted_pair_index_per_entry[pairs_order] <- cumsum(is_new_pair)
    return (match(sorted_pair_index_per_entry, unique(sorted_pair_index_per_entry)))
}

# Cluster within each subgroup, then combine the subgroups of each group, leaving one tree per group, whose group is
# the index of the group. Named subgroups are combined by the clustering, numbered ones in the order of their numbers.
collapse_subgroups <- function(trees, groups, subgroups) {
    group_index_per_entry <- level_index_per_entry(groups)
    groups_count <- max(group_index_per_entry)

    subgroup_index_per_entry <- subgroup_index_per_entry(groups, subgroups)
    subgroups_count <- max(subgroup_index_per_entry)

    first_entry_per_subgroup <- match(1:subgroups_count, subgroup_index_per_entry)
    group_index_per_subgroup <- group_index_per_entry[first_entry_per_subgroup]
    subgroup_per_subgroup <- subgroups[first_entry_per_subgroup]

    trees$group <- subgroup_index_per_entry
    for (subgroup_index in 1:subgroups_count) {
        chain_clustering(trees, subgroup_index)
    }

    subgroup_index_of_tree <- trees$group[1:trees$count]
    trees$group <- group_index_per_subgroup[subgroup_index_of_tree]
    if (is.character(subgroups)) {
        for (group_index in 1:groups_count) {
            chain_clustering(trees, group_index)
        }
    } else {
        trees$position <- subgroup_per_subgroup[subgroup_index_of_tree]
        for (group_index in 1:groups_count) {
            ordered_group_clustering(trees, group_index)
        }
    }
}

# Convert the merges of the trees to an hclust object, with the merges sorted by their heights.
hclust_of_trees <- function(trees, method, labels) {
    merges_order <- order(trees$height)
    new_of_old <- Matrix::invPerm(merges_order)
    merge <- trees$merge[merges_order, , drop=FALSE]
    is_merge <- merge > 0
    merge[is_merge] <- new_of_old[merge[is_merge]]

    height <- trees$height[merges_order]
    if (method == 'ward.D2') {
        height <- sqrt(height)
    }

    clusters <- list(merge=merge, height=height, labels=labels, method=method)
    class(clusters) <- 'hclust'
    return (clusters)
}

# The order of the leaves of a tree, with the left branch of each merge first.
leaves_order <- function(merge) {
    merges_count <- dim(merge)[1]
    order <- rep(0L, merges_count + 1)
    leaves_count <- 0
    stack <- merges_count
    while (length(stack) > 0) {
        node <- stack[length(stack)]
        stack <- stack[-length(stack)]
        if (node < 0) {
            leaves_count <- leaves_count + 1
            order[leaves_count] <- -node
        } else {
            stack <- c(stack, merge[node, 2], merge[node, 1])
        }
    }
    return (order)
}

# Orient each merge the way stats::hclust does: a leaf before a merge, the lower of two leaves first, and the earlier
# of two merges first.
r_merge <- function(merge) {
    left <- merge[, 1]
    right <- merge[, 2]
    is_r_ordered <- (left < 0 & right < 0 & left > right) | (left > 0 & right > 0 & left < right) |
        (left < 0 & right > 0)
    merge[!is_r_ordered, ] <- merge[!is_r_ordered, c(2, 1)]
    return (merge)
}

# Orient each merge so that the branch with the higher mean position of its leaves is not on the left.
positions_merge <- function(merge, positions) {
    merges_count <- dim(merge)[1]
    positions_sum_per_merge <- rep(0, merges_count)
    leaves_count_per_merge <- rep(0, merges_count)
    for (merge_index in 1:merges_count) {
        positions_sums <- c(0, 0)
        leaves_counts <- c(0, 0)
        for (side in 1:2) {
            node <- merge[merge_index, side]
            if (node < 0) {
                positions_sums[side] <- positions[-node]
                leaves_counts[side] <- 1
            } else {
                positions_sums[side] <- positions_sum_per_merge[node]
                leaves_counts[side] <- leaves_count_per_merge[node]
            }
        }
        if (positions_sums[1] / leaves_counts[1] > positions_sums[2] / leaves_counts[2]) {
            merge[merge_index, ] <- merge[merge_index, c(2, 1)]
        }
        positions_sum_per_merge[merge_index] <- sum(positions_sums)
        leaves_count_per_merge[merge_index] <- sum(leaves_counts)
    }
    return (merge)
}

# Orient each merge by the Gruvaeus and Wainer method. Each merge places the nearest end leaves of its two branches
# next to each other, flipping either branch or both. Of equally near choices, the first wins, in this order: keeping
# both branches, flipping the left one, flipping the right one, and flipping both.
gruvaeus_wainer_merge <- function(merge, distances) {
    merges_count <- dim(merge)[1]
    first_leaf_per_merge <- rep(0, merges_count)
    last_leaf_per_merge <- rep(0, merges_count)
    is_flipped_per_merge <- rep(FALSE, merges_count)

    end_leaves <- function(node) {
        if (node < 0) {
            return (c(-node, -node))
        } else {
            return (c(first_leaf_per_merge[node], last_leaf_per_merge[node]))
        }
    }

    for (merge_index in 1:merges_count) {
        left_node <- merge[merge_index, 1]
        right_node <- merge[merge_index, 2]
        left_leaves <- end_leaves(left_node)
        right_leaves <- end_leaves(right_node)

        flips_distances <- c(distances[left_leaves[2], right_leaves[1]],
                             distances[left_leaves[1], right_leaves[1]],
                             distances[left_leaves[2], right_leaves[2]],
                             distances[left_leaves[1], right_leaves[2]])
        nearest_flips <- which.min(flips_distances)

        if (nearest_flips %in% c(2, 4)) {
            left_leaves <- rev(left_leaves)
            if (left_node > 0) {
                is_flipped_per_merge[left_node] <- TRUE
            }
        }
        if (nearest_flips %in% c(3, 4)) {
            right_leaves <- rev(right_leaves)
            if (right_node > 0) {
                is_flipped_per_merge[right_node] <- TRUE
            }
        }

        first_leaf_per_merge[merge_index] <- left_leaves[1]
        last_leaf_per_merge[merge_index] <- right_leaves[2]
    }

    # A flipped merge lists its leaves in reverse, and so does each merge inside it.
    order <- c()
    stack_nodes <- merges_count
    stack_is_reversed <- FALSE
    while (length(stack_nodes) > 0) {
        node <- stack_nodes[length(stack_nodes)]
        is_reversed <- stack_is_reversed[length(stack_is_reversed)]
        stack_nodes <- stack_nodes[-length(stack_nodes)]
        stack_is_reversed <- stack_is_reversed[-length(stack_is_reversed)]
        if (node < 0) {
            order <- c(order, -node)
        } else {
            is_reversed <- is_reversed != is_flipped_per_merge[node]
            if (is_reversed) {
                stack_nodes <- c(stack_nodes, merge[node, 1], merge[node, 2])
            } else {
                stack_nodes <- c(stack_nodes, merge[node, 2], merge[node, 1])
            }
            stack_is_reversed <- c(stack_is_reversed, is_reversed, is_reversed)
        }
    }

    return (positions_merge(merge, Matrix::invPerm(order)))
}
