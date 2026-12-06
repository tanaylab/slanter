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
#' @param distances A distances object (as created by \code{stats::dist}), or a symmetric square matrix.
#' @param method The clustering method to use: \code{ward.D2}, \code{ward.D}, \code{single}, \code{complete} or
#'        \code{average} (as in \code{stats::hclust}).
#' @param order If specified, a permutation of the entries that the tree must preserve.
#' @param groups If specified, the group of each entry (strings, numbers or a factor).
#' @param subgroups If specified, the subgroup of each entry in its group (strings, numbers or a factor).
#'        This requires \code{groups}.
#' @param members Optionally, the number of members for each entry (by default, one each).
#' @return A clustering object (as created by \code{stats::hclust}).
#'
#' @export
#'
#' @examples
#' clusters <- slanter::ehclust(dist(mtcars), groups=mtcars$cyl)
#' mtcars$cyl[clusters$order]
ehclust <- function(distances, method='ward.D2', order=NULL, groups=NULL, subgroups=NULL, members=NULL) {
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

    if (is.null(order) && is.null(groups)) {
        clusters <- stats::hclust(stats::as.dist(distances), method=method, members=members)
    } else {
        if (method == 'ward.D2') {
            distances <- distances * distances
        }

        trees <- new_trees(distances, members, method)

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

# Cluster within each subgroup, then combine the subgroups of each group, leaving one tree per group, whose group is
# the index of the group. Named subgroups are combined by the clustering, numbered ones in the order of their numbers.
collapse_subgroups <- function(trees, groups, subgroups) {
    group_index_per_entry <- level_index_per_entry(groups)
    groups_count <- max(group_index_per_entry)

    # A subgroup is identified by its (group, subgroup) pair, indexed in the order of first appearance.
    pairs_order <- order(group_index_per_entry, subgroups)
    sorted_groups <- group_index_per_entry[pairs_order]
    sorted_subgroups <- subgroups[pairs_order]
    entities_count <- length(subgroups)
    is_new_pair <- c(TRUE, sorted_groups[-1] != sorted_groups[-entities_count]
                     | sorted_subgroups[-1] != sorted_subgroups[-entities_count])
    sorted_pair_index_per_entry <- rep(0, entities_count)
    sorted_pair_index_per_entry[pairs_order] <- cumsum(is_new_pair)
    subgroup_index_per_entry <- match(sorted_pair_index_per_entry, unique(sorted_pair_index_per_entry))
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

# Convert the merges of the trees to an hclust object, with the merges sorted by their heights. The order of
# the leaves follows the tree, with the left branch of each merge first.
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

    merges_count <- dim(merge)[1]
    leaves_of_merge <- array(list(), merges_count)
    for (merge_index in 1:merges_count) {
        leaves <- c()
        for (node in merge[merge_index, ]) {
            if (node < 0) {
                leaves <- c(leaves, -node)
            } else {
                leaves <- c(leaves, leaves_of_merge[[node]])
            }
        }
        leaves_of_merge[[merge_index]] <- leaves
    }

    clusters <- list(merge=merge, height=height, order=leaves_of_merge[[merges_count]], labels=labels, method=method)
    class(clusters) <- 'hclust'
    return (clusters)
}
