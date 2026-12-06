#' Compute rows and columns orders which move high values close to the diagonal.
#'
#' For a matrix expressing the cross-similarity between two (possibly different) sets of entities,
#' this produces better results than clustering (e.g. as done by \code{pheatmap}). This is because
#' clustering does not care about the order of each two sub-partitions. That is, clustering is as
#' happy with \code{((2, 1), (4, 3))} as it is with the more sensible \code{((1, 2), (3, 4))}. As a
#' result, visualizations of similarities using naive clustering can be misleading.
#'
#' When both the rows and the columns are reordered, the result is as good as its mirror (both orders
#' reversed). Of the two, this returns the one closer to the original orders.
#'
#' @param data A rectangular matrix. If \code{squared_order}, the values are squared, so a negative value
#'        weighs as much as its absolute value. Otherwise, the values can't be negative.
#' @param order_rows Whether to reorder the rows.
#' @param order_cols Whether to reorder the columns.
#' @param squared_order Whether to reorder to minimize the l2 norm (otherwise minimizes the l1 norm).
#' @param same_order Whether to apply the same order to both rows and columns.
#' @param discount_outliers Whether to do a final order phase discounting outlier values far from the diagonal.
#' @param max_spin_count How many times to retry improving the solution before giving up.
#' @return A list with two keys, \code{rows} and \code{cols}, which contain the order.
#'
#' @export
#'
#' @examples
#' slanter::slanted_orders(cor(t(mtcars)))
slanted_orders <- function(data, order_rows=TRUE, order_cols=TRUE,
                           squared_order=TRUE, same_order=FALSE,
                           discount_outliers=TRUE,
                           max_spin_count=10) {
    rows_count <- dim(data)[1]
    cols_count <- dim(data)[2]

    stopifnot(!same_order || (order_rows && order_cols))
    stopifnot(!same_order || rows_count == cols_count)
    if (!squared_order && any(data < 0)) {
        stop('negative data with squared_order=FALSE')
    }

    orders <- list(rows=1:rows_count, cols=1:cols_count)

    if (order_rows || order_cols) {
        data <- as.matrix(data) + 0.0
        if (squared_order) {
            data <- data * data
        }

        orders <- reorder_phase(data, orders, order_rows, order_cols, same_order, max_spin_count)

        if (discount_outliers) {
            discounted_data <- discounted_outliers(data[orders$rows, orders$cols, drop=FALSE])
            orders <- reorder_phase(discounted_data, orders, order_rows, order_cols, same_order, max_spin_count)
        }

        # A slant of both axes is as good as its mirror (both orders reversed), so which of the two it ends with
        # would depend on rounding. Take the one closer to the original orders.
        if (order_rows && order_cols) {
            mirrored_closeness <- closeness(rev(orders$rows)) + closeness(rev(orders$cols))
            if (mirrored_closeness > closeness(orders$rows) + closeness(orders$cols)) {
                orders <- list(rows=rev(orders$rows), cols=rev(orders$cols))
            }
        }
    }

    return (orders)
}

# How close the permutation is to the original order: the sum of each position times the index placed at it, which
# is largest for the original order.
closeness <- function(permutation) {
    return (sum(as.numeric(seq_along(permutation)) * permutation))
}

# Reorder the rows and/or columns of the data, which is in the order of the base orders (a list with rows and cols).
# Return the best orders found, as permutations of the original order.
reorder_phase <- function(data, base_orders, order_rows, order_cols, same_order, max_spin_count) {
    rows_count <- dim(data)[1]
    cols_count <- dim(data)[2]
    rows_permutation <- base_orders$rows
    cols_permutation <- base_orders$cols
    best_orders <- base_orders
    best_error <- NULL
    spinning_count <- 0

    # Each spin sorts the rows, then the columns (or both together), by their ideal positions. The best spin is the
    # one whose sorts have the least total error. A spin with no better error than the best adds to the spinning count.
    repeat {
        was_changed <- FALSE
        error <- 0

        if (same_order) {
            ideal_index <- (ideal_row_indices(data) + ideal_col_indices(data)) / 2
            new_permutation <- order(ideal_index)
            error <- error + sort_error(ideal_index, new_permutation)
            was_changed <- was_changed || any(new_permutation != 1:rows_count)
            data <- data[new_permutation, new_permutation, drop=FALSE]
            rows_permutation <- rows_permutation[new_permutation]
            cols_permutation <- rows_permutation
        } else {
            if (order_rows) {
                ideal_row_index <- ideal_row_indices(data) * (rows_count / cols_count)
                new_rows_permutation <- order(ideal_row_index)
                error <- error + sort_error(ideal_row_index, new_rows_permutation)
                was_changed <- was_changed || any(new_rows_permutation != 1:rows_count)
                data <- data[new_rows_permutation, , drop=FALSE]
                rows_permutation <- rows_permutation[new_rows_permutation]
            }

            if (order_cols) {
                ideal_col_index <- ideal_col_indices(data) * (cols_count / rows_count)
                new_cols_permutation <- order(ideal_col_index)
                error <- error + sort_error(ideal_col_index, new_cols_permutation)
                was_changed <- was_changed || any(new_cols_permutation != 1:cols_count)
                data <- data[, new_cols_permutation, drop=FALSE]
                cols_permutation <- cols_permutation[new_cols_permutation]
            }
        }

        if (is.null(best_error) || error < best_error) {
            best_error <- error
            spinning_count <- 0
            best_orders <- list(rows=rows_permutation, cols=cols_permutation)
        } else {
            spinning_count <- spinning_count + 1
        }

        if (!was_changed || spinning_count >= max_spin_count) {
            return (best_orders)
        }
    }
}

# The ideal position of each row of the data: the mean of the column positions, weighted by the row's values (zero
# for a row without values).
ideal_row_indices <- function(data) {
    sum_indexed_rows <- rowSums(sweep(data, 2, 1:dim(data)[2], `*`))
    sum_squared_rows <- rowSums(data)
    sum_squared_rows[sum_squared_rows <= 0] <- 1
    return (sum_indexed_rows / sum_squared_rows)
}

# The ideal position of each column of the data: the mean of the row positions, weighted by the column's values
# (zero for a column without values).
ideal_col_indices <- function(data) {
    sum_indexed_cols <- colSums(sweep(data, 1, 1:dim(data)[1], `*`))
    sum_squared_cols <- colSums(data)
    sum_squared_cols[sum_squared_cols <= 0] <- 1
    return (sum_indexed_cols / sum_squared_cols)
}

# The error of the permutation that sorts the ideal index: the squared distances between the position of each entry
# and its ideal position, summed.
sort_error <- function(ideal_index, permutation) {
    return (sum((seq_along(permutation) - ideal_index[permutation]) ^ 2))
}

# The data divided by the distance of each entry from the diagonal, which discounts the outliers far from it.
discounted_outliers <- function(data) {
    rows_count <- dim(data)[1]
    cols_count <- dim(data)[2]

    row_indices_matrix <- matrix(rep(1:rows_count, times=cols_count), nrow=rows_count, ncol=cols_count)
    col_indices_matrix <- matrix(rep(1:cols_count, each=rows_count), nrow=rows_count, ncol=cols_count)

    rows_per_col <- rows_count / cols_count
    cols_per_row <- cols_count / rows_count

    ideal_row_indices_matrix <- col_indices_matrix * rows_per_col
    ideal_col_indices_matrix <- row_indices_matrix * cols_per_row

    row_distance_matrix <- row_indices_matrix - ideal_row_indices_matrix
    col_distance_matrix <- col_indices_matrix - ideal_col_indices_matrix

    weight_matrix <- (1 + abs(row_distance_matrix)) * (1 + abs(col_distance_matrix))
    return (data / weight_matrix)
}

#' Reorder data rows and columns to move high values close to the diagonal.
#'
#' Given a matrix expressing the cross-similarity between two (possibly different) sets of entities,
#' this uses \code{slanted_orders} to compute the "best" order for visualizing the matrix, then
#' returns the reordered data. Commonly used in \code{pheatmap(slanted_reorder(data), ...)}, and of
#' course \code{sheatmap} does this internally for you.
#'
#' @param data A rectangular matrix to reorder. Unless \code{order_data} is specified, its values are used to compute
#'        the orders, so they must be valid for \code{slanted_orders}.
#' @param order_data An optional matrix of the same size to use for computing the orders. Its values must be valid
#'        for \code{slanted_orders}.
#' @param order_rows Whether to reorder the rows.
#' @param order_cols Whether to reorder the columns.
#' @param squared_order Whether to reorder to minimize the l2 norm (otherwise minimizes the l1 norm).
#' @param same_order Whether to apply the same order to both rows and columns.
#' @param discount_outliers Whether to do a final order phase discounting outlier values far from the diagonal.
#' @return A matrix of the same shape whose rows and columns are a permutation of the input.
#'
#' @export
#'
#' @examples
#' slanter::slanted_reorder(cor(t(mtcars)))
slanted_reorder <- function(data, order_data=NULL, order_rows=TRUE, order_cols=TRUE,
                            squared_order=TRUE, same_order=FALSE, discount_outliers=TRUE) {
    if (is.null(order_data)) {
        order_data <- data
    }
    stopifnot(all(dim(order_data) == dim(data)))

    orders <- slanted_orders(order_data,
                             order_rows=order_rows, order_cols=order_cols,
                             squared_order=squared_order, same_order=same_order,
                             discount_outliers=discount_outliers)

    return (data[orders$rows, orders$cols])
}

#' Plot a heatmap with values as close to the diagonal as possible.
#'
#' Given a matrix expressing the cross-similarity between two (possibly different) sets of entities,
#' this will reorder it to move the high values close to the diagonal, for a better visualization.
#'
#' If you have an a-priori order for the rows and/or columns, you can prevent reordering either or
#' both by specifying \code{order_rows=FALSE} and/or \code{order_cols=FALSE}. Otherwise,
#' \code{slanted_orders} is used to compute the "ideal" slanted order for the data.
#'
#' By default, the rows and columns are ordered independently from each other. If the matrix is
#' asymmetric but square (e.g., a matrix of weights of a directed graph such as a
#' K-nearest-neighbors graph), then you can can specify \code{same_order=TRUE} to force both rows
#' and columns to the same order. You can also specify \code{same_order='row'} to force the columns
#' to use the same order as the rows, or \code{same_order='column'} to force the rows to use the
#' same order as the columns.
#'
#' You can also specify a \code{patch_cols_order} and/or a `\code{patch_rows_order}` function that
#' takes the computed "ideal" order and returns a patched order. For example, this can be used to
#' force special values (such as "outliers") to the side of the heatmap.
#'
#' There are four options for controlling clustering:
#'
#' * By default, \code{sheatmap} will generate a clustering tree using \code{oclust}, to generate
#'   the "best" clustering that is also compatible with the slanted order.
#'
#' * Request that \code{sheatmap} will use the same \code{hclust} as
#'   \code{pheatmap} (e.g., \code{oclust_rows=FALSE}). In this case, the tree is reordered to
#'   be the "most compatible" with the target slanted order. That is, \code{sheatmap} will invoke
#'   \code{reorder_hclust} so that, for each node of the tree, the order of the two sub-trees will
#'   be chosen to best match the target slanted order. The end result need not be identical to the
#'   slanted order, but is as close as possible given the \code{hclust} clustering tree.
#'
#' * Specify an explicit clustering (e.g., \code{cluster_rows=hclust(...)}). In this case,
#'   \code{sheatmap} will again merely reorder the tree but will not modify it.
#'
#' * Disable clustering altogether (e.g., \code{cluster_rows=FALSE}).
#'
#' You can also group the rows and/or columns (e.g., \code{groups_rows}), and further group the entries of each group
#' into subgroups (e.g., \code{subgroups_rows}). Each of these is either a vector with an entry per row (or column),
#' or the name of a column of \code{annotation_row} (or \code{annotation_col}). The entries of each group, and of
#' each subgroup, are kept together. Groups given as strings are placed by the clustering. Groups given as numbers are
#' placed in the order of these numbers, and a factor in the order of its levels. Subgroups are placed the same way
#' within their group. Inside these constraints, the order is as close as possible to the slanted order. When
#' clustering grouped entries, this uses \code{ehclust}, so it requires \code{oclust} (e.g., \code{oclust_rows}).
#' Groups can't be combined with \code{same_order}.
#'
#' In addition, you can give this function any of the \code{pheatmap} flags, and it will just pass
#' them on. This allows full control over the diagram's features.
#'
#' Note that \code{clustering_callback} is not supported. In addition, the default
#' \code{clustering_method} here is \code{ward.D2} instead of \code{complete}.
#'
#' @param data A rectangular matrix to plot. Unless \code{order_data} is specified, its values are used to compute
#'        the orders, so they must be valid for \code{slanted_orders}.
#' @param order_data An optional matrix of the same size to use for computing the orders. Its values must be valid
#'        for \code{slanted_orders}.
#' @param annotation_row Optional data frame describing each row.
#' @param annotation_col Optional data frame describing each column.
#' @param order_rows Whether to reorder the rows. Otherwise, use the current order.
#' @param order_cols Whether to reorder the columns. Otherwise, use the current order.
#' @param squared_order Whether to reorder to minimize the l2 norm (otherwise minimizes the l1 norm).
#' @param same_order Whether to apply the same order to both rows and columns (if reordering both).
#'        For a square matrix, may also contain 'row' or 'column' to force the order of one axis to
#'        apply to both.
#' @param patch_cols_order Optional function that may be applied to the columns order, returning a
#'        better order.
#' @param patch_rows_order Optional function that may be applied to the rows order, returning a
#'        better order.
#' @param discount_outliers Whether to do a final order phase discounting outlier values far from the diagonal.
#' @param cluster_rows Whether to cluster the rows, or the clustering to use.
#' @param cluster_cols Whether to cluster the columns, or the clustering to use.
#' @param oclust_cols Whether to use \code{oclust} instead of \code{hclust} for the columns (if
#'        clustering them).
#' @param oclust_rows Whether to use \code{oclust} instead of \code{hclust} for the rows (if
#'        clustering them).
#' @param clustering_distance_cols The default method for computing column distances (by default,
#'        \code{euclidian}).
#' @param clustering_distance_rows The default method for computing row distances (by default,
#'        \code{euclidian}).
#' @param groups_rows Optional groups of the rows: a vector, or the name of a column of \code{annotation_row}.
#' @param groups_cols Optional groups of the columns: a vector, or the name of a column of \code{annotation_col}.
#' @param subgroups_rows Optional subgroups of the rows in their groups: a vector, or the name of a column of
#'        \code{annotation_row}. This requires \code{groups_rows}.
#' @param subgroups_cols Optional subgroups of the columns in their groups: a vector, or the name of a column of
#'        \code{annotation_col}. This requires \code{groups_cols}.
#' @param clustering_method The default method to use for hierarchical clustering (by default,
#'        \code{ward.D2} and *not* \code{complete}).
#' @param clustering_callback Is not supported.
#' @param ... Additional flags to pass to \code{pheatmap}.
#' @return Whatever \code{pheatmap} returns.
#'
#' @export
#'
#' @examples
#' slanter::sheatmap(cor(t(mtcars)))
#' slanter::sheatmap(cor(t(mtcars)), oclust_rows=FALSE, oclust_cols=FALSE)
#' slanter::sheatmap(cor(t(mtcars)), groups_rows=mtcars$cyl, groups_cols=mtcars$cyl)
#' pheatmap::pheatmap(cor(t(mtcars)))
sheatmap <- function(data, ...,
                     order_data=NULL,
                     annotation_col=NULL,
                     annotation_row=NULL,
                     order_rows=TRUE,
                     order_cols=TRUE,
                     squared_order=TRUE,
                     same_order=FALSE,
                     patch_cols_order=NULL,
                     patch_rows_order=NULL,
                     discount_outliers=TRUE,
                     cluster_rows=TRUE,
                     cluster_cols=TRUE,
                     oclust_rows=TRUE,
                     oclust_cols=TRUE,
                     clustering_distance_rows='euclidian',
                     clustering_distance_cols='euclidian',
                     groups_rows=NULL,
                     groups_cols=NULL,
                     subgroups_rows=NULL,
                     subgroups_cols=NULL,
                     clustering_method='ward.D2',
                     clustering_callback=NA) {
    stopifnot(is.na(clustering_callback))  # Not implemented.

    if (is.null(order_data)) {
        order_data <- data
    }
    stopifnot(all(dim(order_data) == dim(data)))

    if (!is.logical(same_order)) {
        stopifnot(same_order %in% c('row', 'column'))
        stopifnot(dim(data)[1] == dim(data)[2])
    }

    groups_rows <- axis_level(groups_rows, annotation_row, dim(data)[1])
    groups_cols <- axis_level(groups_cols, annotation_col, dim(data)[2])
    subgroups_rows <- axis_level(subgroups_rows, annotation_row, dim(data)[1])
    subgroups_cols <- axis_level(subgroups_cols, annotation_col, dim(data)[2])
    stopifnot(is.null(subgroups_rows) || !is.null(groups_rows))
    stopifnot(is.null(subgroups_cols) || !is.null(groups_cols))
    stopifnot(isFALSE(same_order) || (is.null(groups_rows) && is.null(groups_cols)))

    compute_same_order <- is.logical(same_order) && same_order

    ideal_orders <-
        slanted_orders(order_data, order_rows=order_rows, order_cols=order_cols,
                       squared_order=squared_order, same_order=compute_same_order,
                       discount_outliers=discount_outliers)

    if (same_order == 'column') {
        ideal_orders$rows <- ideal_orders$cols
    }
    if (same_order == 'row') {
        ideal_orders$cols <- ideal_orders$rows
    }

    if (!is.null(patch_cols_order)) {
        ideal_orders$cols <- patch_cols_order(ideal_orders$cols)
    }

    if (!is.null(patch_rows_order)) {
        ideal_orders$rows <- patch_rows_order(ideal_orders$rows)
    }

    rows_order <- NULL

    if (is.logical(cluster_rows) && cluster_rows) {
        rows_distances <- stats::dist(data, method=clustering_distance_rows)
        if (!is.null(groups_rows)) {
            stopifnot(oclust_rows)
            cluster_rows <- ehclust(rows_distances, method=clustering_method, groups=groups_rows,
                                    subgroups=subgroups_rows,
                                    branch_order=target_ranks(ideal_orders$rows, groups_rows, subgroups_rows))
            rows_order <- cluster_rows$order
            cluster_rows <- pre_ordered_hclust(cluster_rows)
        } else if (oclust_rows) {
            rows_order <- ideal_orders$rows
            cluster_rows <- oclust(rows_distances, order=rows_order, method=clustering_method)
        } else {
            cluster_rows <- stats::hclust(rows_distances, method=clustering_method)
        }
    }

    if (is.null(rows_order)) {
        if (inherits(cluster_rows, 'hclust')) {
            stopifnot(is.null(groups_rows))
            cluster_rows <- reorder_hclust(cluster_rows, ideal_orders$rows)
            rows_order <- cluster_rows$order
            cluster_rows <- pre_ordered_hclust(cluster_rows)
        } else if (!is.null(groups_rows)) {
            rows_order <- grouped_order(groups_rows, subgroups_rows, Matrix::invPerm(ideal_orders$rows))
        } else {
            rows_order <- ideal_orders$rows
        }
    }

    cols_order <- NULL

    if (is.logical(cluster_cols) && cluster_cols) {
        cols_distances <- stats::dist(t(data), method=clustering_distance_cols)
        if (!is.null(groups_cols)) {
            stopifnot(oclust_cols)
            cluster_cols <- ehclust(cols_distances, method=clustering_method, groups=groups_cols,
                                    subgroups=subgroups_cols,
                                    branch_order=target_ranks(ideal_orders$cols, groups_cols, subgroups_cols))
            cols_order <- cluster_cols$order
            cluster_cols <- pre_ordered_hclust(cluster_cols)
        } else if (oclust_cols) {
            cols_order <- ideal_orders$cols
            cluster_cols <- oclust(cols_distances, order=cols_order, method=clustering_method)
        } else {
            cluster_cols <- stats::hclust(cols_distances, method=clustering_method)
        }
    }

    if (is.null(cols_order)) {
        if (inherits(cluster_cols, 'hclust')) {
            stopifnot(is.null(groups_cols))
            cluster_cols <- reorder_hclust(cluster_cols, ideal_orders$cols)
            cols_order <- cluster_cols$order
            cluster_cols <- pre_ordered_hclust(cluster_cols)
        } else if (!is.null(groups_cols)) {
            cols_order <- grouped_order(groups_cols, subgroups_cols, Matrix::invPerm(ideal_orders$cols))
        } else {
            cols_order <- ideal_orders$cols
        }
    }

    data <- data[rows_order, cols_order]

    if (!is.null(annotation_row)) {
        annotation_row <- reorder_frame(annotation_row, rows_order)
    }
    if (!is.null(annotation_col)) {
        annotation_col <- reorder_frame(annotation_col, cols_order)
    }

    return (pheatmap::pheatmap(data, annotation_row=annotation_row, annotation_col=annotation_col,
                               cluster_rows=cluster_rows, cluster_cols=cluster_cols, ...))
}

# The level (groups or subgroups) of the entries of an axis, given either as a vector or as the name of a column of
# the annotation frame of the axis.
axis_level <- function(level, annotation, entities_count) {
    if (is.character(level) && length(level) == 1 && !is.null(annotation) && level %in% colnames(annotation)) {
        level <- annotation[[level]]
    }
    return (level_of_entries(level, entities_count))
}

# The ideal position of each entry: its rank in the target order inside the block of its numbered levels. The ranks
# order the branches inside each block toward the target order.
target_ranks <- function(target_order, groups, subgroups) {
    entities_count <- length(target_order)
    groups_key <- if (is.numeric(groups)) groups else rep(0, entities_count)
    subgroups_key <- if (is.numeric(subgroups)) subgroups else rep(0, entities_count)
    entities_order <- target_order[order(groups_key[target_order], subgroups_key[target_order])]
    return (Matrix::invPerm(entities_order))
}

#' Reorder the rows of a frame.
#'
#' You'd expect \code{data[order,]} to "just work". It doesn't for data frames with a single column,
#' which happens for annotation data, hence the need for this function. Sigh.
#'
#' @param frame A data frame to reorder the rows of.
#' @param order An array containing indices permutation to apply to the rows.
#' @return The data frame with the new row orders.
#'
#' @export
#'
#' @examples
#' df <- data.frame(foo=c(1, 2, 3))
#' df[c(1,3,2),]
#' slanter::reorder_frame(df, c(1,3,2))
reorder_frame <- function(frame, order) {
    row_names <- rownames(frame)
    if (ncol(frame) == 1) {
        vec <- t(frame[1])
        frame[1] <- vec[order]
    } else {
        frame <- frame[order,]
    }
    rownames(frame) <- row_names[order]
    return (frame)
}

#' Given a clustering of some data, and some ideal order we'd like to use to visualize it, reorder
#' (but do not modify) the clustering to be as consistent as possible with this ideal order.
#'
#' @param clusters The existing clustering of the data.
#' @param order The ideal order we'd like to see the data in.
#' @return A reordered clustering which is consistent, wherever possible, the ideal order.
#'
#' @export
#'
#' @examples
#' clusters <- hclust(dist(mtcars))
#' clusters$order
#' clusters <- slanter::reorder_hclust(clusters, 1:length(clusters$order))
#' clusters$order
reorder_hclust <- function(clusters, order) {
    old_of_new <- order
    new_of_old <- Matrix::invPerm(old_of_new)

    merge <- clusters$merge
    merges_count <- dim(merge)[1]
    merge_data <- array(list(), merges_count)

    for (merge_index in 1:merges_count) {
        a_index <- merge[merge_index, 1]
        b_index <- merge[merge_index, 2]

        if (a_index < 0) {
            a_indices <- c(-a_index)
            a_center <- new_of_old[-a_index]
        } else {
            a_data <- merge_data[[a_index]]
            a_indices <- a_data$indices
            a_center <- a_data$center
        }

        if (b_index < 0) {
            b_indices <- c(-b_index)
            b_center <- new_of_old[-b_index]
        } else {
            b_data <- merge_data[[b_index]]
            b_indices <- b_data$indices
            b_center <- b_data$center
        }

        a_members <- length(a_indices)
        b_members <- length(b_indices)

        merged_center <-
            (a_members * a_center + b_members * b_center) / (a_members + b_members)

        if (a_center < b_center) {
            merged_indices <- c(a_indices, b_indices)
        } else {
            merged_indices <- c(b_indices, a_indices)
        }

        merge_data[[merge_index]] <- list(indices=merged_indices, center=merged_center)
    }

    clusters$order <- merge_data[[merges_count]]$indices

    return (clusters)
}

# Given a clustering which specified some data order, given we reorder the data ourselves, return a
# clustering that applies to the reordered data.
pre_ordered_hclust <- function(clusters) {
    old_of_new <- clusters$order
    new_of_old <- Matrix::invPerm(old_of_new)
    clusters$merge <- permute_merge(clusters$merge, new_of_old)
    clusters$order <- 1:length(clusters$order)
    if (!is.null(clusters$labels)) {
        clusters$labels <- clusters$labels[old_of_new]
    }
    return (clusters)
}

# Given an hclust merge array, return a new one that applies the same clustering if the data has
# been reordered.
permute_merge <- function(merge, new_of_old) {
    merges_count <- dim(merge)[1]
    for (merge_index in 1:merges_count) {
        for (entry_index in 1:2) {
            if (merge[merge_index, entry_index] < 0) {
                merge[merge_index, entry_index] <- -new_of_old[-merge[merge_index, entry_index]]
            }
        }
    }

    return (merge)
}

#' Hierarchically cluster ordered data.
#'
#' Given a distance matrix for sorted objects, compute a hierarchical clustering preserving this
#' order. That is, this is similar to \code{hclust} with the constraint that the result's order is
#' always \code{1:N}.
#'
#' If an \code{order} is specified, assumes that the data will be re-ordered by this order. That is,
#' the indices in the returned \code{hclust} object will refer to the post-reorder data locations,
#' **not** to the current data locations.
#'
#' This is \code{ehclust} with an \code{order}, with the entries renumbered by their positions in this order.
#'
#' This can be applied to the results of \code{slanted_reorder}, to give a "plausible"
#' clustering for the data.
#'
#' The height of each merge is the distance between its two sub-trees. If this is lower than the height of one of
#' them, it is raised to that height.
#'
#' @param distances A distances object (as created by \code{stats::dist}), or a symmetric square matrix.
#' @param method The clustering method to use: \code{ward.D2}, \code{ward.D}, \code{single}, \code{complete} or
#'        \code{average} (as in \code{stats::hclust}).
#' @param order If specified, assume the data will be re-ordered by this order.
#' @param members Optionally, the number of members for each row/column of the distances (by default, one each).
#' @return A clustering object (as created by \code{hclust}).
#'
#' @export
#'
#' @examples
#' clusters <- slanter::oclust(dist(mtcars), order=1:dim(mtcars)[1])
#' clusters$order
oclust <- function(distances, method='ward.D2', order=NULL, members=NULL) {
    if (is.null(order)) {
        order <- 1:dim(as.matrix(distances))[1]
    }
    clusters <- pre_ordered_hclust(ehclust(distances, method=method, order=order, members=members))
    clusters$method <- 'oclust'
    clusters$call <- match.call()
    return (clusters)
}
