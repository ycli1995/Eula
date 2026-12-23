#' Look up features in a feature table
#'
#' Match `features` against a feature table and return, in the order of
#' `features`, either the row names of the matched rows
#' (`getFeaturesID()`, the canonical gene IDs) or the values of one column of
#' those rows (`getFeaturesName()`, the gene symbols of the `name` column by
#' default). Matching is case-insensitive and always follows the same
#' priority: row names, then `id`, then `name`, then `unique_name`, then
#' `merge_name`. Once a feature matches one level, the lower levels are not
#' searched any more.
#'
#' @param object A data frame with the character columns `id`, `name`,
#'   `unique_name` and `merge_name`, and the canonical gene IDs as its row
#'   names.
#' @param features A character vector of gene IDs or gene names to look up.
#' @param use A single column name of `object` whose values `getFeaturesName()`
#'   returns. Any column can be used, not only the four key columns, and the
#'   values are always returned as a character vector.
#' @param uniq Logical. If `TRUE`, only the first matched row is returned for a
#'   feature matching several rows, otherwise every match is returned.
#' @param keep.not.found Logical. If `TRUE`, features without any match are kept
#'   in place in the output, otherwise they are dropped. Either way a warning
#'   lists the features that could not be found.
#' @param ... `r .dot_param`
#'
#' @returns
#' A named character vector in the order of `features`: the row names of
#' `object` for `getFeaturesID()`, the values of the `use` column for
#' `getFeaturesName()`. The names record the input feature each returned
#' value comes from, so a feature matching several rows yields its name
#' several times and the result is then longer than `features`. Unmatched
#' features are absent from the output unless `keep.not.found = TRUE`, in
#' which case they are returned unchanged (and `NA` stays `NA`). An empty
#' `features` gives an empty vector.
#'
#' @export
#' @examples
#' ref <- data.frame(
#'   id = c("ENSG00000141510", "ENSG00000198851"),
#'   name = c("TP53", "CD3E"),
#'   unique_name = c("TP53", "CD3E"),
#'   merge_name = c("TP53", "CD3E"),
#'   row.names = c("ENSG00000141510", "ENSG00000198851")
#' )
#'
#' getFeaturesID(ref, c("TP53", "cd3e", "NOT-A-GENE"))
#' getFeaturesID(ref, c("TP53", "NOT-A-GENE"), keep.not.found = TRUE)
#'
#' getFeaturesName(ref, c("ENSG00000141510", "cd3e"))
#' getFeaturesName(ref, "TP53", use = "id")
getFeaturesID <- function(object, features, ...) {
  UseMethod("getFeaturesID", object)
}

#' @rdname getFeaturesID
#' @method getFeaturesID data.frame
#' @export
getFeaturesID.data.frame <- function(
  object,
  features,
  uniq = FALSE,
  keep.not.found = FALSE,
  ...
) {
  features <- as.character(features)
  if (length(features) == 0L) {
    return(character(0L))
  }
  rows <- .featuresRows(object, features, uniq = uniq)
  .featuresLookup(
    values = rownames(object),
    features = features,
    rows = rows,
    keep.not.found = keep.not.found
  )
}

#' @rdname getFeaturesID
#' @export
getFeaturesName <- function(object, features, ...) {
  UseMethod("getFeaturesName", object)
}

#' @rdname getFeaturesID
#' @method getFeaturesName data.frame
#' @export
getFeaturesName.data.frame <- function(
  object,
  features,
  use = "name",
  uniq = FALSE,
  keep.not.found = FALSE,
  ...
) {
  features <- as.character(features)
  if (length(features) == 0L) {
    return(character(0L))
  }
  rows <- .featuresRows(object, features, uniq = uniq)
  .featuresLookup(
    values = .featuresColumn(object, use),
    features = features,
    rows = rows,
    keep.not.found = keep.not.found
  )
}

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Internal helpers #############################################################
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' Values of one column of a feature table
#'
#' Read an annotation column as a plain character vector, so that a match can be
#' projected onto any column of the table. The column is looked up through
#' `checkColumns()`, so a missing one fails the way a missing key column does,
#' and the values are coerced with `as.character()`, so that a factor or a
#' numeric column still answers with the character vector the public functions
#' promise.
#'
#' @param object A feature table, as described in [getFeaturesID()].
#' @param use A single column name of `object`.
#'
#' @keywords internal
#' @noRd
.featuresColumn <- function(object, use) {
  if (!is.character(use) || length(use) != 1L || is.na(use) || !nzchar(use)) {
    stop("'use' must be a single column name of 'object'.")
  }
  checkColumns(object, cols = use)
  as.character(object[[use]])
}

#' Match features against the key columns of a feature table
#'
#' The matching shared by [getFeaturesID()] and [getFeaturesName()]: the levels
#' are scanned in priority order, row names first, and only the features still
#' unmatched move on to the next one. The result holds one element per element
#' of `features`, in the same order: the row numbers of the matched rows in file
#' order, or `integer(0L)` when the feature matches nothing. Returning row
#' numbers rather than the looked up values lets both public functions share the
#' matching, and neither a row name nor a column value is copied while the
#' levels are scanned.
#'
#' @param object A feature table, as described in [getFeaturesID()].
#' @param features A character vector of gene IDs or gene names, already coerced
#'   with `as.character()`.
#' @param uniq Logical. If `TRUE`, only the first matched row is kept for a
#'   feature matching several rows.
#'
#' @keywords internal
#' @noRd
.featuresRows <- function(object, features, uniq = FALSE) {
  cols <- c("id", "name", "unique_name", "merge_name")
  checkColumns(object, cols = cols)

  rn <- rownames(object)
  if (is.null(rn) || identical(rn, as.character(seq_len(nrow(object))))) {
    stop(
      "'object' must use the canonical gene IDs as its row names, ",
      "for example via `rownames(object) <- object[[\"id\"]]`."
    )
  }

  # Levels are scanned in priority order and only the features still unmatched
  # move on to the next level, so a query answered by the row names never pays
  # for the other columns. Identical columns are scanned once.
  keys <- list(
    rn,
    object[["id"]],
    object[["name"]],
    object[["unique_name"]],
    object[["merge_name"]]
  )
  keys <- keys[!duplicated(keys)]
  fkey <- toupper(features)

  # `rows[[i]]` holds the row numbers of feature `i`, so no row name is copied
  # while the levels are scanned.
  rows <- vector("list", length(features))
  todo <- seq_along(features)
  for (keyset in keys) {
    if (!length(todo)) {
      break
    }
    keyset <- toupper(keyset)
    need <- unique(fkey[todo])
    hit <- need[need %in% keyset]
    if (!length(hit)) {
      next
    }
    # rows of every matched key, in file order
    at <- match(keyset, hit)
    grp <- split(which(!is.na(at)), at[!is.na(at)])
    pos <- match(fkey[todo], hit, nomatch = 0L)
    part <- grp[pos[pos > 0L]]
    if (uniq) {
      part <- lapply(part, `[`, 1L)
    }
    rows[todo[pos > 0L]] <- part
    todo <- todo[pos == 0L]
  }
  rows
}

#' Assemble the matched values into the named output vector
#'
#' The assembly shared by [getFeaturesID()] and [getFeaturesName()]: `values` is
#' indexed by the row numbers in `rows`, a feature matching several rows
#' contributes one value per row, and an unmatched feature is dropped or kept in
#' place as the input feature itself. The output always follows `features` and
#' is named by the input feature.
#'
#' @param values A vector indexed by the row numbers in `rows`, i.e. the row
#'   names of the table or one of its columns.
#' @param features A character vector of gene IDs or gene names, already coerced
#'   with `as.character()`.
#' @param rows The list `.featuresRows()` returns.
#' @param keep.not.found Logical. If `TRUE`, features without any match are kept
#'   in place in the output, otherwise they are dropped.
#'
#' @keywords internal
#' @noRd
.featuresLookup <- function(values, features, rows, keep.not.found = FALSE) {
  found <- lengths(rows) > 0L
  if (any(!found)) {
    not.found <- paste(unique(features[!found]), collapse = ", ")
    fastWarn("Not found features: ", not.found)
  }
  keep <- if (keep.not.found) rep(TRUE, length(features)) else found
  # `lengths()` must be taken before `rows` is flattened, since the result grows
  # one element per match while `keep` follows the input.
  lens <- lengths(rows)
  count <- lens[keep]
  empty <- count == 0L
  if (keep.not.found) {
    count[empty] <- 1L
  }
  total <- sum(count)
  if (total == 0L) {
    # everything was dropped
    return(character(0L))
  }
  # subsetting the values copies the strings by reference, so the result is
  # assembled once instead of one small vector per feature
  match.pos <- unlist(rows[keep & lens > 0L], use.names = FALSE)
  if (any(empty)) {
    # features kept in place are spliced back at their own position
    out <- character(total)
    out[-cumsum(count)[empty]] <- values[match.pos]
    out[cumsum(count)[empty]] <- features[keep][empty]
  } else {
    out <- values[match.pos]
  }
  names(out) <- rep(features[keep], count)
  out
}
