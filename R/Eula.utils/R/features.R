#' Look up canonical gene IDs in a feature table
#'
#' Match `features` against a feature table and return the row names of the
#' matched rows, which are expected to be the canonical gene IDs. Matching is
#' case-insensitive and always follows the same priority: row names, then `id`,
#' then `name`, then `unique_name`, then `merge_name`. Once a feature matches one
#' level, the lower levels are not searched any more.
#'
#' @param object A data frame with the character columns `id`, `name`,
#'   `unique_name` and `merge_name`, and the canonical gene IDs as its row names.
#' @param features A character vector of gene IDs or gene names to look up.
#' @param uniq Logical. If `TRUE`, only the first matched row name is returned
#'   for a feature matching several rows, otherwise every match is returned.
#' @param keep.not.found Logical. If `TRUE`, features without any match are kept
#'   in place in the output, otherwise they are dropped. Either way a warning
#'   lists the features that could not be found.
#' @param ... `r .dot_param`
#'
#' @returns
#' A named character vector of row names of `object`, in the order of `features`.
#' The names record the input feature each returned ID comes from, so a feature
#' matching several rows yields its name several times. Unmatched features are
#' absent from the output unless `keep.not.found = TRUE`, in which case they are
#' returned unchanged (and `NA` stays `NA`).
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

  found <- lengths(rows) > 0L
  if (any(!found)) {
    not.found <- paste(unique(features[!found]), collapse = ", ")
    fastWarn("Not found gene id: ", not.found)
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
  # subsetting the row names copies the strings by reference, so the result is
  # assembled once instead of one small vector per feature
  match.pos <- unlist(rows[keep & lens > 0L], use.names = FALSE)
  if (any(empty)) {
    # features kept in place are spliced back at their own position
    out <- character(total)
    out[-cumsum(count)[empty]] <- rn[match.pos]
    out[cumsum(count)[empty]] <- features[keep][empty]
  } else {
    out <- rn[match.pos]
  }
  names(out) <- rep(features[keep], count)
  out
}
