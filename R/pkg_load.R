
.warn <- function(..., call. = FALSE, immediate. = TRUE) {
  warning(..., call. = call., immediate. = immediate.)
}

load_pkg <- function(name, pkg_conf) {
  name <- name[1]
  if (!name %in% names(pkg_conf)) {
    stop("Package '", name, "' is not found.")
  }
  for (i in pkg_conf[[name]]$import) {
    if (paste0("package:", i) %in% search()) {
      pkgload::unload(i)
    }
    load_pkg(i, pkg_conf = pkg_conf)
  }
  pkgload::load_all(name, compile = FALSE)

  message("Loading imported packages")
  load_depends(name)
  invisible(NULL)
}

load_depends <- function(name, ...) {
  desc <- desc::desc(file.path(name, "DESCRIPTION"))
  imports <- desc$get_deps()
  imports <- unique(imports$package[
    imports$type %in% c("Imports", "Depends")
  ])
  imports <- setdiff(imports, "R")
  print(imports)
  for (pkg in imports) {
    message("Loading ", pkg)
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
  invisible(NULL)
}

install_pkg <- function(name, pkg_conf, force = FALSE) {
  name <- name[1]
  if (!name %in% names(pkg_conf)) {
    stop("Package '", name, "' is not found.")
  }
  for (i in pkg_conf[[name]]$import) {
    install_pkg(i, pkg_conf = pkg_conf, force = force)
  }
  if (isFALSE(force) & name %in% rownames(installed.packages())) {
    message(name, " is already installed. Set force = TRUE to re-install.")
    return(invisible(NULL))
  }
  message("Building ", name)
  tar.file <- pkgbuild::build(path = name)
  message("Installing ", name)
  install.packages(tar.file, repos = NULL, type = "source")
  invisible(NULL)
}
