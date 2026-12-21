
me <- normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))
lib.dir <- normalizePath(dirname(me))

args <- commandArgs(trailingOnly = TRUE)

name <- args[1]
force <- args[2]

if (is.null(name) | name == "" | is.na(name)) {
  stop("Please provide a package name.")
}

if (is.na(force) || is.null(force)) {
  force <- FALSE
}
force <- as.logical(force)

setwd(lib.dir)

source("pkg_load.R")

pkg_conf <- yaml::yaml.load_file("Eula_pkgs.yaml")

install_pkg(name, pkg_conf = pkg_conf, force = force)
