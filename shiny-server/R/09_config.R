#### Deployment configuration ####
# config.R is sourced into its own environment and merged over a complete set of
# defaults, then validated, so a config file that omits a setting produces a message
# the deployer can act on rather than an "object not found" from inside the UI.

CRAVE_CONFIG_DEFAULTS <- list(
  datasets              = list(),
  exorcise_root         = NULL,
  exorcise_hostroot     = NULL,
  exorcise_docker       = NULL,
  portal_theme          = "cerulean",
  portal_logo           = NULL,
  portal_name           = "CRAVE",
  portal_subtitle       = "CRISPR results app for visualisation and exploration",
  front_page_html       = "",
  portal_footer         = NULL,
  privacy_toast         = NULL,
  notices_info          = NULL,
  notices_warning       = NULL,
  notices_emergency     = NULL,
  legal_text            = NULL,
  create_indexes        = TRUE,
  enable_input_logging  = FALSE,
  max_upload_mb         = 100,
  # Tabs and sub-tabs a deployment can withhold. The two that write to a dataset
  # are off unless asked for: a public portal has no business offering them, and a
  # deployer who does want them has to say so rather than discover them.
  enable_submit         = FALSE,
  enable_manage         = FALSE,
  enable_pendragonator  = TRUE,
  enable_data_download  = TRUE,
  # Guard rails a deployment may move. Empty means every limit keeps the default
  # in 01_constants.R; CRAVE_SETTABLE_LIMITS says which names are recognised.
  limits                = list()
)

# Settings that belong to whatever launches the app, not to CRAVE. Recognised only
# so that a config.R still setting them gets told, rather than being ignored in
# silence.
CRAVE_CONFIG_IGNORED <- c("shiny_host", "shiny_port")

VALID_SHINY_THEMES <- c(
  "cerulean", "cosmo", "cyborg", "darkly", "flatly", "journal", "lumen", "paper",
  "readable", "sandstone", "simplex", "slate", "spacelab", "superhero", "united", "yeti"
)

#' Source config.R and merge it over the defaults.
#'
#' @return list(config, errors, warnings)
loadCraveConfig <- function(path = "config.R") {
  errors <- character(0)
  warnings <- character(0)

  if (!file.exists(path)) {
    return(list(config = NULL, errors = paste0(
      "config.R was not found. Copy config.example.R to config.R, edit it, and ",
      "put it next to app.R. If you are using Docker Compose, bind it at /app/config.R."
    ), warnings = warnings))
  }

  env <- new.env(parent = globalenv())
  ok <- tryCatch({ sys.source(path, envir = env); TRUE },
                 error = function(e) {
                   errors <<- c(errors, paste0("config.R could not be read: ",
                                               htmltools::htmlEscape(conditionMessage(e))))
                   FALSE
                 })
  if (!ok) return(list(config = NULL, errors = errors, warnings = warnings))

  config <- CRAVE_CONFIG_DEFAULTS
  for (nm in ls(env, all.names = FALSE)) {
    value <- get(nm, envir = env)
    if (is.function(value)) next
    config[[nm]] <- value
  }

  # -- Validate ---------------------------------------------------------------
  if (!is.list(config$datasets) || length(config$datasets) == 0) {
    errors <- c(errors, "config.R defines no datasets. Add at least one entry to `datasets`.")
  } else {
    for (i in seq_along(config$datasets)) {
      ds <- config$datasets[[i]]
      label <- ds$name %||% paste0("entry ", i)
      if (is.null(ds$path) || !nzchar(ds$path)) {
        errors <- c(errors, paste0("Dataset '", label, "' has no `path`."))
        next
      }
      if (!dir.exists(ds$path)) {
        errors <- c(errors, paste0(
          "Dataset '", label, "' points at '", htmltools::htmlEscape(ds$path),
          "', which does not exist. Paths must be absolute, and inside the container ",
          "if you are using Docker."))
      } else if (!file.exists(file.path(ds$path, "database.db"))) {
        errors <- c(errors, paste0(
          "Dataset '", label, "' has no database.db in '",
          htmltools::htmlEscape(ds$path), "'."))
      }
      if (is.null(ds$name) || !nzchar(ds$name)) {
        warnings <- c(warnings, paste0("Dataset ", i, " has no `name`; using its path."))
        config$datasets[[i]]$name <- basename(ds$path)
      }
      if (!is.null(ds$hostpath) && !startsWith(ds$hostpath, "/")) {
        warnings <- c(warnings, paste0(
          "Dataset '", label, "' has a relative `hostpath`. It names the directory ",
          "as the Docker daemon sees it on the host, so it has to be absolute. ",
          "Ignoring it."))
        config$datasets[[i]]$hostpath <- NULL
      }
    }
    names <- vapply(config$datasets, function(d) d$name %||% "", character(1))
    if (anyDuplicated(names)) {
      errors <- c(errors, "Two or more datasets share the same `name`. Names must be unique.")
    }
  }

  # -- Limits -----------------------------------------------------------------
  # Each entry is checked here and applied by applyCraveSettings() at start-up. A
  # value that is not a usable number is dropped rather than taken: a limit of 0,
  # NA or -1 would not loosen the guard rail, it would disable the analysis behind
  # it, and a deployer who typed it meant neither.
  if (!is.list(config$limits)) {
    warnings <- c(warnings, paste0(
      "`limits` must be a list, as in limits <- list(max_screens_download = 5000)",
      ". Ignoring it, and using the default for every limit."))
    config$limits <- list()
  }
  unknown <- setdiff(names(config$limits), names(CRAVE_SETTABLE_LIMITS))
  if (length(unknown)) {
    warnings <- c(warnings, paste0(
      "`limits` sets ", paste(unknown, collapse = ", "), ", which CRAVE does not ",
      "recognise and will ignore. The limits it can set are: ",
      paste(names(CRAVE_SETTABLE_LIMITS), collapse = ", "), "."))
    config$limits[unknown] <- NULL
  }
  for (nm in names(config$limits)) {
    value <- config$limits[[nm]]
    if (!is.numeric(value) || length(value) != 1L || is.na(value) || value < 1) {
      warnings <- c(warnings, paste0(
        "`limits$", nm, "` is not a single number of 1 or more, so it is ignored. ",
        "Keeping the default of ", get(CRAVE_SETTABLE_LIMITS[[nm]]), "."))
      config$limits[[nm]] <- NULL
    }
  }

  stale <- intersect(CRAVE_CONFIG_IGNORED, ls(env, all.names = FALSE))
  if (length(stale)) {
    warnings <- c(warnings, paste0(
      "config.R sets ", paste(stale, collapse = " and "),
      ", which CRAVE no longer applies. The host and port belong to whatever ",
      "launches the app: RStudio's Run App, shiny-server and ShinyProxy all choose ",
      "them, and Docker passes them in its CMD. For a bare Rscript deployment, use ",
      "shiny::runApp('shiny-server', host = ..., port = ...) instead."))
  }

  # -- Submit and Manage ------------------------------------------------------
  # Both write to a dataset through the Exorcise container, so both need an image
  # to run and a directory they can write to. Saying so here, once, beats a tab
  # that appears and then fails on the first click.
  wantsWriting <- isTRUE(config$enable_submit) || isTRUE(config$enable_manage)
  if (wantsWriting) {
    asked <- paste(c(if (isTRUE(config$enable_submit)) "Submit",
                     if (isTRUE(config$enable_manage)) "Manage"), collapse = " and ")
    if (is.null(config$exorcise_docker) || !nzchar(config$exorcise_docker)) {
      warnings <- c(warnings, paste0(
        asked, " is enabled but `exorcise_docker` names no image. Both tabs run ",
        "exorcise-analyse and exorcise-database in that image, so they will stay ",
        "hidden until it is set."))
    }
    writable <- vapply(config$datasets, function(d) {
      !is.null(d$path) && dir.exists(d$path) && file.access(d$path, 2) == 0
    }, logical(1))
    if (length(writable) && !any(writable)) {
      warnings <- c(warnings, paste0(
        asked, " is enabled but no configured dataset directory is writable. ",
        "Both tabs rewrite the dataset in place, so they will stay hidden."))
    } else if (any(!writable)) {
      readonly <- vapply(config$datasets[!writable], function(d) d$name %||% d$path,
                         character(1))
      warnings <- c(warnings, paste0(
        "Dataset(s) ", paste(readonly, collapse = ", "), " are not writable, so ",
        asked, " will not offer them."))
    }
  }

  if (!config$portal_theme %in% VALID_SHINY_THEMES) {
    warnings <- c(warnings, paste0(
      "portal_theme '", config$portal_theme, "' is not a shinytheme; using 'cerulean'."))
    config$portal_theme <- "cerulean"
  }

  if (is.null(config$exorcise_hostroot)) config$exorcise_hostroot <- config$exorcise_root

  if (is.null(config$legal_text)) {
    config$legal_text <- tags$p("No legal text has been configured for this deployment.")
  }

  list(config = config, errors = errors, warnings = warnings)
}


#' Apply the settings that have to reach code which is never handed the config.
#'
#' Two of them. The limits: the constants in 01_constants.R are the defaults, and
#' this rebinds the ones config.R sets, in the environment the codebase was
#' sourced into -- the global environment under app.R's own loop, a private one
#' under Shiny's R/ auto-loading, which is why the environment is taken from this
#' function rather than named. Every use site reads its limit by name, the
#' function arguments that default to one and the help text that quotes it
#' included, so rebinding here reaches all of them, provided it runs before the
#' UI is built.
#'
#' And whether data downloads are offered, which has to reach every download
#' button in the app, most of them inside a shared plot panel that no module
#' hands its capabilities to. craveDownloadsEnabled() in 02_utils.R is what reads
#' it; the Correlate tab's own Data download sub-tab is gated through `caps`
#' instead, since the tab list is assembled where `caps` is already in hand. Both
#' are the one flag, enable_data_download, so they cannot disagree.
#'
#' Values come from config, never from what is currently set, so calling it twice
#' applies the same settings rather than compounding them.
#'
#' @param config The validated config list from loadCraveConfig().
#' @return The limits applied, invisibly.
applyCraveSettings <- function(config) {
  options(crave.data_downloads = !identical(config$enable_data_download, FALSE))
  if (!craveDownloadsEnabled()) {
    log_info(paste0(
      "config.R disables data downloads. The Data download tab is withheld, and ",
      "every Download data button with it."))
  }

  target <- environment(applyCraveSettings)
  applied <- list()
  for (nm in names(config$limits %||% list())) {
    constant <- CRAVE_SETTABLE_LIMITS[[nm]]
    if (is.null(constant)) next
    was <- get(constant, envir = target)
    now <- config$limits[[nm]]
    applied[[nm]] <- now
    if (isTRUE(as.numeric(was) == as.numeric(now))) next
    assign(constant, now, envir = target)
    log_info(paste0(
      "config.R ", if (now > was) "raises " else "lowers ", nm, " to ", now,
      " (default ", was, ")."))
  }
  invisible(applied)
}
