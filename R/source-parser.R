# Shared optional parser process boundary; source paths are data, never code.
ggchord_parse_external_source <- function(script_text, configuration, python, caller) {
  ggchord_conversion_require('jsonlite', caller)
  if (!is.character(python) || length(python) != 1L || is.na(python) || !nzchar(python))
    ggchord_stop(caller, ': python must name one existing interpreter')
  executable <- if (file.exists(python)) file.path(normalizePath(dirname(python)), basename(python)) else unname(Sys.which(python))
  if (!nzchar(executable)) ggchord_stop(caller, ': selected Python interpreter was not found')
  temporary <- tempfile('ggchord-source-'); dir.create(temporary)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  script <- file.path(temporary, 'parse.py'); config <- file.path(temporary, 'input.json')
  output <- file.path(temporary, 'output.json'); log <- file.path(temporary, 'parser.log')
  writeLines(script_text, script, useBytes = TRUE)
  jsonlite::write_json(configuration, config, auto_unbox = TRUE)
  status <- suppressWarnings(system2(executable, c(shQuote(script), shQuote(config), shQuote(output)), stdout = log, stderr = log))
  messages <- if (file.exists(log)) readLines(log, warn = FALSE) else character()
  if (!identical(status, 0L) || !file.exists(output)) {
    # Only repeat fixed guidance authored by our adapter, never raw parser output.
    last <- if (length(messages)) messages[[length(messages)]] else ''
    detail <- if (startsWith(last, 'The selected Python ') &&
        nchar(last, type = 'bytes') <= 200L && any(grepl(last, script_text, fixed = TRUE))) {
      last
    } else if (startsWith(last, 'ValueError:')) {
      'ValueError. Check the input format and file completeness.'
    } else {
      'Check the input file and selected Python environment.'
    }
    error <- simpleError(paste0(caller, ': optional source parser failed: ', detail))
    # Parent messages are printed by rlang; raw diagnostics stay opt-in.
    error$parent <- simpleError(if (identical(status, 0L)) 'Python returned no output file.'
      else paste0('Python exited with status ', status, '.'))
    error$parent$status <- status
    error$parent$messages <- messages
    ggchord_signal_input_error(error)
  }
  data <- tryCatch(
    jsonlite::read_json(output, simplifyVector = FALSE),
    error = function(e) {
      error <- simpleError(paste0(caller, ': optional source parser returned invalid JSON: ',
        'Check the input file and selected Python environment.'))
      error$parent <- e
      error$parent$python <- executable
      error$parent$messages <- messages
      ggchord_signal_input_error(error)
    }
  )
  if (!is.list(data)) {
    error <- simpleError(paste0(caller, ': optional source parser returned unexpected JSON schema: ',
      'Expected a JSON object.'))
    error$parent <- simpleError(paste0('Selected Python: ', executable))
    error$parent$python <- executable
    error$parent$messages <- messages
    ggchord_signal_input_error(error)
  }
  list(data = data, messages = messages)
}

