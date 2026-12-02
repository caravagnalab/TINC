.onLoad <- function(libname, pkgname)
{
  # =-=-=-=-=-=-
  # Required packages will be listed here
  # =-=-=-=-=-=-
  #requirements = c('dplyr', 'crayon', 'pio',  'ggpubr',
  #                 'cowplot', 'RColorBrewer', 'mobster', 'BMix', 'VIBER')
  #
  #ip = installed.packages()
  #sapply(
  #  requirements,
  #  function(r)
  #  {
  #    if(!(r %in% ip[, 'Package'])) stop("Missing package ", r, " - you should install it to run TINC.")
  #  }
  #)
  #
  #suppressMessages(sapply(requirements, require, character.only = TRUE))

  # =-=-=-=-=-=-
  # Package options
  # =-=-=-=-=-=-
  options(pio.string_fg_colour = crayon::bgYellow$black)

  # =-=-=-=-=-=-
  # Header
  # =-=-=-=-=-=-

  TINC_welcome_message =  getOption('TINC_welcome_message', default = TRUE)

  if(TINC_welcome_message)
  {
    packageStartupMessage(
      "Loading TINC, Tumour In Normal Contamination. Support: ",
      "https://caravagnalab.github.io/TINC/"
    )
    options(TINC_welcome_message = FALSE)
  }

  invisible()
}
