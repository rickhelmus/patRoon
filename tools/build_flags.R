# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

# executed by Makevars to get compilation flags

MSTKAvailable <- function() requireNamespace("Rmstoolkitlib", quietly = TRUE)

getFlags <- function(what)
{
    if (MSTKAvailable())
    {
        if (what == "PKG_CXXFLAGS")
            cat("-DWITH_MSTK ")
        cat(Rmstoolkitlib::pkgconfig(what))
    }
}

printConfig <- function()
{
    cat("------------\npatRoon build configuration\n")
    avail <- if (MSTKAvailable())
        paste("yes - version", packageVersion("Rmstoolkitlib"))
    else
        "NOT AVAILABLE! (did you install Rmstoolkitlib?)"
    cat("mstoolkit available: ", avail, "\n")
    cat("------------\n")
}
