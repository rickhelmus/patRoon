options(Ncpus = 8)
options(timeout = 300)

install.packages("remotes")
remotes::install_github("rickhelmus/patRoonInst")

# install everything, including patRoon. This will be removed afterwards, but is handy to get all deps.
patRoonInst::install(ask = FALSE, quiet = FALSE)

# installation on Docker gives a lot of dependency issues with the native Python.
# Doing everything with uv seems easiest... --> see install_deps.sh
#patRoon::installTIMSCONVERT()
#patRoon::installC3SDB()

# remove.packages("patRoon")
