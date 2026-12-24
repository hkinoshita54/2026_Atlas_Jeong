# Initialize an empty renv environment before copying the lockfile
## Install renv first if it is not already available
# install.packages("renv")
renv::init(bare = TRUE)

# After initialization and any R session restart, copy the master renv.lock into the new project root.
file.copy("/Users/hiroto/WORKSPACE/common_Rscripts/renv.lock", "renv.lock", overwrite = TRUE)

# Set the snapshot policy and restore the package versions
renv::settings$snapshot.type("all")
renv::restore()
renv::status()

# Do not run renv::hydrate() or renv::snapshot() before restoring the master lockfile.
# The goal is to reproduce the saved versions, not record the packages currently available on the machine.
# The shared renv package cache typically allows matching package installations to be reused across projects on the same machine.

# If a new package is needed
# renv::hydrate(
#   packages = c(
#     "DoubletFinder"
#   )
# )

## Check that existing analyses still work
# renv::snapshot()
# renv::status()
