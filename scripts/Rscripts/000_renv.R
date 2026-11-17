# Once, when starting the project
# install.packages("renv")
renv::init()

# After installing packages and confirming your analysis works
renv::snapshot()

# Check whether the environment has changed
renv::status()

# When reconstructing the environment
renv::restore()

# looks for packages in your existing global R libraries 
# and makes them available in the current project's library
renv::hydrate(
  packages = c(
    "R.utils",
    "fs", 
    "openxlsx2", 
    "tidyverse",
    "copykat",
    "doParallel",
    "ggpubr",
    "msigdbr",
    "NMF",
    "Seurat",
    "UCell",
    "HGNChelper"
    )
)
